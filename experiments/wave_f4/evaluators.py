"""Fail-closed prelaunch validator and mechanistically stratified evaluators for Wave F4."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from campaign_numerics import validate_hdf5_species_conservation
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import (
    validate_input_path,
    validate_input_path_within,
    write_text_file,
)

from wave_f4 import (
    ALLOWED_BIO_DT_S,
    BIOSAFETY_SCOPE_BOUNDARIES,
    COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION,
    COMPARATOR_MIN_SURVIVAL_FRACTION,
    DEFAULT_MAX_CLIP_RATIO,
    DRY_RUN_COMPARATOR_TAG,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_GPU_ARMS_PER_WAVE,
    MAX_GPU_HOURS_PER_WAVE,
    POISSON_MAX_ABS_Z,
    POISSON_MIN_TWO_SIDED_P,
    SHIELDING_MIN_ATTENUATION,
    STRATIFIED_PROPHAGE_ENDPOINTS,
    TIER1_LABEL,
    TIER2_LABEL,
    WAVE_F4_ALL_WAVES,
)
from wave_f4.configs import (
    DNASE_DAMAGE_TREATMENTS,
    VIVO_DAY5_CHECKPOINT_S,
    build_f4a_configs,
    retardation_from_pI,
    validate_comparator_selection_record,
    validate_wave_f4_config,
)
from wave_f4.manifests import (
    assert_no_quarantined_constants,
    dumps_strict_json,
    sanitize_for_json,
)
from wave_f4.power_and_tost import (
    bootstrap_ci,
    bootstrap_ratio_ci,
    exact_poisson_telemetry_check,
    holm_bonferroni_adjust,
    paired_effect_size_dz,
    tost_equivalence,
    two_by_two_paired_interaction,
    wilson_ci,
)

_FORBIDDEN_UNSTRATIFIED_KEYS: frozenset[str] = frozenset(
    {
        "cole2_suppresses_phage",
        "unstratified_phage_suppression",
        "unstratified_virion_suppression_verdict",
    }
)


def assert_stratified_prophage_summary(report: dict[str, Any]) -> None:
    """Fail-closed ADV-038/ADV-045 mechanistic stratification guardrail.

    Ensures every Wave F4 evaluator co-reports all four mechanistic channels
    separately (primary induction, lysogen-normalized hazard [h_nuclease,
    h_spont, h_ros], secondary lytic kills, and lysogenic conversions) and bars
    unstratified "ColE2 suppresses phage" summaries without reservoir-depletion
    stratification.
    """
    if not isinstance(report, dict):
        raise TypeError("Wave F4 summary report must be a dictionary")

    forbidden_present = sorted(_FORBIDDEN_UNSTRATIFIED_KEYS.intersection(report.keys()))
    if forbidden_present:
        raise ValueError(
            f"Unstratified phage suppression summary key(s) forbidden by ADV-038/ADV-045: {forbidden_present}"
        )

    if report.get("reservoir_depletion_stratified") is not True:
        raise ValueError(
            "Wave F4 report must set reservoir_depletion_stratified=True; unstratified summaries are barred"
        )
    if report.get("unstratified_suppression_claim_barred") is not True:
        raise ValueError(
            "Wave F4 report must explicitly set unstratified_suppression_claim_barred=True"
        )

    endpoints = report.get("stratified_endpoints")
    if not isinstance(endpoints, dict):
        raise TypeError("Wave F4 report missing required 'stratified_endpoints' mapping")

    missing = [ep for ep in STRATIFIED_PROPHAGE_ENDPOINTS if ep not in endpoints]
    if missing:
        raise ValueError(
            f"Wave F4 report omits required stratified prophage endpoint(s): {missing}"
        )

    hazard = endpoints.get("lysogen_normalized_hazard")
    if not isinstance(hazard, dict):
        raise TypeError("stratified_endpoints['lysogen_normalized_hazard'] must be a mapping")
    required_hazards = ("h_nuclease", "h_spont", "h_ros")
    missing_h = [k for k in required_hazards if k not in hazard]
    if missing_h:
        raise ValueError(
            f"lysogen_normalized_hazard missing required decomposed hazard channel(s): {missing_h}"
        )


def validate_f4_prelaunch(
    manifest: dict[str, Any],
    *,
    config_root: str | Path | None = None,
    require_config_root: bool = False,
    ecr: Any | None = None,
    skip_aws: bool = False,
    allow_pending_wave_f0_lock: bool = True,
    allow_dry_run_comparator: bool = False,
    max_gpu_hours: float = MAX_GPU_HOURS_PER_WAVE,
) -> dict[str, Any]:
    """Fail-closed prelaunch gate for a Wave F4a or F4b GPU Batch manifest."""
    sub_wave = manifest.get("sub_wave")
    if sub_wave not in WAVE_F4_ALL_WAVES:
        raise ValueError(f"Unknown Wave F4 sub_wave: {sub_wave!r}")

    arms = manifest.get("arms")
    if not isinstance(arms, list) or not arms:
        raise ValueError("Manifest must contain a non-empty 'arms' list")

    total_arms = int(manifest.get("total_arms", -1))
    if total_arms != len(arms):
        raise ValueError(f"Manifest total_arms={total_arms} != len(arms)={len(arms)}")
    if total_arms > MAX_GPU_ARMS_PER_WAVE:
        raise ValueError(
            f"Wave {sub_wave} total_arms={total_arms} exceeds GPU arm ceiling {MAX_GPU_ARMS_PER_WAVE}"
        )

    compute = manifest.get("compute") or {}
    est_gpu_h = float(compute.get("estimated_gpu_hours", math.nan))
    if not math.isfinite(est_gpu_h) or est_gpu_h <= 0.0 or est_gpu_h > max_gpu_hours:
        raise ValueError(
            f"Wave {sub_wave} estimated_gpu_hours={est_gpu_h!r} exceeds ceiling {max_gpu_hours:.1f} GPU-h"
        )

    biosafety = manifest.get("biosafety_scope_boundaries")
    if biosafety != BIOSAFETY_SCOPE_BOUNDARIES:
        raise ValueError(
            f"Manifest missing exact ADV-035 biosafety_scope_boundaries: "
            f"expected {BIOSAFETY_SCOPE_BOUNDARIES!r}, got {biosafety!r}"
        )

    bio_dt_s = float(manifest.get("bio_dt_s", math.nan))
    if bio_dt_s not in ALLOWED_BIO_DT_S:
        raise ValueError(f"Manifest bio_dt_s={bio_dt_s!r} not in {ALLOWED_BIO_DT_S}")

    pending_lock = bool(manifest.get("pending_wave_f0_lock", True))
    if pending_lock and not allow_pending_wave_f0_lock:
        raise ValueError(
            "Manifest has pending_wave_f0_lock=True; pass --wave-f0-signed-bio-dt before launch"
        )

    stage = str(manifest.get("stage", ""))
    if stage == "F4a":
        if manifest.get("statistical_tier") != TIER1_LABEL:
            raise ValueError(f"Stage F4a manifest must carry statistical_tier={TIER1_LABEL!r}")
        if manifest.get("barred_from_manuscript_null_or_interaction_claims") is not True:
            raise ValueError("Stage F4a manifest must set barred_from_manuscript_null_or_interaction_claims=True")
    elif stage == "F4b":
        if manifest.get("statistical_tier") != TIER2_LABEL:
            raise ValueError(f"Stage F4b manifest must carry statistical_tier={TIER2_LABEL!r}")
        comp_sel = manifest.get("comparator_selection")
        if not isinstance(comp_sel, dict):
            raise ValueError("Stage F4b manifest is missing signed 'comparator_selection'")
        if manifest.get("production_tag") == DRY_RUN_COMPARATOR_TAG and not allow_dry_run_comparator:
            raise ValueError(
                f"Stage F4b manifest tagged {DRY_RUN_COMPARATOR_TAG} cannot pass production prelaunch"
            )
        validate_comparator_selection_record(comp_sel, allow_dry_run=allow_dry_run_comparator)
    else:
        raise ValueError(f"Unknown Wave F4 stage: {stage!r}")

    assert_no_quarantined_constants(
        json.dumps(manifest, sort_keys=True),
        context=f"manifest:{sub_wave}",
    )

    if require_config_root and config_root is None:
        raise ValueError(
            "Prelaunch validation requires config_root to verify arm config checksums and Stage-0 pins"
        )

    for entry in arms:
        if entry.get("treatment") in EXCLUDED_POSITIVE_CONTROLS or entry.get("arm_id") in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(f"Excluded positive control present in manifest: {entry.get('arm_id')!r}")
        if config_root is not None:
            cfg_path = validate_input_path_within(config_root, entry["relative_config_path"])
            cfg_bytes = cfg_path.read_bytes()
            expected_sha = str(entry.get("config_sha256", ""))
            actual_sha = hashlib.sha256(cfg_bytes).hexdigest()
            if not expected_sha or actual_sha != expected_sha:
                raise ValueError(
                    f"{entry['arm_id']}: config checksum mismatch "
                    f"(expected {expected_sha!r}, got {actual_sha!r})"
                )
            cfg_text = cfg_bytes.decode("utf-8")
            assert_no_quarantined_constants(cfg_text, context=entry["arm_id"])
            cfg = json.loads(cfg_text)
            arm_dt = float(cfg.get("bio_dt", math.nan))
            if not math.isclose(arm_dt, bio_dt_s, rel_tol=0.0, abs_tol=1.0e-12):
                raise ValueError(
                    f"{entry['arm_id']}: arm bio_dt={arm_dt} != manifest bio_dt_s={bio_dt_s}"
                )
            expect_dnase = str(entry.get("treatment", "")) in DNASE_DAMAGE_TREATMENTS
            validate_wave_f4_config(
                cfg,
                context=f"Wave F4 prelaunch {entry['arm_id']}",
                expect_dnase_damage=expect_dnase,
            )

    ecr_section = manifest.get("ecr_image") or {}
    image = ecr_section.get("image")
    if not skip_aws:
        if not image:
            raise ValueError("Prelaunch validation requires canonical ECR image@sha256 URI")
        if ecr is None:
            raise ValueError("Live ECR client required for verify_archival_ecr_image when skip_aws=False")
        ecr_result = verify_archival_ecr_image(ecr, str(image))
    elif image:
        repo, digest = parse_canonical_ecr_image(str(image))
        ecr_result = {"image": str(image), "repository": repo, "digest": digest, "skipped_live_ecr": True}
    else:
        ecr_result = {"image": None, "skipped_live_ecr": True}

    return {
        "passed": True,
        "stage": stage,
        "sub_wave": sub_wave,
        "statistical_tier": manifest.get("statistical_tier"),
        "total_arms": total_arms,
        "estimated_gpu_hours": est_gpu_h,
        "bio_dt_s": bio_dt_s,
        "pending_wave_f0_lock": pending_lock,
        "biosafety_scope_boundaries": dict(biosafety),
        "ecr_verification": ecr_result,
    }


def _sorted_steps(group: Any) -> list[str]:
    return sorted(
        [k for k in group if k.startswith("step_")],
        key=lambda name: int(name.removeprefix("step_")),
    )


def _read_scalar(group: Any, key: str, default: float = 0.0) -> float:
    if group is None or key not in group:
        return float(default)
    val = float(np.array(group[key]).item())
    return val if math.isfinite(val) else float(default)


def _strain_count(n_by_type: Sequence[int], type_id: int) -> float:
    return float(n_by_type[type_id]) if len(n_by_type) > type_id else 0.0


def _step_time_s(step_group: Any, step_name: str, bio_dt_s: float = 60.0) -> float:
    if "time" in step_group:
        return float(np.array(step_group["time"]).item())
    events = step_group.get("events")
    if events is not None and "interval_end_time" in events:
        return float(np.array(events["interval_end_time"]).item())
    return float(int(step_name.removeprefix("step_"))) * float(bio_dt_s)


def _select_day5_step(summary: Any, steps: list[str], day5_s: float = VIVO_DAY5_CHECKPOINT_S) -> str:
    """Pick the earliest summary step at or after day 5 (432,000 s), or the final step."""
    for name in steps:
        if _step_time_s(summary[name], name) >= day5_s - 1.0e-6:
            return name
    return steps[-1]


_PHENO_STATE_DEAD = 3  # PhenoState::DEAD in src/core/types.h


def _extract_lysogen_count(handle: Any, step_name: str, step_group: Any) -> float | None:
    """Read live lysogen count from explicit summary dataset or simulator /agents/<step>.

    In the C++ simulator (``src/io/hdf5_writer.cpp``), ``/summary/<step>`` does not
    emit ``n_lysogens``; instead, ``/agents/<step>`` stores per-agent ``state``,
    ``has_prophage_immunity``, and ``has_inducible_prophage`` arrays. Returns ``None``
    (fail closed) when neither source is present rather than guessing from ``n_by_type``.
    """
    if "n_lysogens" in step_group:
        val = float(np.array(step_group["n_lysogens"]).item())
        return val if math.isfinite(val) else None

    agents_root = handle.get("agents")
    if agents_root is not None and step_name in agents_root:
        ag = agents_root[step_name]
        has_imm = "has_prophage_immunity" in ag
        has_ind = "has_inducible_prophage" in ag
        if has_imm or has_ind:
            imm = np.asarray(ag["has_prophage_immunity"][()], dtype=np.int64) if has_imm else None
            ind = np.asarray(ag["has_inducible_prophage"][()], dtype=np.int64) if has_ind else None
            if imm is not None and ind is not None:
                is_lysogen = (imm > 0) | (ind > 0)
            elif ind is not None:
                is_lysogen = ind > 0
            elif imm is not None:
                is_lysogen = imm > 0
            else:
                return None

            if "state" in ag:
                states = np.asarray(ag["state"][()], dtype=np.int64)
                alive = states != _PHENO_STATE_DEAD
                is_lysogen = is_lysogen & alive
            return float(np.count_nonzero(is_lysogen))
    return None


def inspect_wave_f4_arm_hdf5(
    h5_path: str | Path,
    *,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    min_poisson_p: float = POISSON_MIN_TWO_SIDED_P,
    max_poisson_z: float = POISSON_MAX_ABS_Z,
) -> dict[str, Any]:
    """Inspect one Wave F4 HDF5 output for conservation, 4 stratified endpoints, and Poisson checks."""
    path = validate_input_path(h5_path)
    failures: list[str] = []
    try:
        validate_hdf5_species_conservation(path, max_clip_ratio=max_clip_ratio)
        conservation_ok = True
    except ValueError as exc:
        conservation_ok = False
        failures.append(str(exc))

    with h5py.File(path, "r") as handle:
        term = -1
        if "run_provenance" in handle and "termination_reason_code" in handle["run_provenance"]:
            term = int(np.array(handle["run_provenance"]["termination_reason_code"]).item())
        if term != 0:
            failures.append(f"termination_reason_code={term} != 0")

        if "summary" not in handle:
            failures.append("missing /summary group")
            return {
                "path": str(path),
                "conservation_ok": conservation_ok,
                "termination_reason_code": term,
                "failures": failures,
            }

        summary = handle["summary"]
        steps = _sorted_steps(summary)
        if not steps:
            failures.append("empty /summary group")
            return {
                "path": str(path),
                "conservation_ok": conservation_ok,
                "termination_reason_code": term,
                "failures": failures,
            }

        first_step = summary[steps[0]]
        day5_name = _select_day5_step(summary, steps)
        day5_step = summary[day5_name]
        last_step = summary[steps[-1]]

        init_types = [int(x) for x in first_step["n_by_type"][()]] if "n_by_type" in first_step else []
        day5_types = [int(x) for x in day5_step["n_by_type"][()]] if "n_by_type" in day5_step else []
        final_types = [int(x) for x in last_step["n_by_type"][()]] if "n_by_type" in last_step else []

        lys_init_raw = _extract_lysogen_count(handle, steps[0], first_step)
        lys_day5_raw = _extract_lysogen_count(handle, day5_name, day5_step)
        if lys_init_raw is None or lys_day5_raw is None:
            failures.append(
                f"missing lysogen telemetry at {steps[0]}/{day5_name} "
                "(expected /summary/<step>/n_lysogens or /agents/<step> prophage datasets)"
            )
            lys_init = math.nan if lys_init_raw is None else lys_init_raw
            lys_day5 = math.nan if lys_day5_raw is None else lys_day5_raw
            lys_retention = 0.0
        else:
            lys_init = lys_init_raw
            lys_day5 = lys_day5_raw
            lys_retention = (lys_day5 / lys_init) if lys_init > 0.0 else 0.0

        competitors_init = _strain_count(init_types, 2) + _strain_count(init_types, 3)
        competitors_day5 = _strain_count(day5_types, 2) + _strain_count(day5_types, 3)
        competitors_final = _strain_count(final_types, 2) + _strain_count(final_types, 3)

        events = last_step.get("events")
        if events is None:
            failures.append(f"missing /summary/{steps[-1]}/events")
            return {
                "path": str(path),
                "conservation_ok": conservation_ok,
                "termination_reason_code": term,
                "failures": failures,
            }

        ind_sec = _read_scalar(events, "cumulative_prophage_inducible_bacterium_seconds", 0.0)
        spont_exp = _read_scalar(events, "cumulative_prophage_spontaneous_expected_events", 0.0)
        nuc_exp = _read_scalar(events, "cumulative_prophage_nuclease_expected_events", 0.0)
        ros_exp = _read_scalar(events, "cumulative_prophage_ros_expected_events", 0.0)
        exo_exp = _read_scalar(events, "cumulative_prophage_exogenous_expected_events", 0.0)
        if "cumulative_prophage_expected_events_total" in events:
            pro_exp_tot = _read_scalar(events, "cumulative_prophage_expected_events_total", 0.0)
        else:
            pro_exp_tot = spont_exp + nuc_exp + ros_exp + exo_exp

        pro_obs = _read_scalar(events, "cumulative_prophage_inductions", 0.0)
        lytic_kills = _read_scalar(events, "cumulative_prophage_lytic_kills", 0.0)
        lysogen_conv = _read_scalar(events, "cumulative_prophage_lysogen_conversions", 0.0)
        virions_rel = _read_scalar(events, "cumulative_virions_released", 0.0)

        sos_sec = _read_scalar(events, "cumulative_sos_eligible_bacterium_seconds", 0.0)
        if "cumulative_sos_expected_events_total" in events:
            sos_exp_tot = _read_scalar(events, "cumulative_sos_expected_events_total", 0.0)
        else:
            sos_exp_tot = (
                _read_scalar(events, "cumulative_sos_basal_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_post_division_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_nuclease_cross_expected_events", 0.0)
                + _read_scalar(events, "cumulative_sos_ros_expected_events", 0.0)
            )
        sos_obs = _read_scalar(events, "cumulative_sos_inductions", 0.0)

    pro_poisson = exact_poisson_telemetry_check(
        pro_obs,
        pro_exp_tot,
        min_p_value=min_poisson_p,
        max_abs_z=max_poisson_z,
        channel="prophage",
    )
    sos_poisson = exact_poisson_telemetry_check(
        sos_obs,
        sos_exp_tot,
        min_p_value=min_poisson_p,
        max_abs_z=max_poisson_z,
        channel="sos",
    )
    if not pro_poisson["passed"]:
        failures.extend(pro_poisson["failures"])
    if not sos_poisson["passed"]:
        failures.extend(sos_poisson["failures"])

    h_nuclease = (nuc_exp / ind_sec) if ind_sec > 0.0 else math.nan
    h_spont = (spont_exp / ind_sec) if ind_sec > 0.0 else math.nan
    h_ros = (ros_exp / ind_sec) if ind_sec > 0.0 else math.nan
    h_total_obs = (pro_obs / ind_sec) if ind_sec > 0.0 else math.nan
    h_total_exp = (pro_exp_tot / ind_sec) if ind_sec > 0.0 else math.nan
    sec_to_prim = lytic_kills / max(pro_obs, 1.0)

    return {
        "path": str(path),
        "conservation_ok": conservation_ok,
        "termination_reason_code": term,
        "day5_step": day5_name,
        "competitors_init": competitors_init,
        "competitors_day5": competitors_day5,
        "competitors_final": competitors_final,
        "competitor_survived": bool(competitors_final > 0.0),
        "lysogens_init": lys_init,
        "lysogens_day5": lys_day5,
        "day5_lysogen_retention_fraction": lys_retention,
        "prophage_inducible_seconds": ind_sec,
        "prophage_observed": pro_obs,
        "prophage_expected_total": pro_exp_tot,
        "prophage_spontaneous_expected": spont_exp,
        "prophage_nuclease_expected": nuc_exp,
        "prophage_ros_expected": ros_exp,
        "prophage_exogenous_expected": exo_exp,
        "h_nuclease": h_nuclease,
        "h_spont": h_spont,
        "h_ros": h_ros,
        "h_total_obs": h_total_obs,
        "h_total_exp": h_total_exp,
        "secondary_lytic_kills": lytic_kills,
        "virions_released": virions_rel,
        "secondary_to_primary_ratio": sec_to_prim,
        "lysogenic_conversions": lysogen_conv,
        "sos_eligible_seconds": sos_sec,
        "sos_observed": sos_obs,
        "sos_expected_total": sos_exp_tot,
        "poisson_prophage": pro_poisson,
        "poisson_sos": sos_poisson,
        "failures": failures,
    }


def _check_wave_completeness(
    inspected: list[dict[str, Any]],
    expected_arm_ids: Sequence[str],
    wave_label: str,
) -> tuple[dict[str, Any], list[str]]:
    expected_set = {str(aid) for aid in expected_arm_ids}
    seen_counts: dict[str, int] = {}
    for row in inspected:
        aid = str(row.get("arm_id", ""))
        seen_counts[aid] = seen_counts.get(aid, 0) + 1

    duplicates = sorted(aid for aid, cnt in seen_counts.items() if cnt > 1)
    seen_set = set(seen_counts)
    missing = sorted(expected_set - seen_set)
    unexpected = sorted(seen_set - expected_set)

    failures: list[str] = []
    if duplicates:
        failures.append(f"{wave_label}: duplicate arm_id(s): {duplicates[:5]}")
    if missing:
        failures.append(
            f"{wave_label}: incomplete wave — missing {len(missing)} expected arm(s): {missing[:5]}"
        )
    if unexpected:
        failures.append(
            f"{wave_label}: unexpected arm_id(s) not in expected wave: {unexpected[:5]}"
        )

    completeness = {
        "expected_arm_count": len(expected_set),
        "evaluated_unique_arm_count": len(seen_set & expected_set),
        "missing_arm_count": len(missing),
        "duplicate_arm_ids": duplicates,
        "unexpected_arm_ids": unexpected,
        "wave_complete": len(failures) == 0,
    }
    return completeness, failures


def _summarize_stratified_group(
    rows: list[dict[str, Any]],
    *,
    n_boot: int,
    seed: int,
) -> dict[str, Any]:
    """Co-report all four mechanistic prophage channels + reservoir metrics for one arm group."""
    prim = [float(r["prophage_observed"]) for r in rows]
    h_nuc = [float(r["h_nuclease"]) for r in rows if math.isfinite(float(r["h_nuclease"]))]
    h_spont = [float(r["h_spont"]) for r in rows if math.isfinite(float(r["h_spont"]))]
    h_ros = [float(r["h_ros"]) for r in rows if math.isfinite(float(r["h_ros"]))]
    lytic = [float(r["secondary_lytic_kills"]) for r in rows]
    conv = [float(r["lysogenic_conversions"]) for r in rows]
    virions = [float(r["virions_released"]) for r in rows]
    ret = [float(r["day5_lysogen_retention_fraction"]) for r in rows]

    total_ind_sec = sum(float(r["prophage_inducible_seconds"]) for r in rows)
    pooled_h_nuc = (
        sum(float(r["prophage_nuclease_expected"]) for r in rows) / total_ind_sec
        if total_ind_sec > 0.0
        else math.nan
    )
    pooled_h_spont = (
        sum(float(r["prophage_spontaneous_expected"]) for r in rows) / total_ind_sec
        if total_ind_sec > 0.0
        else math.nan
    )
    pooled_h_ros = (
        sum(float(r["prophage_ros_expected"]) for r in rows) / total_ind_sec
        if total_ind_sec > 0.0
        else math.nan
    )
    pooled_pro_poisson = exact_poisson_telemetry_check(
        sum(float(r["prophage_observed"]) for r in rows),
        sum(float(r["prophage_expected_total"]) for r in rows),
        channel="pooled_prophage",
    )
    pooled_sos_poisson = exact_poisson_telemetry_check(
        sum(float(r["sos_observed"]) for r in rows),
        sum(float(r["sos_expected_total"]) for r in rows),
        channel="pooled_sos",
    )
    surv_hits = sum(1 for r in rows if r["competitor_survived"])

    return {
        "n": len(rows),
        "primary_prophage_induction": {
            "mean": float(np.mean(prim)),
            "median": float(np.median(prim)),
            "bootstrap_ci95": bootstrap_ci(prim, stat="mean", n_boot=n_boot, seed=seed),
        },
        "lysogen_normalized_hazard": {
            "pooled_inducible_bacterium_seconds": total_ind_sec,
            "h_nuclease": {
                "pooled_per_s": pooled_h_nuc,
                "pooled_bootstrap_ci95": bootstrap_ratio_ci(
                    [float(r["prophage_nuclease_expected"]) for r in rows],
                    [float(r["prophage_inducible_seconds"]) for r in rows],
                    n_boot=n_boot,
                    seed=seed + 1,
                )
                if total_ind_sec > 0.0
                else None,
                "mean_per_s": float(np.mean(h_nuc)) if h_nuc else math.nan,
                "mean_bootstrap_ci95": bootstrap_ci(h_nuc, stat="mean", n_boot=n_boot, seed=seed + 5)
                if h_nuc
                else None,
            },
            "h_spont": {
                "pooled_per_s": pooled_h_spont,
                "mean_per_s": float(np.mean(h_spont)) if h_spont else math.nan,
            },
            "h_ros": {
                "pooled_per_s": pooled_h_ros,
                "mean_per_s": float(np.mean(h_ros)) if h_ros else math.nan,
            },
        },
        "secondary_lytic_kills": {
            "mean": float(np.mean(lytic)),
            "median": float(np.median(lytic)),
            "bootstrap_ci95": bootstrap_ci(lytic, stat="mean", n_boot=n_boot, seed=seed + 2),
            "mean_virions_released": float(np.mean(virions)),
            "mean_secondary_to_primary_ratio": float(
                np.mean([float(r["secondary_to_primary_ratio"]) for r in rows])
            ),
        },
        "lysogenic_conversions": {
            "mean": float(np.mean(conv)),
            "median": float(np.median(conv)),
            "bootstrap_ci95": bootstrap_ci(conv, stat="mean", n_boot=n_boot, seed=seed + 3),
        },
        "reservoir_metrics": {
            "competitor_survival_wilson_ci95": wilson_ci(surv_hits, len(rows)),
            "day5_lysogen_retention_median": float(np.median(ret)),
            "day5_lysogen_retention_ci95": bootstrap_ci(ret, stat="median", n_boot=n_boot, seed=seed + 4),
        },
        "pooled_poisson_telemetry": {
            "prophage": pooled_pro_poisson,
            "sos": pooled_sos_poisson,
        },
    }


def _classify_phase_regime(
    group_summary: dict[str, Any],
    null_reference: dict[str, Any] | None,
) -> str:
    h_nuc = float(group_summary["lysogen_normalized_hazard"]["h_nuclease"]["pooled_per_s"])
    h_spont = float(group_summary["lysogen_normalized_hazard"]["h_spont"]["pooled_per_s"])
    ret_med = float(group_summary["reservoir_metrics"]["day5_lysogen_retention_median"])
    vir_mean = float(group_summary["secondary_lytic_kills"]["mean_virions_released"])

    if not math.isfinite(h_nuc) or h_nuc <= 0.1 * max(h_spont, 1.0e-12):
        return "SHIELDED_BASAL"

    if null_reference is not None:
        null_vir = float(null_reference["secondary_lytic_kills"]["mean_virions_released"])
        if vir_mean < null_vir and ret_med < 0.50:
            return "RESERVOIR_DEPLETION_DOMINATED"
        if vir_mean > null_vir and h_nuc > max(h_spont, 1.0e-12):
            return "DNASE_BOOMERANG_AMPLIFICATION"

    return "MIXED_TRANSITION"


def evaluate_f4a(
    arm_records: Sequence[dict[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    output_selection_path: str | Path | None = None,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20280451,
) -> dict[str, Any]:
    """Fail-closed Tier-1 evaluator for Wave F4a (comparator selection, B12 shielding, phase map)."""
    failures: list[str] = []
    inspected: list[dict[str, Any]] = []

    for rec in arm_records:
        if rec.get("treatment") in EXCLUDED_POSITIVE_CONTROLS or rec.get("arm_id") in EXCLUDED_POSITIVE_CONTROLS:
            failures.append(f"excluded control {rec.get('arm_id')!r} cannot enter Wave F4a evaluation")
            continue
        info = inspect_wave_f4_arm_hdf5(rec["h5_path"], max_clip_ratio=max_clip_ratio)
        row = {**rec, **info}
        inspected.append(row)
        if info["failures"]:
            failures.append(f"{rec.get('arm_id', info['path'])}: {'; '.join(info['failures'])}")

    # 1. ColE1 2x2 charge/burst comparator decomposition
    cole1_by_cand: dict[str, list[dict[str, Any]]] = {}
    for row in inspected:
        meta = row.get("metadata") or {}
        cand_id = row.get("comparator_candidate_id") or meta.get("comparator_candidate_id")
        if row.get("treatment") == "cole1" and cand_id:
            cole1_by_cand.setdefault(str(cand_id), []).append(row)

    candidate_evals: dict[str, dict[str, Any]] = {}
    passing_candidates: list[dict[str, Any]] = []
    for cand_id in sorted(cole1_by_cand.keys()):
        rows = cole1_by_cand[cand_id]
        n = len(rows)
        surv_hits = sum(1 for r in rows if r["competitor_survived"])
        surv_frac = surv_hits / float(n)
        ret_vals = [float(r["day5_lysogen_retention_fraction"]) for r in rows]
        ret_med = float(np.median(ret_vals))
        ret_pass_hits = sum(1 for v in ret_vals if v >= COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION)
        ret_pass_frac = ret_pass_hits / float(n)
        meta0 = rows[0].get("metadata") or {}
        pI = float(rows[0].get("cole1_pI", meta0.get("cole1_pI", 9.0)))
        burst = float(rows[0].get("cole1_burst_size", meta0.get("cole1_burst_size", 1.0e5)))
        passed_gate = (
            surv_frac >= COMPARATOR_MIN_SURVIVAL_FRACTION
            and ret_med >= COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION
            and ret_pass_frac >= COMPARATOR_MIN_SURVIVAL_FRACTION
        )
        entry = {
            "candidate_id": cand_id,
            "plasmid": "ColE1",
            "cole1_pI": pI,
            "cole1_retardation": retardation_from_pI(pI),
            "cole1_burst_size": burst,
            "n": n,
            "competitor_survival_fraction": surv_frac,
            "competitor_survival_wilson_ci95": wilson_ci(surv_hits, n),
            "day5_lysogen_retention_median": ret_med,
            "day5_lysogen_retention_pass_fraction": ret_pass_frac,
            "day5_lysogen_retention_ci95": bootstrap_ci(
                ret_vals, stat="median", n_boot=n_bootstrap, seed=bootstrap_seed
            ),
            "passes_comparator_gate": passed_gate,
            "stratified_summary": _summarize_stratified_group(
                rows, n_boot=n_bootstrap, seed=bootstrap_seed + 10
            ),
        }
        candidate_evals[cand_id] = entry
        if passed_gate:
            passing_candidates.append(entry)

    # Deterministic selection: highest survival, highest day-5 lysogen retention, closest to ColE2 transport
    passing_candidates.sort(
        key=lambda c: (
            -float(c["competitor_survival_fraction"]),
            -float(c["day5_lysogen_retention_median"]),
            abs(float(c["cole1_pI"]) - 6.5),
            abs(float(c["cole1_burst_size"]) - 5.0e4),
            str(c["candidate_id"]),
        )
    )
    selected_comp = passing_candidates[0] if passing_candidates else None
    if selected_comp is None:
        failures.append(
            "F4a comparator gate FAILED: zero ColE1 candidates achieved "
            f">={COMPARATOR_MIN_SURVIVAL_FRACTION:.0%} competitor survival and "
            f">={COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION:.0%} day-5 lysogen reservoir retention"
        )

    # 2. B12 shielding check (1 uM vs 1 pM human_commensal cole2)
    cole2_1pm = {
        int(r["seed"]): r
        for r in inspected
        if r.get("community") == "human_commensal"
        and r.get("treatment") == "cole2"
        and r.get("b12_label") == "1pM"
    }
    cole2_1um = {
        int(r["seed"]): r
        for r in inspected
        if r.get("community") == "human_commensal"
        and r.get("treatment") == "cole2"
        and r.get("b12_label") == "1uM"
    }
    shared_shield_seeds = sorted(set(cole2_1pm) & set(cole2_1um))
    shield_pairs: list[dict[str, Any]] = []
    sum_nuc_1pm = 0.0
    sum_sec_1pm = 0.0
    sum_nuc_1um = 0.0
    sum_sec_1um = 0.0
    for s in shared_shield_seeds:
        lo = cole2_1pm[s]
        hi = cole2_1um[s]
        h_lo = float(lo["h_nuclease"])
        h_hi = float(hi["h_nuclease"])
        if not (math.isfinite(h_lo) and h_lo > 0.0 and math.isfinite(h_hi)):
            failures.append(f"F4a shielding seed {s}: invalid/zero 1pM h_nuclease={h_lo!r}")
            atten = math.nan
        else:
            atten = 1.0 - (h_hi / h_lo)
            if atten < SHIELDING_MIN_ATTENUATION:
                failures.append(
                    f"F4a shielding seed {s}: attenuation={atten:.4f} < {SHIELDING_MIN_ATTENUATION}"
                )
        shield_pairs.append({"seed": s, "h_nuclease_1pM": h_lo, "h_nuclease_1uM": h_hi, "attenuation": atten})
        sum_nuc_1pm += float(lo["prophage_nuclease_expected"])
        sum_sec_1pm += float(lo["prophage_inducible_seconds"])
        sum_nuc_1um += float(hi["prophage_nuclease_expected"])
        sum_sec_1um += float(hi["prophage_inducible_seconds"])

    if sum_sec_1pm > 0.0 and sum_sec_1um > 0.0 and sum_nuc_1pm > 0.0:
        pooled_h_1pm = sum_nuc_1pm / sum_sec_1pm
        pooled_h_1um = sum_nuc_1um / sum_sec_1um
        pooled_atten = 1.0 - (pooled_h_1um / pooled_h_1pm)
        if pooled_atten < SHIELDING_MIN_ATTENUATION:
            failures.append(
                f"F4a pooled B12 shielding attenuation={pooled_atten:.4f} < {SHIELDING_MIN_ATTENUATION}"
            )
    else:
        pooled_h_1pm = math.nan
        pooled_h_1um = math.nan
        pooled_atten = math.nan
        failures.append("F4a missing paired 1pM/1uM cole2 arms for B12 shielding evaluation")

    # 3. Phase-boundary map & stratified 4-endpoint summary across all F4a groups
    grouped: dict[str, list[dict[str, Any]]] = {}
    for row in inspected:
        gid = str(row.get("group_id") or f"{row.get('community')}:{row.get('treatment')}:{row.get('b12_label')}")
        grouped.setdefault(gid, []).append(row)

    group_summaries: dict[str, dict[str, Any]] = {}
    for idx, gid in enumerate(sorted(grouped.keys())):
        gsum = _summarize_stratified_group(grouped[gid], n_boot=n_bootstrap, seed=bootstrap_seed + 100 + idx * 10)
        group_summaries[gid] = gsum
        if not gsum["pooled_poisson_telemetry"]["prophage"]["passed"]:
            failures.extend(gsum["pooled_poisson_telemetry"]["prophage"]["failures"])
        if not gsum["pooled_poisson_telemetry"]["sos"]["passed"]:
            failures.extend(gsum["pooled_poisson_telemetry"]["sos"]["failures"])

    kill_null_ref = group_summaries.get("phase_screen:human:cole2_kill_null:1pM")
    phase_boundary: dict[str, Any] = {}
    for gid, gsum in group_summaries.items():
        if gid.startswith("phase_screen:"):
            phase_boundary[gid] = {
                "regime_classification": _classify_phase_regime(gsum, kill_null_ref),
                "h_nuclease_pooled_per_s": gsum["lysogen_normalized_hazard"]["h_nuclease"]["pooled_per_s"],
                "day5_lysogen_retention_median": gsum["reservoir_metrics"]["day5_lysogen_retention_median"],
                "mean_primary_inductions": gsum["primary_prophage_induction"]["mean"],
                "mean_secondary_lytic_kills": gsum["secondary_lytic_kills"]["mean"],
                "mean_virions_released": gsum["secondary_lytic_kills"]["mean_virions_released"],
                "mean_lysogenic_conversions": gsum["lysogenic_conversions"]["mean"],
            }

    if expected_arm_ids is None:
        expected_ids = [a.arm_id for a in build_f4a_configs()]
    else:
        expected_ids = list(expected_arm_ids)
    completeness, comp_failures = _check_wave_completeness(inspected, expected_ids, "F4a")
    failures.extend(comp_failures)

    # Fail closed: F4a comparator selection may ONLY be signed PASSED when the full F4a
    # screen is complete and every arm conservation, Poisson, shielding, and comparator gate passed.
    f4a_all_passed = len(failures) == 0 and completeness["wave_complete"] and len(inspected) > 0
    comparator_gate_passed = (selected_comp is not None) and f4a_all_passed

    selection_body: dict[str, Any] = {
        "schema_version": "wave_f4a_comparator_selection.v1",
        "statistical_tier": TIER1_LABEL,
        "status": "PASSED_F4A_COMPARATOR_GATE" if comparator_gate_passed else "FAILED_F4A_COMPARATOR_GATE",
        "production_tag": "PRODUCTION_SIGNED_F4A" if comparator_gate_passed else "BLOCKED_F4A_GATE_FAILED",
        "comparator_gate_passed": comparator_gate_passed,
        "gate_thresholds": {
            "min_competitor_survival_fraction": COMPARATOR_MIN_SURVIVAL_FRACTION,
            "min_day5_lysogen_retention_fraction": COMPARATOR_MIN_DAY5_LYSOGEN_FRACTION,
        },
        "selected_comparator": None
        if selected_comp is None
        else {
            "candidate_id": selected_comp["candidate_id"],
            "plasmid": selected_comp["plasmid"],
            "cole1_pI": selected_comp["cole1_pI"],
            "cole1_retardation": selected_comp["cole1_retardation"],
            "cole1_burst_size": selected_comp["cole1_burst_size"],
            "competitor_survival_fraction": selected_comp["competitor_survival_fraction"],
            "day5_lysogen_retention_median": selected_comp["day5_lysogen_retention_median"],
            "day5_lysogen_retention_pass_fraction": selected_comp["day5_lysogen_retention_pass_fraction"],
        },
        "gate_failures": list(failures),
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
    }
    sel_hash = hashlib.sha256(dumps_strict_json(selection_body).encode("utf-8")).hexdigest()
    selection_artifact = {**selection_body, "selection_sha256": sel_hash}
    if output_selection_path is not None:
        write_text_file(output_selection_path, dumps_strict_json(selection_artifact), allow_external=True)

    # Top-level stratified endpoint aggregation across evaluated groups
    stratified_endpoints = {
        "primary_prophage_induction": {
            gid: gsum["primary_prophage_induction"] for gid, gsum in group_summaries.items()
        },
        "lysogen_normalized_hazard": {
            "h_nuclease": {
                gid: gsum["lysogen_normalized_hazard"]["h_nuclease"] for gid, gsum in group_summaries.items()
            },
            "h_spont": {
                gid: gsum["lysogen_normalized_hazard"]["h_spont"] for gid, gsum in group_summaries.items()
            },
            "h_ros": {
                gid: gsum["lysogen_normalized_hazard"]["h_ros"] for gid, gsum in group_summaries.items()
            },
        },
        "secondary_lytic_kills": {
            gid: gsum["secondary_lytic_kills"] for gid, gsum in group_summaries.items()
        },
        "lysogenic_conversions": {
            gid: gsum["lysogenic_conversions"] for gid, gsum in group_summaries.items()
        },
    }

    report = sanitize_for_json(
        {
            "stage": "F4a",
            "statistical_tier": TIER1_LABEL,
            "barred_from_manuscript_null_or_interaction_claims": True,
            "reservoir_depletion_stratified": True,
            "unstratified_suppression_claim_barred": True,
            "passed": len(failures) == 0 and completeness["wave_complete"] and len(inspected) > 0,
            "n_arms_evaluated": len(inspected),
            "completeness": completeness,
            "all_arms_conservation_ok": all(r["conservation_ok"] for r in inspected) and bool(inspected),
            "all_arms_horizon_reached": (
                all(r["termination_reason_code"] == 0 for r in inspected) and bool(inspected)
            ),
            "comparator_decomposition": candidate_evals,
            "comparator_selection": selection_artifact,
            "b12_shielding_check": {
                "pair_count": len(shield_pairs),
                "pooled_h_nuclease_1pM_per_s": pooled_h_1pm,
                "pooled_h_nuclease_1uM_per_s": pooled_h_1um,
                "pooled_attenuation": pooled_atten,
                "min_attenuation_gate": SHIELDING_MIN_ATTENUATION,
                "passed": bool(math.isfinite(pooled_atten) and pooled_atten >= SHIELDING_MIN_ATTENUATION),
                "pairs": shield_pairs,
            },
            "phase_boundary_map": phase_boundary,
            "stratified_endpoints": stratified_endpoints,
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "failures": failures,
        }
    )
    assert_stratified_prophage_summary(report)
    return report


def _extract_endpoint_value(row: dict[str, Any], endpoint: str) -> float:
    if endpoint == "primary_prophage_induction":
        return float(row["prophage_observed"])
    if endpoint == "lysogen_normalized_hazard":
        return float(row["h_nuclease"])
    if endpoint == "secondary_lytic_kills":
        return float(row["secondary_lytic_kills"])
    if endpoint == "lysogenic_conversions":
        return float(row["lysogenic_conversions"])
    raise ValueError(f"Unknown stratified endpoint: {endpoint!r}")


def evaluate_f4b(
    arm_records: Sequence[dict[str, Any]],
    *,
    expected_arm_ids: Sequence[str] | None = None,
    output_hazard_handoff_path: str | Path | None = None,
    max_clip_ratio: float = DEFAULT_MAX_CLIP_RATIO,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20280551,
    tost_bounds_by_endpoint: dict[str, tuple[float, float]] | None = None,
    upstream_git_sha: str | None = None,
    ecr_image: str | None = None,
) -> dict[str, Any]:
    """Fail-closed Tier-2 confirmatory evaluator for Wave F4b (4 stratified endpoints + 2x2 + handoff)."""
    default_tost: dict[str, tuple[float, float]] = {
        "primary_prophage_induction": (-2.0, 2.0),
        "lysogen_normalized_hazard": (-1.0e-8, 1.0e-8),
        "secondary_lytic_kills": (-5.0, 5.0),
        "lysogenic_conversions": (-2.0, 2.0),
    }
    tost_bounds = {**default_tost, **(tost_bounds_by_endpoint or {})}

    failures: list[str] = []
    inspected: list[dict[str, Any]] = []
    for rec in arm_records:
        if rec.get("treatment") in EXCLUDED_POSITIVE_CONTROLS or rec.get("arm_id") in EXCLUDED_POSITIVE_CONTROLS:
            failures.append(f"excluded control {rec.get('arm_id')!r} cannot enter Wave F4b evaluation")
            continue
        info = inspect_wave_f4_arm_hdf5(rec["h5_path"], max_clip_ratio=max_clip_ratio)
        row = {**rec, **info}
        inspected.append(row)
        if info["failures"]:
            failures.append(f"{rec.get('arm_id', info['path'])}: {'; '.join(info['failures'])}")

    # Group by (producer_state, treatment, b12_label)
    cell_rows: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    cell_by_seed: dict[tuple[str, str, str], dict[int, dict[str, Any]]] = {}
    for row in inspected:
        key = (
            str(row.get("producer_state", "susceptible")),
            str(row.get("treatment", "")),
            str(row.get("b12_label", "")),
        )
        cell_rows.setdefault(key, []).append(row)
        cell_by_seed.setdefault(key, {})[int(row["seed"])] = row

    cell_summaries: dict[str, dict[str, Any]] = {}
    for idx, key in enumerate(sorted(cell_rows.keys())):
        label = f"{key[0]}:{key[1]}:{key[2]}"
        csum = _summarize_stratified_group(
            cell_rows[key], n_boot=n_bootstrap, seed=bootstrap_seed + idx * 10
        )
        cell_summaries[label] = csum
        if not csum["pooled_poisson_telemetry"]["prophage"]["passed"]:
            failures.extend(csum["pooled_poisson_telemetry"]["prophage"]["failures"])
        if not csum["pooled_poisson_telemetry"]["sos"]["passed"]:
            failures.extend(csum["pooled_poisson_telemetry"]["sos"]["failures"])

    # Build paired pairwise contrasts and 2x2 B12 x Treatment interactions per producer_state & endpoint
    pairwise_contrasts: dict[str, dict[str, Any]] = {}
    interactions_2x2: dict[str, dict[str, Any]] = {}
    producer_states = sorted({k[0] for k in cell_rows})

    for p_state in producer_states:
        contrast_specs: list[tuple[str, tuple[str, str, str], tuple[str, str, str]]] = [
            (
                f"{p_state}:cole2_vs_kill_null@1pM",
                (p_state, "cole2", "1pM"),
                (p_state, "cole2_kill_null", "1pM"),
            ),
            (
                f"{p_state}:cole2_vs_kill_null@1uM",
                (p_state, "cole2", "1uM"),
                (p_state, "cole2_kill_null", "1uM"),
            ),
            (
                f"{p_state}:cole2_vs_comparator@1pM",
                (p_state, "cole2", "1pM"),
                (p_state, "matched_non_dnase_comparator", "1pM"),
            ),
            (
                f"{p_state}:cole2_vs_comparator@1uM",
                (p_state, "cole2", "1uM"),
                (p_state, "matched_non_dnase_comparator", "1uM"),
            ),
            (
                f"{p_state}:cole2_1pM_vs_1uM",
                (p_state, "cole2", "1pM"),
                (p_state, "cole2", "1uM"),
            ),
        ]
        present_specs = [
            spec for spec in contrast_specs if spec[1] in cell_by_seed and spec[2] in cell_by_seed
        ]
        n_family = max(1, len(present_specs))

        for endpoint in STRATIFIED_PROPHAGE_ENDPOINTS:
            lo_b, hi_b = tost_bounds[endpoint]
            ep_contrasts: dict[str, Any] = {}
            raw_p_t: list[float] = []
            raw_p_w: list[float] = []
            ordered_names: list[str] = []

            for c_idx, (cname, k_a, k_b) in enumerate(present_specs):
                shared = sorted(set(cell_by_seed[k_a]) & set(cell_by_seed[k_b]))
                if len(shared) < 2:
                    continue
                deltas = np.array(
                    [
                        _extract_endpoint_value(cell_by_seed[k_a][s], endpoint)
                        - _extract_endpoint_value(cell_by_seed[k_b][s], endpoint)
                        for s in shared
                    ],
                    dtype=np.float64,
                )
                stat_res = paired_effect_size_dz(
                    deltas,
                    n_boot=n_bootstrap,
                    seed=bootstrap_seed + 500 + c_idx,
                    n_comparisons=n_family,
                )
                stat_res["tost_equivalence"] = tost_equivalence(
                    deltas, delta_low=lo_b, delta_high=hi_b
                )
                ep_contrasts[cname] = stat_res
                ordered_names.append(cname)
                raw_p_t.append(float(stat_res["p_value_paired_t"]))
                raw_p_w.append(float(stat_res["p_value_wilcoxon"]))

            adj_t = holm_bonferroni_adjust(raw_p_t)
            adj_w = holm_bonferroni_adjust(raw_p_w)
            for cname, pt_adj, pw_adj in zip(ordered_names, adj_t, adj_w, strict=True):
                ep_contrasts[cname]["holm_p_value_paired_t"] = pt_adj
                ep_contrasts[cname]["holm_p_value_wilcoxon"] = pw_adj

            pairwise_contrasts.setdefault(endpoint, {}).update(ep_contrasts)

        # 2x2 B12 (1pM vs 1uM) x Treatment interactions
        inter_specs: list[tuple[str, str]] = [
            ("cole2_vs_kill_null", "cole2_kill_null"),
            ("cole2_vs_comparator", "matched_non_dnase_comparator"),
        ]
        present_inters = [
            (iname, ref_trt)
            for iname, ref_trt in inter_specs
            if all(
                (p_state, trt, b12) in cell_by_seed
                for trt in ("cole2", ref_trt)
                for b12 in ("1pM", "1uM")
            )
        ]
        n_inter_fam = max(1, len(present_inters))
        for endpoint in STRATIFIED_PROPHAGE_ENDPOINTS:
            lo_b, hi_b = tost_bounds[endpoint]
            ep_inters: dict[str, Any] = {}
            raw_p_t = []
            raw_p_w = []
            ordered_names = []
            for i_idx, (iname, ref_trt) in enumerate(present_inters):
                k00 = (p_state, ref_trt, "1uM")
                k01 = (p_state, ref_trt, "1pM")
                k10 = (p_state, "cole2", "1uM")
                k11 = (p_state, "cole2", "1pM")
                shared = sorted(
                    set(cell_by_seed[k00])
                    & set(cell_by_seed[k01])
                    & set(cell_by_seed[k10])
                    & set(cell_by_seed[k11])
                )
                if len(shared) < 2:
                    continue
                inter_res = two_by_two_paired_interaction(
                    [_extract_endpoint_value(cell_by_seed[k00][s], endpoint) for s in shared],
                    [_extract_endpoint_value(cell_by_seed[k01][s], endpoint) for s in shared],
                    [_extract_endpoint_value(cell_by_seed[k10][s], endpoint) for s in shared],
                    [_extract_endpoint_value(cell_by_seed[k11][s], endpoint) for s in shared],
                    tost_bounds=(lo_b, hi_b),
                    n_comparisons=n_inter_fam,
                    n_boot=n_bootstrap,
                    seed=bootstrap_seed + 900 + i_idx,
                )
                full_name = f"{p_state}:b12_x_{iname}"
                ep_inters[full_name] = inter_res
                ordered_names.append(full_name)
                raw_p_t.append(float(inter_res["p_value_paired_t"]))
                raw_p_w.append(float(inter_res["p_value_wilcoxon"]))
            adj_t = holm_bonferroni_adjust(raw_p_t)
            adj_w = holm_bonferroni_adjust(raw_p_w)
            for fname, pt_adj, pw_adj in zip(ordered_names, adj_t, adj_w, strict=True):
                ep_inters[fname]["holm_p_value_paired_t"] = pt_adj
                ep_inters[fname]["holm_p_value_wilcoxon"] = pw_adj
            interactions_2x2.setdefault(endpoint, {}).update(ep_inters)

    # Calibrated prophage_inducible_hazard_per_s handoff for Layer-3 Track C sensitivity checks
    susc_1pm = cell_rows.get(("susceptible", "cole2", "1pM"), [])
    susc_1um = cell_rows.get(("susceptible", "cole2", "1uM"), [])
    handoff_failures: list[str] = []
    if len(susc_1pm) < 20 or len(susc_1um) < 20:
        handoff_failures.append(
            f"Layer-3 hazard handoff requires Tier-2 n>=20 paired cole2 1pM/1uM arms "
            f"(got 1pM={len(susc_1pm)}, 1uM={len(susc_1um)})"
        )

    def _pooled_hazard(rows: list[dict[str, Any]], key: str) -> float:
        denom = sum(float(r["prophage_inducible_seconds"]) for r in rows)
        if denom <= 0.0:
            return math.nan
        return sum(float(r[key]) for r in rows) / denom

    h_nuc_1pm = _pooled_hazard(susc_1pm, "prophage_nuclease_expected")
    h_nuc_1um = _pooled_hazard(susc_1um, "prophage_nuclease_expected")
    h_spont_cal = _pooled_hazard(susc_1pm, "prophage_spontaneous_expected")
    h_ros_cal = _pooled_hazard(susc_1pm, "prophage_ros_expected")
    h_tot_1pm = _pooled_hazard(susc_1pm, "prophage_expected_total")
    h_tot_1um = _pooled_hazard(susc_1um, "prophage_expected_total")

    shield_atten = (
        1.0 - (h_nuc_1um / h_nuc_1pm)
        if math.isfinite(h_nuc_1pm) and h_nuc_1pm > 0.0 and math.isfinite(h_nuc_1um)
        else math.nan
    )
    if not (math.isfinite(shield_atten) and shield_atten >= SHIELDING_MIN_ATTENUATION):
        handoff_failures.append(
            f"F4b B12 shielding attenuation={shield_atten!r} < {SHIELDING_MIN_ATTENUATION}"
        )

    if expected_arm_ids is not None and len(expected_arm_ids) > 0:
        completeness, comp_failures = _check_wave_completeness(inspected, expected_arm_ids, "F4b")
        failures.extend(comp_failures)
    else:
        seen_ids = [str(r.get("arm_id", "")) for r in inspected]
        counts: dict[str, int] = {}
        for aid in seen_ids:
            counts[aid] = counts.get(aid, 0) + 1
        duplicates = sorted(aid for aid, cnt in counts.items() if cnt > 1)
        failures.append(
            "F4b completeness check requires authoritative expected_arm_ids "
            "(pass --manifest <manifest_f4b_*.json>)"
        )
        if duplicates:
            failures.append(f"F4b duplicate arm_id(s): {duplicates[:5]}")
        completeness = {
            "expected_arm_count": None,
            "evaluated_unique_arm_count": len(set(seen_ids)),
            "missing_arm_count": None,
            "duplicate_arm_ids": duplicates,
            "unexpected_arm_ids": [],
            "wave_complete": False,
        }

    all_passed = len(failures) == 0 and completeness["wave_complete"] and len(inspected) > 0
    handoff_passed = all_passed and len(handoff_failures) == 0 and math.isfinite(h_tot_1pm) and h_tot_1pm > 0.0

    hazard_handoff = sanitize_for_json(
        {
            "schema_version": "wave_f4b_prophage_hazard_handoff.v1",
            "status": "CALIBRATED_POST_WAVE_F4" if handoff_passed else "REJECTED_GATE_FAILED",
            "target_consumer": "layer3_track_c_sensitivity",
            "statistical_tier": TIER2_LABEL,
            "prophage_inducible_hazard_per_s": {
                "h_nuclease_1pM_per_s": h_nuc_1pm,
                "h_nuclease_1uM_per_s": h_nuc_1um,
                "h_spont_per_s": h_spont_cal,
                "h_ros_per_s": h_ros_cal,
                "h_total_1pM_per_s": h_tot_1pm,
                "h_total_1uM_per_s": h_tot_1um,
                "b12_shielding_attenuation": shield_atten,
                "n_1pM": len(susc_1pm),
                "n_1uM": len(susc_1um),
                "h_nuclease_1pM_bootstrap_ci95": bootstrap_ratio_ci(
                    [float(r["prophage_nuclease_expected"]) for r in susc_1pm],
                    [float(r["prophage_inducible_seconds"]) for r in susc_1pm],
                    n_boot=n_bootstrap,
                    seed=bootstrap_seed + 1200,
                )
                if susc_1pm
                else None,
            },
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "upstream_git_sha": upstream_git_sha,
            "ecr_image": ecr_image,
            "gate_failures": list(failures) + handoff_failures,
        }
    )
    if output_hazard_handoff_path is not None:
        write_text_file(
            output_hazard_handoff_path,
            dumps_strict_json(hazard_handoff),
            allow_external=True,
        )

    stratified_endpoints = {
        "primary_prophage_induction": {
            lbl: csum["primary_prophage_induction"] for lbl, csum in cell_summaries.items()
        },
        "lysogen_normalized_hazard": {
            "h_nuclease": {
                lbl: csum["lysogen_normalized_hazard"]["h_nuclease"] for lbl, csum in cell_summaries.items()
            },
            "h_spont": {
                lbl: csum["lysogen_normalized_hazard"]["h_spont"] for lbl, csum in cell_summaries.items()
            },
            "h_ros": {
                lbl: csum["lysogen_normalized_hazard"]["h_ros"] for lbl, csum in cell_summaries.items()
            },
        },
        "secondary_lytic_kills": {
            lbl: csum["secondary_lytic_kills"] for lbl, csum in cell_summaries.items()
        },
        "lysogenic_conversions": {
            lbl: csum["lysogenic_conversions"] for lbl, csum in cell_summaries.items()
        },
    }

    report = sanitize_for_json(
        {
            "stage": "F4b",
            "statistical_tier": TIER2_LABEL,
            "reservoir_depletion_stratified": True,
            "unstratified_suppression_claim_barred": True,
            "passed": all_passed,
            "n_arms_evaluated": len(inspected),
            "completeness": completeness,
            "all_arms_conservation_ok": all(r["conservation_ok"] for r in inspected) and bool(inspected),
            "all_arms_horizon_reached": (
                all(r["termination_reason_code"] == 0 for r in inspected) and bool(inspected)
            ),
            "cell_summaries": cell_summaries,
            "stratified_endpoints": stratified_endpoints,
            "pairwise_contrasts": pairwise_contrasts,
            "two_by_two_interactions": interactions_2x2,
            "layer3_hazard_handoff": hazard_handoff,
            "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
            "failures": failures,
        }
    )
    assert_stratified_prophage_summary(report)
    return report
