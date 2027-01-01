"""Fail-closed PatchTableV2 assembly and acceptance gate for Cycle 8 Wave F2.

Validates ``data/patch_table_v2_locked.json`` against live
``data/patch_table_v2_schema_v2.json`` (``Draft202012Validator`` with builtin
structural fallback) and enforces every Wave F2 quantitative acceptance rule:
  - ``n >= 10`` on every knot and every ``KnotStat``
  - ``ci95_rel_half_width_pct <= 15.0%`` on every knot (emitting an adaptive
    escalation plan whenever empirical ``CV > 0.21`` or CI > 15%)
  - 4 held-out midpoint ``supply_mult`` knots (``0.35, 0.71, 1.41, 2.83``) with
    recomputed log-linear interpolation relative error ``<= 15.0%`` on both
    ``k_micro_per_mm2`` and ``mu_gross_per_s``
  - ``INV-A2`` ordering ``K_micro(outer/exposed) >= K_micro(inner/crypt)``
  - nonnegative internal ``negative_o2_excursions`` diagnostics, with acceptance
    enforced through the amended terminal O2 closure contract
  - ``max_terminal_o2_negative_cells == 0``, ``max_delivery_infeasible_steps == 0``,
    and ``strict_zero_reaction_clip_violations == 0``
  - ``max_all_species_clip_to_flux_ratio <= 1e-4``
  - ``wave_f0_signed_pass == True``
  - immutable permanent ``ecr_archival_tag`` (``campaign-*`` or ``release-*``)
  - canonical 4-regime DtN ``oxygen_preset_hash == "7bfe901346d98657"``
  - ``0`` supercritical Layer-2 -> Layer-3 takeovers across ``>= 10`` coupled seeds
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.ecr_guard import ARCHIVAL_TAG_RE, EXPIRING_TAG_PREFIXES
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

from wave_f2 import (
    ALLOWED_BIO_DT_S,
    BIOSAFETY_SCOPE_BOUNDARIES,
    CANONICAL_OXYGEN_PRESET_HASH,
    CV_ADAPTIVE_ESCALATION_THRESHOLD,
    MAX_CLIP_TO_FLUX_RATIO,
    MAX_KNOT_CI95_REL_HALF_WIDTH_PCT,
    MAX_MIDPOINT_INTERP_REL_ERR_PCT,
    MIN_COUPLED_TAKEOVER_SEEDS,
    MIN_SEEDS_PER_KNOT,
    SCHEMA_V2_CALIBRATED_STATUS,
)
from wave_f2.configs import (
    load_post_wave_f1_t_unit_patch,
    load_ptv2_campaign_module,
)
from wave_f2.manifests import assert_no_quarantined_constants, dumps_strict_json

LIVE_SCHEMA_V2_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"
REQUIRED_KNOT_STAT_KEYS: tuple[str, ...] = (
    "mu_gross_per_s",
    "k_micro_per_mm2",
    "k_micro_cells",
    "shed_rate_per_s",
    "b_peak_cells",
)
PRIMARY_CI_GATED_STAT_KEYS: tuple[str, ...] = ("k_micro_per_mm2", "mu_gross_per_s")
DEFAULT_TAKEOVER_LOG10_CFU_ML_CEILING: float = 7.5
DEFAULT_MUCOSA_FRAC_OF_1E8_CEILING: float = 0.05
DEFAULT_MUCOSA_FRAC_OF_1E8_FLOOR: float = 1.0e-3
DEFAULT_FOCAL_MUCOSA_CELLS_FLOOR: float = 100.0
_SHA256_HEX_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def _is_finite_number(val: Any) -> bool:
    return not isinstance(val, bool) and isinstance(val, (int, float)) and math.isfinite(float(val))


def _check_ecr_archival_tag(tag: Any) -> str | None:
    if not isinstance(tag, str) or not tag:
        return f"missing or non-string ecr_archival_tag: {tag!r}"
    if any(tag.startswith(prefix) for prefix in EXPIRING_TAG_PREFIXES):
        return f"lifecycle-expiring ecr_archival_tag rejected: {tag!r}"
    if not ARCHIVAL_TAG_RE.fullmatch(tag):
        return f"mutable or non-archival ecr_archival_tag rejected: {tag!r}"
    return None


def _recompute_ci95_half_width_pct(mean: float, sd: float, n: int, mod: Any) -> float:
    if mean <= 0.0:
        return 0.0
    cv = sd / mean
    return float((mod._t95_crit(n) * cv / math.sqrt(n)) * 100.0)


def _normalize_sha256(val: Any) -> str | None:
    if not isinstance(val, str):
        return None
    stripped = val.strip().lower()
    return stripped if _SHA256_HEX_RE.fullmatch(stripped) else None


def _extract_mapping_table_sha256(
    payload: Mapping[str, Any],
    *,
    context: str,
) -> tuple[str | None, list[str]]:
    """Extract and validate an optional executed ``patch_table_sha256`` from a dict."""
    errors: list[str] = []
    candidates: list[str] = []
    raw_direct = payload.get("patch_table_sha256")
    if raw_direct is not None:
        norm = _normalize_sha256(raw_direct)
        if norm is None:
            errors.append(f"{context}: invalid patch_table_sha256={raw_direct!r}")
        else:
            candidates.append(norm)
    pt_block = payload.get("patch_table_v2")
    if isinstance(pt_block, Mapping) and pt_block.get("sha256") is not None:
        norm = _normalize_sha256(pt_block.get("sha256"))
        if norm is None:
            errors.append(f"{context}: invalid patch_table_v2.sha256={pt_block.get('sha256')!r}")
        else:
            candidates.append(norm)
    unique = sorted(set(candidates))
    if len(unique) > 1:
        errors.append(
            f"{context}: conflicting patch_table_sha256 values {unique}"
        )
        return None, errors
    return (unique[0] if unique else None), errors


def _evaluate_coupled_takeover_check(
    coupled_records: Sequence[dict[str, Any]] | Mapping[str, Any] | None,
    *,
    require_coupled_check: bool,
    min_seeds: int = MIN_COUPLED_TAKEOVER_SEEDS,
    lumen_log10_ceiling: float = DEFAULT_TAKEOVER_LOG10_CFU_ML_CEILING,
    mucosa_frac_ceiling: float = DEFAULT_MUCOSA_FRAC_OF_1E8_CEILING,
    mucosa_frac_floor: float = DEFAULT_MUCOSA_FRAC_OF_1E8_FLOOR,
    focal_mucosa_cells_floor: float = DEFAULT_FOCAL_MUCOSA_CELLS_FLOOR,
    expected_patch_table_sha256: str | None = None,
    coupled_takeover_table_sha256: str | None = None,
    require_table_digest_match: bool = False,
) -> tuple[dict[str, Any], list[str]]:
    if coupled_records is None:
        report = {
            "evaluated": False,
            "required": require_coupled_check,
            "n_unique_seeds": 0,
            "n_supercritical_takeovers": None,
            "n_mucosal_collapses": None,
            "expected_patch_table_sha256": _normalize_sha256(expected_patch_table_sha256),
            "executed_patch_table_sha256": None,
            "table_digest_match_required": require_table_digest_match,
            "table_digest_matched": None,
            "passed": not require_coupled_check,
        }
        failures = (
            ["missing mandatory 10-seed coupled Layer-2->Layer-3 takeover check"]
            if require_coupled_check
            else []
        )
        return report, failures

    failures: list[str] = []
    envelope_digests: set[str] = set()
    if coupled_takeover_table_sha256 is not None:
        norm_arg = _normalize_sha256(coupled_takeover_table_sha256)
        if norm_arg is None:
            failures.append(
                f"invalid coupled_takeover_table_sha256={coupled_takeover_table_sha256!r}"
            )
        else:
            envelope_digests.add(norm_arg)

    if isinstance(coupled_records, Mapping):
        env_sha, env_errs = _extract_mapping_table_sha256(
            coupled_records, context="coupled takeover report"
        )
        failures.extend(env_errs)
        if env_sha is not None:
            envelope_digests.add(env_sha)
        raw_records = coupled_records.get("records")
        if not isinstance(raw_records, list):
            failures.append("coupled takeover report mapping missing list 'records'")
            records_iter: Sequence[Any] = ()
        else:
            records_iter = raw_records
    else:
        records_iter = coupled_records

    seen_seeds: set[int] = set()
    duplicate_seeds: list[int] = []
    takeover_seeds: list[int] = []
    collapse_seeds: list[int] = []
    missing_terminal_seeds: list[int] = []
    record_digests: set[str] = set()
    missing_record_digest_seeds: list[int] = []

    for idx, rec in enumerate(records_iter):
        if not isinstance(rec, Mapping) or "seed" not in rec or isinstance(rec["seed"], bool):
            failures.append(f"coupled takeover record #{idx} missing integer 'seed'")
            continue
        seed = int(rec["seed"])
        if seed in seen_seeds:
            duplicate_seeds.append(seed)
            continue
        seen_seeds.add(seed)

        rec_sha, rec_sha_errs = _extract_mapping_table_sha256(
            rec, context=f"coupled takeover seed {seed}"
        )
        failures.extend(rec_sha_errs)
        if rec_sha is not None:
            record_digests.add(rec_sha)
        elif not rec_sha_errs:
            missing_record_digest_seeds.append(seed)

        triggered = bool(rec.get("supercritical_takeover") is True)
        if "lumen_log10_cfu_ml" in rec and rec["lumen_log10_cfu_ml"] is not None:
            raw_lumen = rec["lumen_log10_cfu_ml"]
            if not _is_finite_number(raw_lumen) or float(raw_lumen) >= lumen_log10_ceiling:
                triggered = True
        if "mucosa_frac_of_1e8" in rec and rec["mucosa_frac_of_1e8"] is not None:
            raw_muc = rec["mucosa_frac_of_1e8"]
            if not _is_finite_number(raw_muc) or float(raw_muc) > mucosa_frac_ceiling:
                triggered = True
        if triggered:
            takeover_seeds.append(seed)

        collapsed = bool(rec.get("mucosal_collapse") is True)
        term_frac = rec.get("terminal_mucosa_frac_of_1e8")
        term_focal = rec.get("terminal_raw_focal_mucosa_cells")
        if (term_frac is None or term_focal is None) and require_coupled_check:
            missing_terminal_seeds.append(seed)
        if term_frac is not None and (
            not _is_finite_number(term_frac) or float(term_frac) < mucosa_frac_floor
        ):
            collapsed = True
        if term_focal is not None and (
            not _is_finite_number(term_focal) or float(term_focal) < focal_mucosa_cells_floor
        ):
            collapsed = True
        if collapsed:
            collapse_seeds.append(seed)

    if duplicate_seeds:
        failures.append(f"coupled takeover check has duplicate seeds: {sorted(duplicate_seeds)}")
    if len(seen_seeds) < min_seeds:
        failures.append(
            f"coupled Layer-2->Layer-3 takeover check requires >= {min_seeds} unique seeds, "
            f"got {len(seen_seeds)}"
        )
    if takeover_seeds:
        failures.append(
            f"supercritical Layer-2->Layer-3 takeover detected in {len(takeover_seeds)} seed(s): "
            f"{sorted(takeover_seeds)}"
        )
    if collapse_seeds:
        failures.append(
            f"mucosal collapse detected in {len(collapse_seeds)} seed(s): "
            f"{sorted(collapse_seeds)}"
        )
    if missing_terminal_seeds:
        failures.append(
            "coupled takeover check missing required terminal mucosal floor fields "
            "(terminal_mucosa_frac_of_1e8, terminal_raw_focal_mucosa_cells) in "
            f"{len(missing_terminal_seeds)} seed(s): {sorted(missing_terminal_seeds)}"
        )

    expected_sha = (
        _normalize_sha256(expected_patch_table_sha256)
        if expected_patch_table_sha256 is not None
        else None
    )
    if expected_patch_table_sha256 is not None and expected_sha is None:
        failures.append(f"invalid expected_patch_table_sha256={expected_patch_table_sha256!r}")

    all_digests = envelope_digests | record_digests
    executed_sha: str | None = None
    table_digest_matched: bool | None = None
    if len(all_digests) > 1:
        failures.append(
            f"coupled takeover provenance mixes multiple patch_table_sha256 digests: "
            f"{sorted(all_digests)}"
        )
        table_digest_matched = False
    elif len(all_digests) == 1:
        executed_sha = next(iter(all_digests))
        if not envelope_digests and missing_record_digest_seeds:
            failures.append(
                "coupled takeover check mixes stamped and unstamped records; missing "
                f"patch_table_sha256 on seed(s): {sorted(missing_record_digest_seeds)}"
            )
            table_digest_matched = False
        elif expected_sha is not None:
            table_digest_matched = executed_sha == expected_sha
            if not table_digest_matched:
                failures.append(
                    f"coupled takeover executed patch_table_sha256={executed_sha} does not match "
                    f"validated patch table sha256={expected_sha}"
                )
        elif require_table_digest_match:
            failures.append(
                "strict coupled takeover table digest match requested without expected_patch_table_sha256"
            )
            table_digest_matched = False
    elif require_table_digest_match:
        failures.append(
            "coupled takeover report missing executed patch_table_sha256 provenance required "
            "to match the validated patch table"
        )
        table_digest_matched = False

    passed = len(failures) == 0
    return (
        {
            "evaluated": True,
            "required": require_coupled_check,
            "n_unique_seeds": len(seen_seeds),
            "min_required_seeds": min_seeds,
            "n_supercritical_takeovers": len(takeover_seeds),
            "supercritical_seeds": sorted(takeover_seeds),
            "n_mucosal_collapses": len(collapse_seeds),
            "mucosal_collapse_seeds": sorted(collapse_seeds),
            "missing_terminal_mucosa_seeds": sorted(missing_terminal_seeds),
            "lumen_log10_ceiling": lumen_log10_ceiling,
            "mucosa_frac_ceiling": mucosa_frac_ceiling,
            "mucosa_frac_floor": mucosa_frac_floor,
            "focal_mucosa_cells_floor": focal_mucosa_cells_floor,
            "expected_patch_table_sha256": expected_sha,
            "executed_patch_table_sha256": executed_sha,
            "table_digest_match_required": require_table_digest_match,
            "table_digest_matched": table_digest_matched,
            "passed": passed,
        },
        failures,
    )


def _validate_provenance_block(
    table: dict[str, Any],
    *,
    require_calibrated_t_unit: bool,
) -> tuple[dict[str, Any], list[str]]:
    failures: list[str] = []
    prov = table.get("provenance")
    if not isinstance(prov, dict):
        return {}, ["missing provenance object"]

    if prov.get("oxygen_preset_hash") != CANONICAL_OXYGEN_PRESET_HASH:
        failures.append(
            f"oxygen_preset_hash={prov.get('oxygen_preset_hash')!r} != "
            f"canonical {CANONICAL_OXYGEN_PRESET_HASH!r}"
        )
    max_negative = prov.get("max_negative_o2_excursions")
    if isinstance(max_negative, bool) or not isinstance(max_negative, int) or max_negative < 0:
        failures.append(
            f"max_negative_o2_excursions={max_negative!r} must be a nonnegative internal diagnostic count"
        )
    mod = load_ptv2_campaign_module()
    if prov.get("o2_closure_semantics") != mod.AMENDED_O2_CLOSURE_SEMANTICS:
        failures.append(
            f"o2_closure_semantics={prov.get('o2_closure_semantics')!r} does not match the amended terminal closure contract"
        )
    for key in (
        "max_terminal_o2_negative_cells",
        "max_delivery_infeasible_steps",
        "strict_zero_reaction_clip_violations",
    ):
        if prov.get(key) != 0:
            failures.append(f"{key}={prov.get(key)!r} != 0")
    calibration_h = prov.get("calibration_horizon_h")
    evaluation_h = prov.get("evaluation_horizon_h")
    window_start_h = prov.get("terminal_window_start_h")
    if (
        not _is_finite_number(calibration_h)
        or not _is_finite_number(evaluation_h)
        or not (0.0 < float(evaluation_h) < float(calibration_h))
    ):
        failures.append(
            f"evaluation_horizon_h={evaluation_h!r} must be positive and below calibration_horizon_h={calibration_h!r}"
        )
    if (
        not _is_finite_number(window_start_h)
        or not _is_finite_number(evaluation_h)
        or not (0.0 <= float(window_start_h) < float(evaluation_h))
    ):
        failures.append(
            f"terminal_window_start_h={window_start_h!r} must be nonnegative and below evaluation_horizon_h={evaluation_h!r}"
        )
    c_site = prov.get("mucosal_adhesion_site_density_per_m3")
    if not _is_finite_number(c_site) or float(c_site) <= 0.0:
        failures.append(f"mucosal_adhesion_site_density_per_m3 must be positive, got {c_site!r}")
    theta = prov.get("space_limited_growth_arrest_areal_fraction")
    if not _is_finite_number(theta) or not (0.0 <= float(theta) <= 1.0):
        failures.append(f"space_limited_growth_arrest_areal_fraction must be in [0, 1], got {theta!r}")
    swim_speed = prov.get("motility_swim_speed_m_per_s")
    if (
        not _is_finite_number(swim_speed)
        or not math.isclose(float(swim_speed), 0.776e-6, rel_tol=1.0e-12, abs_tol=0.0)
    ):
        failures.append(
            f"motility_swim_speed_m_per_s must equal 0.776e-6 for SPD010_SURF0, got {swim_speed!r}"
        )
    if prov.get("motility_surface_sensing_enabled") is not False:
        failures.append(
            f"motility_surface_sensing_enabled must be false for SPD010_SURF0, got {prov.get('motility_surface_sensing_enabled')!r}"
        )
    clip_ratio = prov.get("max_all_species_clip_to_flux_ratio")
    if not _is_finite_number(clip_ratio) or float(clip_ratio) < 0.0 or float(clip_ratio) > MAX_CLIP_TO_FLUX_RATIO:
        failures.append(
            f"max_all_species_clip_to_flux_ratio={clip_ratio!r} exceeds {MAX_CLIP_TO_FLUX_RATIO:.1e}"
        )
    if prov.get("wave_f0_signed_pass") is not True:
        failures.append(f"wave_f0_signed_pass must be true, got {prov.get('wave_f0_signed_pass')!r}")

    tag_err = _check_ecr_archival_tag(prov.get("ecr_archival_tag"))
    if tag_err:
        failures.append(tag_err)

    bio_dt = prov.get("bio_dt_s")
    if not _is_finite_number(bio_dt) or float(bio_dt) <= 0.0 or float(bio_dt) > 60.0:
        failures.append(f"bio_dt_s must be in (0, 60.0], got {bio_dt!r}")

    seeds_pt = prov.get("seeds_per_point")
    if isinstance(seeds_pt, bool) or not isinstance(seeds_pt, int) or seeds_pt < MIN_SEEDS_PER_KNOT:
        failures.append(f"seeds_per_point must be integer >= {MIN_SEEDS_PER_KNOT}, got {seeds_pt!r}")

    col = table.get("colicin_and_prophage_binding")
    if not isinstance(col, dict):
        failures.append("missing colicin_and_prophage_binding object")
    else:
        t_val = col.get("t_unit_patch_mol_m3")
        if not _is_finite_number(t_val) or float(t_val) <= 0.0:
            failures.append(f"invalid colicin_and_prophage_binding.t_unit_patch_mol_m3={t_val!r}")
        t_status = col.get("t_unit_recalibration_status")
        if require_calibrated_t_unit and t_status != SCHEMA_V2_CALIBRATED_STATUS:
            failures.append(
                f"locked Wave F2 PatchTableV2 requires t_unit_recalibration_status="
                f"{SCHEMA_V2_CALIBRATED_STATUS!r}, got {t_status!r}"
            )
    return prov, failures


def validate_patch_table_v2_locked(
    table: dict[str, Any],
    *,
    schema_path: str | Path = LIVE_SCHEMA_V2_PATH,
    coupled_takeover_check: Sequence[dict[str, Any]] | Mapping[str, Any] | None = None,
    expected_patch_table_sha256: str | None = None,
    coupled_takeover_table_sha256: str | None = None,
    require_coupled_takeover_check: bool = False,
    require_coupled_takeover_table_match: bool = False,
    require_calibrated_t_unit: bool = True,
    max_ci95_half_width_pct: float = MAX_KNOT_CI95_REL_HALF_WIDTH_PCT,
    max_midpoint_rel_err_pct: float = MAX_MIDPOINT_INTERP_REL_ERR_PCT,
    raise_on_failure: bool = True,
) -> dict[str, Any]:
    """Run fail-closed Schema v2 + Wave F2 quantitative acceptance checks.

    Returns a structured gate report including any knots that require adaptive
    seed escalation (``CV > 0.21`` or ``ci95_rel_half_width_pct > 15%``).
    When ``raise_on_failure=True`` (default), raises ``ValueError`` if any gate
    fails.
    """
    mod = load_ptv2_campaign_module()
    trusted_schema = validate_input_path(schema_path)
    schema = json.loads(trusted_schema.read_text(encoding="utf-8"))

    failures: list[str] = []
    serialized = dumps_strict_json(table)
    try:
        assert_no_quarantined_constants(serialized, context="patch_table_v2_locked")
    except ValueError as exc:
        failures.append(str(exc))

    # 1. Draft202012Validator + upstream builtin structural validator
    validator_used = "builtin_structural"
    schema_exc_types: tuple[type[BaseException], ...] = (ValueError, TypeError, KeyError)
    try:
        import jsonschema  # type: ignore

        schema_exc_types = (
            jsonschema.ValidationError,
            jsonschema.SchemaError,
            ValueError,
            TypeError,
            KeyError,
        )
        validator_used = "jsonschema.Draft202012Validator"
        jsonschema.Draft202012Validator(schema).validate(table)
    except ImportError:
        pass
    except schema_exc_types as exc:
        failures.append(f"jsonschema validation failed: {exc}")

    try:
        upstream_report = mod.validate_against_schema(table, schema_path=trusted_schema)
    except schema_exc_types as exc:
        upstream_report = None
        failures.append(f"upstream Schema v2 check failed: {exc}")

    # 2. Provenance & quarantined T_unit_patch calibration checks
    prov, prov_failures = _validate_provenance_block(
        table, require_calibrated_t_unit=require_calibrated_t_unit
    )
    failures.extend(prov_failures)

    # 3. Per-knot n >= 10, CI95 <= 15%, CV > 0.21 adaptive escalation audit
    strata = table.get("strata") or []
    strata_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    escalation_cv_map: dict[tuple[str, str, float], float] = {}
    escalation_n_map: dict[tuple[str, str, float], int] = {}
    ci95_violations: list[dict[str, Any]] = []
    max_observed_ci95_pct = 0.0
    total_knots = 0

    for block in strata:
        stratum_name = str(block.get("stratum", ""))
        o2_name = str(block.get("oxygen_regime", ""))
        knots = block.get("knots") or []
        strata_by_key[(stratum_name, o2_name)] = knots
        for knot in knots:
            total_knots += 1
            sm = float(knot.get("supply_mult", math.nan))
            n_seeds = knot.get("n_seeds", 0)
            if isinstance(n_seeds, bool) or not isinstance(n_seeds, int) or n_seeds < MIN_SEEDS_PER_KNOT:
                failures.append(
                    f"knot ({stratum_name}, {o2_name}, s={sm}) has n_seeds={n_seeds!r} < {MIN_SEEDS_PER_KNOT}"
                )
            knot_negative = knot.get("negative_o2_excursions", 0)
            if isinstance(knot_negative, bool) or not isinstance(knot_negative, int) or knot_negative < 0:
                failures.append(
                    f"knot ({stratum_name}, {o2_name}, s={sm}) has invalid negative_o2_excursions="
                    f"{knot_negative!r}"
                )
            k_clip = knot.get("max_reaction_clip_ratio", 0.0)
            if not _is_finite_number(k_clip) or float(k_clip) > MAX_CLIP_TO_FLUX_RATIO:
                failures.append(
                    f"knot ({stratum_name}, {o2_name}, s={sm}) clip ratio {k_clip!r} > 1e-4"
                )

            knot_max_cv = 0.0
            for stat_key in REQUIRED_KNOT_STAT_KEYS:
                stat = knot.get(stat_key)
                if not isinstance(stat, dict):
                    failures.append(f"knot ({stratum_name}, {o2_name}, s={sm}) missing {stat_key}")
                    continue
                stat_n = stat.get("n", 0)
                if isinstance(stat_n, bool) or not isinstance(stat_n, int) or stat_n < MIN_SEEDS_PER_KNOT:
                    failures.append(
                        f"knot ({stratum_name}, {o2_name}, s={sm}).{stat_key}.n={stat_n!r} < {MIN_SEEDS_PER_KNOT}"
                    )
                    continue
                mean_v = float(stat.get("mean", math.nan))
                sd_v = float(stat.get("sd", math.nan))
                if not (math.isfinite(mean_v) and mean_v >= 0.0 and math.isfinite(sd_v) and sd_v >= 0.0):
                    failures.append(
                        f"knot ({stratum_name}, {o2_name}, s={sm}).{stat_key} has invalid mean/sd"
                    )
                    continue
                recomp_ci = _recompute_ci95_half_width_pct(mean_v, sd_v, stat_n, mod)
                reported_ci = (
                    float(stat["ci95_rel_half_width_pct"])
                    if _is_finite_number(stat.get("ci95_rel_half_width_pct"))
                    else recomp_ci
                )
                eff_ci = max(recomp_ci, reported_ci)
                recomp_cv = (sd_v / mean_v) if mean_v > 0.0 else 0.0
                reported_cv = float(stat["cv"]) if _is_finite_number(stat.get("cv")) else recomp_cv
                eff_cv = max(recomp_cv, reported_cv)

                if stat_key in PRIMARY_CI_GATED_STAT_KEYS:
                    knot_max_cv = max(knot_max_cv, eff_cv)
                    max_observed_ci95_pct = max(max_observed_ci95_pct, eff_ci)
                    if eff_ci > max_ci95_half_width_pct:
                        ci95_violations.append(
                            {
                                "stratum": stratum_name,
                                "oxygen_regime": o2_name,
                                "supply_mult": sm,
                                "stat_key": stat_key,
                                "n": stat_n,
                                "cv": round(eff_cv, 6),
                                "ci95_rel_half_width_pct": round(eff_ci, 4),
                            }
                        )
                        failures.append(
                            f"knot ({stratum_name}, {o2_name}, s={sm}).{stat_key} "
                            f"ci95_rel_half_width_pct={eff_ci:.2f}% > {max_ci95_half_width_pct:.1f}%"
                        )

            if knot_max_cv > CV_ADAPTIVE_ESCALATION_THRESHOLD:
                escalation_cv_map[(stratum_name, o2_name, sm)] = knot_max_cv
                escalation_n_map[(stratum_name, o2_name, sm)] = (
                    int(n_seeds) if isinstance(n_seeds, int) else MIN_SEEDS_PER_KNOT
                )

    escalation_jobs = (
        mod.build_adaptive_escalation_jobs(
            escalation_cv_map,
            existing_n_by_knot=escalation_n_map,
        )
        if escalation_cv_map
        else []
    )
    if escalation_jobs:
        failures.append(
            f"adaptive escalation required for {len(escalation_cv_map)} knot(s) with "
            f"CV > {CV_ADAPTIVE_ESCALATION_THRESHOLD} ({len(escalation_jobs)} extra seed jobs)"
        )

    # 4. Recompute INV-A2 ordering directly from knot means
    inv_a2_violations: list[dict[str, Any]] = []
    for o2_name in mod.OXYGEN_REGIMES:
        crypt_knots = strata_by_key.get((mod.STRATUM_CRYPT, o2_name))
        if not crypt_knots:
            continue
        crypt_by_sm = {
            round(float(k["supply_mult"]), 6): float(k["k_micro_per_mm2"]["mean"])
            for k in crypt_knots
            if isinstance(k.get("k_micro_per_mm2"), dict)
        }
        for exposed in (mod.STRATUM_EXPOSED_PROXIMAL, mod.STRATUM_EXPOSED_DISTAL):
            for k in strata_by_key.get((exposed, o2_name), []):
                sm_key = round(float(k["supply_mult"]), 6)
                if sm_key not in crypt_by_sm or not isinstance(k.get("k_micro_per_mm2"), dict):
                    continue
                exp_mean = float(k["k_micro_per_mm2"]["mean"])
                cry_mean = crypt_by_sm[sm_key]
                if exp_mean < cry_mean:
                    inv_a2_violations.append(
                        {
                            "oxygen_regime": o2_name,
                            "exposed_stratum": exposed,
                            "supply_mult": sm_key,
                            "exposed_k_micro": exp_mean,
                            "crypt_k_micro": cry_mean,
                        }
                    )
                    failures.append(
                        f"INV-A2 violation ({o2_name}, s={sm_key}): "
                        f"{exposed} K_micro={exp_mean:.2f} < Crypt K_micro={cry_mean:.2f}"
                    )
    inv_a2_pass = len(inv_a2_violations) == 0

    # 5. Recompute 4 held-out midpoint log-linear interpolation errors
    val_knots = table.get("validation_knots") or []
    seen_midpoints: set[float] = set()
    max_k_interp_err = 0.0
    max_mu_interp_err = 0.0
    for vk in val_knots:
        sm = float(vk.get("supply_mult", math.nan))
        seen_midpoints.add(round(sm, 6))
        s_name = str(vk.get("stratum", ""))
        o2_name = str(vk.get("oxygen_regime", ""))
        vk_n = vk.get("n_seeds", 0)
        if isinstance(vk_n, bool) or not isinstance(vk_n, int) or vk_n < MIN_SEEDS_PER_KNOT:
            failures.append(f"validation knot ({s_name}, {o2_name}, s={sm}) n_seeds={vk_n!r} < 10")
        ref_knots = strata_by_key.get((s_name, o2_name))
        if not ref_knots:
            failures.append(f"validation knot ({s_name}, {o2_name}, s={sm}) has no reference stratum")
            continue
        obs_k = float(vk["observed_k_micro_per_mm2"]["mean"])
        obs_mu = float(vk["observed_mu_gross_per_s"]["mean"])
        recomp_k = mod._log_linear_interp(sm, ref_knots, "k_micro_per_mm2")
        recomp_mu = mod._log_linear_interp(sm, ref_knots, "mu_gross_per_s")
        k_err = max(
            mod._heldout_rel_err_pct(obs_k, recomp_k),
            float(vk.get("k_rel_err_pct", 0.0)),
        )
        mu_err = max(
            mod._heldout_rel_err_pct(obs_mu, recomp_mu),
            float(vk.get("mu_rel_err_pct", 0.0)),
        )
        max_k_interp_err = max(max_k_interp_err, k_err)
        max_mu_interp_err = max(max_mu_interp_err, mu_err)
        if k_err > max_midpoint_rel_err_pct or mu_err > max_midpoint_rel_err_pct:
            failures.append(
                f"held-out midpoint ({s_name}, {o2_name}, s={sm}) exceeded "
                f"{max_midpoint_rel_err_pct:.1f}% error ceiling: "
                f"k_err={k_err:.2f}%, mu_err={mu_err:.2f}%"
            )

    expected_midpoints = {round(float(x), 6) for x in mod.VALIDATION_SUPPLY_MULTS}
    if not expected_midpoints.issubset(seen_midpoints):
        failures.append(
            f"missing required held-out midpoint knots: expected {sorted(expected_midpoints)}, "
            f"got {sorted(seen_midpoints)}"
        )

    # 6. 10-seed coupled Layer-2 -> Layer-3 supercritical takeover + mucosal floor check
    resolved_expected_sha = (
        expected_patch_table_sha256
        if expected_patch_table_sha256 is not None
        else hashlib.sha256(serialized.encode("utf-8")).hexdigest()
    )
    takeover_report, takeover_failures = _evaluate_coupled_takeover_check(
        coupled_takeover_check,
        require_coupled_check=require_coupled_takeover_check,
        expected_patch_table_sha256=resolved_expected_sha,
        coupled_takeover_table_sha256=coupled_takeover_table_sha256,
        require_table_digest_match=require_coupled_takeover_table_match,
    )
    failures.extend(takeover_failures)

    passed = len(failures) == 0
    report: dict[str, Any] = {
        "passed": passed,
        "validator": validator_used,
        "upstream_schema_status": None if upstream_report is None else upstream_report["status"],
        "patch_table_sha256": _normalize_sha256(resolved_expected_sha),
        "oxygen_preset_hash": prov.get("oxygen_preset_hash"),
        "ecr_archival_tag": prov.get("ecr_archival_tag"),
        "wave_f0_signed_pass": prov.get("wave_f0_signed_pass"),
        "max_negative_o2_excursions": prov.get("max_negative_o2_excursions"),
        "o2_closure_semantics": prov.get("o2_closure_semantics"),
        "max_terminal_o2_negative_cells": prov.get("max_terminal_o2_negative_cells"),
        "max_delivery_infeasible_steps": prov.get("max_delivery_infeasible_steps"),
        "strict_zero_reaction_clip_violations": prov.get("strict_zero_reaction_clip_violations"),
        "max_all_species_clip_to_flux_ratio": prov.get("max_all_species_clip_to_flux_ratio"),
        "n_calibration_knots": total_knots,
        "n_validation_knots": len(val_knots),
        "max_knot_ci95_rel_half_width_pct": round(max_observed_ci95_pct, 4),
        "max_midpoint_k_rel_err_pct": round(max_k_interp_err, 4),
        "max_midpoint_mu_rel_err_pct": round(max_mu_interp_err, 4),
        "inv_a2_outer_ge_inner_pass": inv_a2_pass,
        "inv_a2_violations": inv_a2_violations,
        "ci95_violations": ci95_violations,
        "adaptive_escalation_needed": bool(escalation_jobs),
        "adaptive_escalation_n_jobs": len(escalation_jobs),
        "adaptive_escalation_knots": [
            {"stratum": k[0], "oxygen_regime": k[1], "supply_mult": k[2], "cv": round(v, 6)}
            for k, v in sorted(escalation_cv_map.items())
        ],
        "coupled_takeover_gate": takeover_report,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "failures": failures,
    }
    if raise_on_failure and not passed:
        raise ValueError("PatchTableV2 Wave F2 acceptance gate failed: " + "; ".join(failures))
    return report


def _resolve_uniform_calibration_bio_dt_s(
    results_dir: Path,
    *,
    wave_f0_signoff_path: Path,
) -> float | None:
    """Verify uniform ``bio_dt_s`` across calibration seed files and Wave F0 signoff."""
    observed_dts: set[float] = set()
    for path in sorted(results_dir.glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        rows = payload if isinstance(payload, list) else [payload]
        for row in rows:
            if not isinstance(row, dict):
                continue
            raw_dt = row.get("bio_dt_s", row.get("bio_dt"))
            if raw_dt is None:
                continue
            if not _is_finite_number(raw_dt):
                raise ValueError(f"{path.name}: non-finite bio_dt_s={raw_dt!r}")
            dt_val = float(raw_dt)
            if dt_val not in ALLOWED_BIO_DT_S:
                raise ValueError(
                    f"{path.name}: bio_dt_s={dt_val!r} not in allowed {ALLOWED_BIO_DT_S}"
                )
            observed_dts.add(dt_val)

    if len(observed_dts) > 1:
        raise ValueError(
            f"Mixed bio_dt_s values across calibration seed results: {sorted(observed_dts)}"
        )

    signoff_dt: float | None = None
    signoff_payload = json.loads(validate_input_path(wave_f0_signoff_path).read_text(encoding="utf-8"))
    if isinstance(signoff_payload, dict) and signoff_payload.get("bio_dt_s") is not None:
        raw_sdt = signoff_payload["bio_dt_s"]
        if not _is_finite_number(raw_sdt) or float(raw_sdt) not in ALLOWED_BIO_DT_S:
            raise ValueError(
                f"wave_f0_signoff bio_dt_s={raw_sdt!r} not in allowed {ALLOWED_BIO_DT_S}"
            )
        signoff_dt = float(raw_sdt)

    seed_dt = next(iter(observed_dts)) if observed_dts else None
    if seed_dt is not None and signoff_dt is not None and not math.isclose(seed_dt, signoff_dt):
        raise ValueError(
            f"Calibration seed bio_dt_s={seed_dt} disagrees with wave_f0_signoff "
            f"bio_dt_s={signoff_dt}"
        )
    return seed_dt if seed_dt is not None else signoff_dt


def assemble_and_validate_patch_table_v2(
    results_dir: str | Path,
    *,
    t_unit_patch_json: str | Path,
    wave_f0_signoff: str | Path,
    git_sha: str,
    ecr_archival_tag: str,
    coupled_takeover_check: Sequence[dict[str, Any]] | Mapping[str, Any] | None = None,
    coupled_takeover_table_sha256: str | None = None,
    require_coupled_takeover_check: bool = True,
    require_coupled_takeover_table_match: bool = False,
    schema_path: str | Path = LIVE_SCHEMA_V2_PATH,
    output_path: str | Path | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Assemble ``PatchTableV2`` from per-seed results + post-Wave-F1 ``t_unit_patch``.

    Enforces ``CALIBRATED_POST_WAVE_F1`` injection, verifies uniform ``bio_dt_s``
    across all seed outputs and Wave F0 signoff, delegates core reduction to
    ``scripts/generate_patch_table_v2_campaign.reduce_calibration_results``,
    propagates the verified ``bio_dt_s`` into ``provenance.bio_dt_s``, validates
    through ``validate_patch_table_v2_locked``, and optionally writes the locked
    JSON file.
    """
    tag_err = _check_ecr_archival_tag(ecr_archival_tag)
    if tag_err:
        raise ValueError(tag_err)
    if not re.fullmatch(r"[0-9a-f]{7,40}", git_sha):
        raise ValueError(f"git_sha must be 7-40 lowercase hex chars, got {git_sha!r}")

    results_path = Path(results_dir)
    signoff_path = Path(wave_f0_signoff)
    resolved_bio_dt = _resolve_uniform_calibration_bio_dt_s(
        results_path,
        wave_f0_signoff_path=signoff_path,
    )

    injection = load_post_wave_f1_t_unit_patch(t_unit_patch_json)
    mod = load_ptv2_campaign_module()

    with tempfile.TemporaryDirectory(prefix="wave_f2_t_unit_") as tmpdir:
        bridge_path = Path(tmpdir) / "t_unit_schema_v2_bridge.json"
        bridge_payload = {
            "t_unit_patch_mol_m3": injection.value_mol_m3,
            "t_unit_recalibration_status": injection.schema_v2_status,
        }
        bridge_path.write_text(dumps_strict_json(bridge_payload), encoding="utf-8")
        table = mod.reduce_calibration_results(
            results_path,
            git_sha=git_sha,
            t_unit_patch_json=bridge_path,
            wave_f0_signoff=signoff_path,
            ecr_archival_tag=ecr_archival_tag,
            schema_path=Path(schema_path),
        )

    if resolved_bio_dt is not None:
        table["provenance"]["bio_dt_s"] = resolved_bio_dt

    serialized_table = dumps_strict_json(table)
    table_sha256 = hashlib.sha256(serialized_table.encode("utf-8")).hexdigest()
    gate_report = validate_patch_table_v2_locked(
        table,
        schema_path=schema_path,
        coupled_takeover_check=coupled_takeover_check,
        expected_patch_table_sha256=table_sha256,
        coupled_takeover_table_sha256=coupled_takeover_table_sha256,
        require_coupled_takeover_check=require_coupled_takeover_check,
        require_coupled_takeover_table_match=require_coupled_takeover_table_match,
        require_calibrated_t_unit=True,
        raise_on_failure=True,
    )
    gate_report["bio_dt_s"] = float(table["provenance"]["bio_dt_s"])
    gate_report["t_unit_wave_f1_provenance"] = {
        "value_mol_m3": injection.value_mol_m3,
        "source_status": injection.source_status,
        "schema_v2_status": injection.schema_v2_status,
        "source_sha256": injection.source_sha256,
    }

    if output_path is not None:
        write_text_file(output_path, serialized_table, allow_external=True)

    return table, gate_report
