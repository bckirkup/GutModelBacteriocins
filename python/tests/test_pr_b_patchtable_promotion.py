"""PR-B contract tests: PatchTableV2 promotion, monotone clamping, Schema v2 & prose audit.

Closes ADV-051, ADV-033, and ADV-039 by verifying:
1. Promoted data/patch_table_v2_locked.json and synchronized
   experiments/wave_f2/production_20261231/patch_table_v2_colicin_measured.json
   pass Draft 2020-12 Schema v2 validation and validate_patch_table_v2_locked().
2. Zero stale PENDING_POST_FIXPROPHAGE_RECALIBRATION remains; status is
   CALIBRATED_POST_WAVE_F4 linked verbatim to F4B_PROPHAGE_HAZARD_HANDOFF.json.
3. Measured colicin_t_unit_mol_m3 knots in tissue_robin_healthy_dtn are strictly
   increasing across s in {0.5, 1.0, 2.0} in all three strata, and monotone
   nearest-measured-knot clamping produces zero inversions across s in [0.25, 4.0].
4. Explicit split v2.1.0 (demographic) / v2.1.1 (colicin) provenance, Group B
   FepA quarantine metadata (ADV-033), oxygen-regime scalar fallback disclosure,
   and serialized biosafety_scope_boundaries are present and internally consistent.
5. experiments/wave_f2/production_20261231/colicin_kernel_readout.json fixes the
   sign-inverted binding prose and records honest provenance for raw counts.
"""

from __future__ import annotations

import copy
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = REPO_ROOT / "data" / "patch_table_v2_schema_v2.json"
LOCKED_PATH = REPO_ROOT / "data" / "patch_table_v2_locked.json"
MEASURED_PATH = (
    REPO_ROOT
    / "experiments"
    / "wave_f2"
    / "production_20261231"
    / "patch_table_v2_colicin_measured.json"
)
READOUT_PATH = (
    REPO_ROOT
    / "experiments"
    / "wave_f2"
    / "production_20261231"
    / "colicin_kernel_readout.json"
)
HANDOFF_PATH = (
    REPO_ROOT
    / "experiments"
    / "cycle8_ops"
    / "f4b_production_launch_20261227T202256Z"
    / "F4B_PROPHAGE_HAZARD_HANDOFF.json"
)
TAKEOVER_LAUNCH_PATH = (
    REPO_ROOT
    / "experiments"
    / "wave_f2"
    / "production_20261231"
    / "takeover_launch_record.json"
)
SUPERSEDED_LOCKED_TABLE_SHA256 = (
    "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5"
)

if str(REPO_ROOT / "experiments" / "wave_f2") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "experiments" / "wave_f2"))

from patch_table_gate import validate_patch_table_v2_locked


def _load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _clamped_t_unit_curve(knots: list[dict], fallback_t_unit: float, query_s: list[float]) -> list[float]:
    """Mirror C++ PatchTableV2 nearest-measured-knot clamping + log-linear interpolation."""
    ordered = sorted(knots, key=lambda k: float(k["supply_mult"]))
    supply_axis = [float(k["supply_mult"]) for k in ordered]
    measured_idx = [
        i
        for i, k in enumerate(ordered)
        if "colicin_t_unit_mol_m3" in k and float(k["colicin_t_unit_mol_m3"]["mean"]) > 0.0
    ]
    t_vals: list[float] = []
    for i, k in enumerate(ordered):
        if not measured_idx:
            t_vals.append(fallback_t_unit)
        elif i in measured_idx:
            t_vals.append(float(k["colicin_t_unit_mol_m3"]["mean"]))
        elif i < measured_idx[0]:
            t_vals.append(float(ordered[measured_idx[0]]["colicin_t_unit_mol_m3"]["mean"]))
        elif i > measured_idx[-1]:
            t_vals.append(float(ordered[measured_idx[-1]]["colicin_t_unit_mol_m3"]["mean"]))
        else:
            lo = max(m for m in measured_idx if m < i)
            hi = min(m for m in measured_idx if m > i)
            w = (math.log(supply_axis[i]) - math.log(supply_axis[lo])) / (
                math.log(supply_axis[hi]) - math.log(supply_axis[lo])
            )
            t0 = float(ordered[lo]["colicin_t_unit_mol_m3"]["mean"])
            t1 = float(ordered[hi]["colicin_t_unit_mol_m3"]["mean"])
            t_vals.append((1.0 - w) * t0 + w * t1)

    out: list[float] = []
    for s in query_s:
        if s <= supply_axis[0]:
            out.append(t_vals[0])
        elif s >= supply_axis[-1]:
            out.append(t_vals[-1])
        else:
            hi = next(idx for idx, sv in enumerate(supply_axis) if sv >= s)
            lo = max(0, hi - 1)
            if lo == hi:
                out.append(t_vals[lo])
            else:
                w = (math.log(s) - math.log(supply_axis[lo])) / (
                    math.log(supply_axis[hi]) - math.log(supply_axis[lo])
                )
                out.append((1.0 - w) * t_vals[lo] + w * t_vals[hi])
    return out


def test_promoted_locked_and_measured_tables_synchronized_and_schema_valid() -> None:
    schema = _load_json(SCHEMA_PATH)
    locked = _load_json(LOCKED_PATH)
    measured = _load_json(MEASURED_PATH)

    assert locked == measured, (
        "data/patch_table_v2_locked.json and "
        "experiments/wave_f2/production_20261231/patch_table_v2_colicin_measured.json "
        "must remain byte/object synchronized"
    )
    report = validate_patch_table_v2_locked(locked, schema_path=SCHEMA_PATH)
    assert report["passed"] is True
    assert report["failures"] == []

    jsonschema = pytest.importorskip("jsonschema")
    jsonschema.Draft202012Validator(schema).validate(locked)


def test_zero_stale_prophage_status_and_f4b_handoff_linkage() -> None:
    locked_raw = LOCKED_PATH.read_text(encoding="utf-8")
    measured_raw = MEASURED_PATH.read_text(encoding="utf-8")
    assert "PENDING_POST_FIXPROPHAGE_RECALIBRATION" not in locked_raw
    assert "PENDING_POST_FIXPROPHAGE_RECALIBRATION" not in measured_raw

    locked = json.loads(locked_raw)
    handoff = _load_json(HANDOFF_PATH)
    col = locked["colicin_and_prophage_binding"]

    assert col["prophage_recalibration_status"] == "CALIBRATED_POST_WAVE_F4"
    hp = col["prophage_handoff_provenance"]
    assert hp["handoff_artifact"].endswith("F4B_PROPHAGE_HAZARD_HANDOFF.json")
    assert hp["status"] == handoff["status"] == "CALIBRATED_POST_WAVE_F4"
    assert hp["schema_version"] == handoff["schema_version"]
    assert hp["statistical_tier"] == handoff["statistical_tier"]
    assert hp["upstream_git_sha"] == handoff["upstream_git_sha"]
    assert hp["ecr_image"] == handoff["ecr_image"]

    haz = handoff["prophage_inducible_hazard_per_s"]
    for key in (
        "h_spont_per_s",
        "h_nuclease_1pM_per_s",
        "h_nuclease_1uM_per_s",
        "h_total_1pM_per_s",
        "h_total_1uM_per_s",
        "b12_shielding_attenuation",
        "n_1pM",
        "n_1uM",
    ):
        assert hp[key] == haz[key], f"Mismatch in prophage_handoff_provenance.{key}"


def test_monotone_measured_colicin_t_unit_and_zero_clamping_inversions() -> None:
    locked = _load_json(LOCKED_PATH)
    fallback_t = float(locked["colicin_and_prophage_binding"]["t_unit_patch_mol_m3"])
    query_grid = [0.25 * (16.0 ** (i / 100.0)) for i in range(101)]

    measured_blocks = 0
    fallback_blocks = 0
    for block in locked["strata"]:
        regime = block["oxygen_regime"]
        knots = sorted(block["knots"], key=lambda k: float(k["supply_mult"]))
        measured_knots = [k for k in knots if "colicin_t_unit_mol_m3" in k]

        if regime == "tissue_robin_healthy_dtn":
            measured_blocks += 1
            assert [float(k["supply_mult"]) for k in measured_knots] == [0.5, 1.0, 2.0]
            means = [float(k["colicin_t_unit_mol_m3"]["mean"]) for k in measured_knots]
            assert means[0] < means[1] < means[2], (
                f"Expected strictly increasing measured t_unit in {block['stratum']}: {means}"
            )
            curve = _clamped_t_unit_curve(knots, fallback_t, query_grid)
            inversions = sum(1 for a, b in itertools.pairwise(curve) if b + 1e-18 < a)
            assert inversions == 0
            assert math.isclose(curve[0], means[0], rel_tol=1e-12)
            assert math.isclose(curve[-1], means[-1], rel_tol=1e-12)
        else:
            fallback_blocks += 1
            assert measured_knots == []
            curve = _clamped_t_unit_curve(knots, fallback_t, query_grid)
            assert all(math.isclose(v, fallback_t, rel_tol=1e-12) for v in curve)

    assert measured_blocks == 3
    assert fallback_blocks == 9


def test_split_provenance_group_b_quarantine_fallback_policy_and_biosafety_boundaries() -> None:
    locked = _load_json(LOCKED_PATH)
    handoff = _load_json(HANDOFF_PATH)

    split = locked["provenance"]["split_campaign_provenance"]
    assert split["demographic_knots"]["release_version"] == "v2.1.0"
    assert split["demographic_knots"]["ecr_archival_tag"] == "release-v2.1.0-40da7e09"
    assert split["demographic_knots"]["gutibm_git_sha"] == "40da7e096649084341a703ed917a0b04020e4e3e"
    assert split["colicin_kernel_knots"]["release_version"] == "v2.1.1"
    assert split["colicin_kernel_knots"]["ecr_archival_tag"] == "release-v2.1.1-f648ea04"
    assert split["colicin_kernel_knots"]["gutibm_git_sha"] == "f648ea04f547204bc5cf92feb8d85fbc8e4a1018"
    assert split["minimum_compatible_release"] == "v2.1.3"
    assert split["superseded_locked_table_sha256"] == SUPERSEDED_LOCKED_TABLE_SHA256
    assert split["coupled_takeover_revalidation_status"] == "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE"

    takeover_launch = _load_json(TAKEOVER_LAUNCH_PATH)
    assert takeover_launch["patch_table_v2"]["sha256"] == SUPERSEDED_LOCKED_TABLE_SHA256
    promoted_sha256 = hashlib.sha256(LOCKED_PATH.read_bytes()).hexdigest()
    assert promoted_sha256 != SUPERSEDED_LOCKED_TABLE_SHA256

    split_note = split["note"]
    assert "v2.1.0/v2.1.1" in split_note
    assert "v2.1.3+" in split_note
    assert SUPERSEDED_LOCKED_TABLE_SHA256 in split_note
    assert "coupled takeover" in split_note.lower()
    assert "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE" in split_note

    col = locked["colicin_and_prophage_binding"]
    q = col["group_b_fepa_quarantine"]
    assert q["status"] == "QUARANTINED_GROUP_B"
    assert q["advisory_id"] == "ADV-033"
    assert q["benchmark_id"] == "WS2A-ColB-FepA"
    assert q["parameter"] == "fepa_kd_colb_mol_m3"
    assert q["locked_value_mol_m3"] == pytest.approx(2.0e-6)

    pol = col["colicin_t_unit_regime_policy"]
    assert pol["measured_regimes"] == ["tissue_robin_healthy_dtn"]
    assert pol["measured_supply_knots"] == [0.5, 1.0, 2.0]
    assert pol["boundary_clamping_policy"] == "monotone_nearest_measured_knot"
    assert set(pol["scalar_fallback_regimes"]) == {
        "anoxic",
        "tissue_robin_antibiotic_dtn",
        "tissue_robin_inflamed_dtn",
    }

    bounds = locked["biosafety_scope_boundaries"]
    assert bounds == handoff["biosafety_scope_boundaries"]
    assert bounds == {
        "conjugation_modeled": 0,
        "transduction_modeled": False,
        "orthogonal_kill_switch_required": True,
    }


def test_colicin_kernel_readout_prose_sign_fixed_and_counts_honest() -> None:
    readout = _load_json(READOUT_PATH)
    note = readout["comparison_note"]
    assert "faster effective binding" not in note.lower()
    assert "weaker effective colicin concentration" in note.lower()
    assert "[ColE2]_eff" in note
    assert readout["window_delta_counts_provenance"] == "unavailable_in_repo_requires_s3_extract"

    knots = readout["measured_knots"]
    assert len(knots) == 9
    for knot in knots:
        assert knot["window_delta_colicin_kills_total"] is None
        assert knot["window_delta_sos_inductions_total"] is None
        assert knot["window_delta_counts_status"] == "unavailable_in_repo_requires_s3_extract"


def test_schema_v2_accepts_wave_f4_and_rejects_invalid_status_or_biosafety() -> None:
    jsonschema = pytest.importorskip("jsonschema")
    schema = _load_json(SCHEMA_PATH)
    validator = jsonschema.Draft202012Validator(schema)
    base = _load_json(LOCKED_PATH)

    bad_status = copy.deepcopy(base)
    bad_status["colicin_and_prophage_binding"]["prophage_recalibration_status"] = "INVALID_STATUS"
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_status)

    bad_biosafety = copy.deepcopy(base)
    bad_biosafety["biosafety_scope_boundaries"]["orthogonal_kill_switch_required"] = False
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_biosafety)

    validated_takeover = copy.deepcopy(base)
    validated_takeover["provenance"]["split_campaign_provenance"][
        "coupled_takeover_revalidation_status"
    ] = "VALIDATED_FOR_PROMOTED_TABLE"
    validator.validate(validated_takeover)

    bad_release = copy.deepcopy(base)
    bad_release["provenance"]["split_campaign_provenance"]["minimum_compatible_release"] = "2.1.3"
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_release)

    bad_superseded = copy.deepcopy(base)
    bad_superseded["provenance"]["split_campaign_provenance"][
        "superseded_locked_table_sha256"
    ] = "cfa61502"
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_superseded)

    bad_reval = copy.deepcopy(base)
    bad_reval["provenance"]["split_campaign_provenance"][
        "coupled_takeover_revalidation_status"
    ] = "INHERITED_FROM_V2_1_0"
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_reval)

    for required_key in (
        "minimum_compatible_release",
        "superseded_locked_table_sha256",
        "coupled_takeover_revalidation_status",
    ):
        missing_key = copy.deepcopy(base)
        del missing_key["provenance"]["split_campaign_provenance"][required_key]
        with pytest.raises(jsonschema.ValidationError):
            validator.validate(missing_key)
