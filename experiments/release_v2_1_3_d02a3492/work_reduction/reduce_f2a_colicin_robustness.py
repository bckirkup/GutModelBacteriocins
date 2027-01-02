"""Reduce the 90 verified v2.1.3 F2a colicin-robustness seed records.

This is a descriptive robustness reduction, not a hidden gate amendment: it preserves
per-knot measured ``implied_t_unit``/``kills_per_sos`` statistics and discloses the
systematic supply/regime dependence relative to the injected post-Wave-F1 scalar.
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    validate_input_directory,
    validate_input_path,
    write_text_file,
)

INJECTED_T_UNIT_REF_MOL_M3 = 1.4370106621732902e-08
MIN_SEEDS_PER_KNOT = 10


def round_sig(value: float, digits: int = 10) -> float:
    if not math.isfinite(value) or abs(value) < 1e-300:
        return value
    return round(value, digits - 1 - math.floor(math.log10(abs(value))))


def knot_stat(values: list[float]) -> dict[str, Any]:
    if len(values) < MIN_SEEDS_PER_KNOT:
        raise ValueError(f"need >= {MIN_SEEDS_PER_KNOT} finite seeds, got {len(values)}")
    mean = statistics.mean(values)
    sd = statistics.stdev(values)
    cv = sd / mean if mean > 0.0 else math.nan
    return {
        "mean": round_sig(mean),
        "sd": round_sig(sd),
        "n": len(values),
        "cv": round(cv, 6),
        "min": round_sig(min(values)),
        "max": round_sig(max(values)),
    }


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records-dir", required=True)
    parser.add_argument("--extraction-ledger", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    records = []
    records_dir = validate_input_directory(args.records_dir)
    for path in sorted(records_dir.glob("*.json")):
        records.append(json.loads(validate_input_path(path).read_text(encoding="utf-8")))
    if len(records) != 90:
        raise ValueError(f"expected 90 extraction records, got {len(records)}")
    ledger = json.loads(validate_input_path(args.extraction_ledger).read_text(encoding="utf-8"))

    groups: dict[tuple[str, str, float], list[dict[str, Any]]] = defaultdict(list)
    for rec in records:
        groups[(str(rec["stratum"]), str(rec["oxygen_regime"]), float(rec["supply_mult"]))].append(rec)
    if len(groups) != 9:
        raise ValueError(f"expected 9 robustness knots, got {len(groups)}")

    knots = []
    for (stratum, oxygen, supply), rows in sorted(groups.items()):
        tvals = [float(r["implied_t_unit_mol_m3"]) for r in rows]
        kps = [float(r["kills_per_sos"]) for r in rows]
        if any(not math.isfinite(v) or v <= 0.0 for v in tvals):
            raise ValueError(f"nonfinite/nonpositive implied t_unit in {(stratum, oxygen, supply)}")
        if any(not math.isfinite(v) or v < 0.0 for v in kps):
            raise ValueError(f"nonfinite/negative kills_per_sos in {(stratum, oxygen, supply)}")
        knots.append({
            "stratum": stratum,
            "oxygen_regime": oxygen,
            "supply_mult": supply,
            "n_seeds": len(rows),
            "implied_t_unit_mol_m3": knot_stat(tvals),
            "kills_per_sos": knot_stat(kps),
            "window_delta_colicin_kills_total": sum(float(r["window_delta_colicin_kills"]) for r in rows),
            "window_delta_sos_inductions_total": sum(float(r["window_delta_sos_inductions"]) for r in rows),
            "implied_t_unit_over_injected_reference": round_sig(
                statistics.mean(tvals) / INJECTED_T_UNIT_REF_MOL_M3
            ),
        })

    by_regime_supply: dict[tuple[str, float], list[float]] = defaultdict(list)
    for knot in knots:
        by_regime_supply[(knot["oxygen_regime"], knot["supply_mult"])].append(
            float(knot["implied_t_unit_mol_m3"]["mean"])
        )
    regime_supply_summary = [
        {
            "oxygen_regime": oxygen,
            "supply_mult": supply,
            "across_stratum_mean_implied_t_unit_mol_m3": round_sig(statistics.mean(vals)),
            "across_stratum_min_mol_m3": round_sig(min(vals)),
            "across_stratum_max_mol_m3": round_sig(max(vals)),
        }
        for (oxygen, supply), vals in sorted(by_regime_supply.items())
    ]
    healthy_low = [
        float(k["implied_t_unit_mol_m3"]["mean"])
        for k in knots
        if k["oxygen_regime"] == "tissue_robin_healthy_dtn" and math.isclose(float(k["supply_mult"]), 0.25, rel_tol=0.0, abs_tol=1e-12)
    ]
    healthy_high = [
        float(k["implied_t_unit_mol_m3"]["mean"])
        for k in knots
        if k["oxygen_regime"] == "tissue_robin_healthy_dtn" and math.isclose(float(k["supply_mult"]), 4.0, rel_tol=0.0, abs_tol=1e-12)
    ]
    ratio_high_over_low = statistics.mean(healthy_high) / statistics.mean(healthy_low)

    payload = {
        "schema": "release_v213_f2a_colicin_robustness_readout.v1",
        "records_extracted": len(records),
        "extraction_ledger": ledger,
        "kernel_measurement_window_h": [24.0, 92.0],
        "injected_reference_t_unit_mol_m3": INJECTED_T_UNIT_REF_MOL_M3,
        "knots": knots,
        "regime_supply_summary": regime_supply_summary,
        "systematic_supply_dependence": {
            "healthy_high_over_low_supply_mean_ratio": round_sig(ratio_high_over_low),
            "interpretation": (
                "implied t_unit is materially larger at healthy supply_mult=4.0 than at "
                "supply_mult=0.25; low cross-seed CVs make this a systematic regime dependence "
                "rather than replicate noise. This constrains use of one supply-invariant "
                "post-Wave-F1 scalar across the robustness envelope."
            ),
        },
    }
    out = Path(args.output)
    write_text_file(out, strict_json(payload))
    print(json.dumps({"written": str(out), "knots": len(knots), "ratio_high_over_low": ratio_high_over_low}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
