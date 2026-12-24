#!/usr/bin/env python3
"""Offline re-evaluation of the signed 27/27 Wave F0 readout from PR #613.

The helper consumes only committed JSON artifacts.  F0-3 and F0-6 are
recomputed with the current gate logic; F0-1, F0-4, and F0-5 pass status is
read from the signed return bundle because their large execution artifacts are
not committed to the repository.  F0-2 is outside this non-F0-2 summary.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path
from wave_f1.manifests import dumps_strict_json

from wave_f0.evaluators import (
    evaluate_f0_3_signed_diagnostics,
    evaluate_f0_6_signed_diagnostics,
)

DEFAULT_DIAGNOSTICS = REPO_ROOT / "experiments" / "wave_f0" / "wave_f0_failure_diagnostics.json"
DEFAULT_RETURN_BUNDLE = REPO_ROOT / "experiments" / "wave_f0" / "wave_f0_return_bundle.json"


def _read_json(path: str | Path) -> dict[str, Any]:
    return json.loads(validate_input_path(path).read_text(encoding="utf-8"))


def reevaluate_signed_wave_f0_readout(
    *,
    diagnostics_path: str | Path = DEFAULT_DIAGNOSTICS,
    return_bundle_path: str | Path = DEFAULT_RETURN_BUNDLE,
) -> dict[str, Any]:
    """Re-evaluate the five non-F0-2 Wave F0 gates offline."""
    diagnostics = _read_json(diagnostics_path)
    bundle = _read_json(return_bundle_path)
    signed_gates = bundle["gate_results"]

    f0_3 = evaluate_f0_3_signed_diagnostics(diagnostics)
    f0_6 = evaluate_f0_6_signed_diagnostics(diagnostics)
    gates: dict[str, dict[str, Any]] = {
        "F0-1": {
            "passed": bool(signed_gates["F0-1"]["passed"]),
            "source": "signed_wave_f0_return_bundle",
        },
        "F0-3": {
            "passed": bool(f0_3["passed"]),
            "source": "recomputed_from_committed_diagnostics",
            "locked_bio_dt_s": f0_3["locked_bio_dt_s"],
            "max_carbon_delivered_abs_drift": f0_3["max_carbon_delivered_abs_drift"],
            "noncarbon_min_funding_scale": f0_3["noncarbon_min_funding_scale"],
            "high_d_paired_15s": f0_3["bio_dt_lock"]["regime_stratified"]["high_D"][
                "paired_kill_convergence"
            ]["15"],
            "high_d_paired_60s": f0_3["bio_dt_lock"]["regime_stratified"]["high_D"][
                "paired_kill_convergence"
            ]["60"],
        },
        "F0-4": {
            "passed": bool(signed_gates["F0-4"]["passed"]),
            "source": "signed_wave_f0_return_bundle",
        },
        "F0-5": {
            "passed": bool(signed_gates["F0-5"]["passed"]),
            "source": "signed_wave_f0_return_bundle",
        },
        "F0-6": {
            "passed": bool(f0_6["passed"]),
            "source": "recomputed_from_committed_diagnostics",
            "pooled_attenuation": f0_6["pooled_attenuation"],
            "pooled_poisson_p_values": {
                f"{row['dose']}:{row['condition']}": row["p_value"]
                for row in f0_6["poisson_tests"]["pooled"]
            },
        },
    }
    passed_count = sum(1 for row in gates.values() if row["passed"])
    return {
        "schema": "wave_f0_signed_readout_reevaluation/v1",
        "source_pr": 613,
        "diagnostics_path": str(validate_input_path(diagnostics_path)),
        "return_bundle_path": str(validate_input_path(return_bundle_path)),
        "non_f0_2_pass_count": passed_count,
        "non_f0_2_expected_count": 5,
        "passed": passed_count == 5,
        "gates": gates,
        "f0_3_failures": f0_3["failures"],
        "f0_6_failures": f0_6["failures"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Offline re-evaluation of signed PR #613 Wave F0 readout")
    parser.add_argument("--diagnostics", default=str(DEFAULT_DIAGNOSTICS))
    parser.add_argument("--return-bundle", default=str(DEFAULT_RETURN_BUNDLE))
    args = parser.parse_args(argv)
    report = reevaluate_signed_wave_f0_readout(
        diagnostics_path=args.diagnostics,
        return_bundle_path=args.return_bundle,
    )
    print(dumps_strict_json(report), end="")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
