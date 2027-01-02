"""Render post-campaign adjudication snapshots for Stage-3 prospective templates.

The locked pre-campaign templates are evidence and are not overwritten. This
renderer writes separate post-campaign snapshots. Only predictions whose full
locked evidence chain was executed are adjudicated; partially measured or
unexecuted F4-dependent predictions remain explicitly pending rather than being
retroactively scored from surrogates.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

from gut_ibm_tools.path_utils import (
    prepare_output_directory,
    validate_input_directory,
    validate_input_path,
    write_text_file,
)


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def fmt(value: Any) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def adjudicate(template_path: Path, f3_eval: dict[str, Any], f3d_eval: dict[str, Any]) -> dict[str, Any]:
    payload = json.loads(template_path.read_text(encoding="utf-8"))
    out = dict(payload)
    out["schema_version"] = str(payload.get("schema_version", "prospective_prediction_v2")) + ".post_campaign_snapshot"
    out["execution_status"] = "post_campaign_partial_adjudication"
    out["post_campaign_basis"] = {
        "wave_f3_execution_git_sha": "fceb08b1b818569da6914d32d70d4367e1845837",
        "wave_f3_collection": "608/608 valid v2.2.0 Wave F3/F3d completion receipts (20 canary + 588 main)",
        "wave_f2_execution_git_sha": "d02a34923687a4f6242db8274d37f66fa8b740fa",
        "unexecuted_scope": "Wave F4a/F4b confirmatory arms were not part of this campaign and are not imputed.",
    }
    measured_components: dict[str, Any] = {}
    for pred in out.get("predictions", []):
        pred = dict(pred)
        if out.get("prediction_id") == "adv016" and pred.get("id") == "ADV016-P3":
            gate = f3_eval["exit_gate"]
            pred["post_cycle8_result"] = (
                f"scored_valid_count={gate['scored_valid_heldout_count']}/32 "
                f"(required >=16); demographic_null_wins={gate['heldout_null_wins_count']}/4 "
                f"(required >=4); LONG-07 dual reporting={gate['long07_dual_absolute_simplex_reported']}; "
                f"COL-07 transparent Day-84 reporting={gate['col07_transparent_day84_reported']}"
            )
            pred["post_cycle8_ci95"] = "not_applicable_deterministic_exit_gate_count"
            pred["post_cycle8_verdict"] = "FALSIFIED" if not gate["passed"] else "SUPPORTED"
            measured_components[pred["id"]] = {
                "scored_valid_heldout_count": gate["scored_valid_heldout_count"],
                "heldout_null_wins_count": gate["heldout_null_wins_count"],
                "heldout_null_win_ids": gate["heldout_null_win_ids"],
                "scored_valid_heldout_ids": gate["scored_valid_heldout_ids"],
            }
        elif out.get("prediction_id") == "adv016" and pred.get("id") == "ADV016-P2":
            human = f3d_eval["cell_summaries"]["D2_human_1pM_comparator"]["hazard_per_s"]
            murine = f3d_eval["cell_summaries"]["D2_f4a_murine_1pM_unshielded"]["hazard_per_s"]
            pred["post_cycle8_result"] = "PENDING_UNEXECUTED_WAVE_F4B_HUMAN_TOST"
            pred["post_cycle8_ci95"] = "PENDING_UNEXECUTED_WAVE_F4B_HUMAN_TOST"
            pred["post_cycle8_verdict"] = "PENDING_INCOMPLETE_LOCKED_EVIDENCE_CHAIN"
            measured_components[pred["id"]] = {
                "measured_f3d_human_hazard_per_s": human,
                "measured_f3d_human_hazard_per_day": human * 86400.0,
                "measured_f3d_murine_hazard_per_s": murine,
                "measured_f3d_murine_hazard_per_day": murine * 86400.0,
                "note": "Host-scale components measured; locked human F4b TOST contrast not executed.",
            }
        else:
            pred["post_cycle8_result"] = "PENDING_UNEXECUTED_LOCKED_WAVES"
            pred["post_cycle8_ci95"] = "PENDING_UNEXECUTED_LOCKED_WAVES"
            pred["post_cycle8_verdict"] = "PENDING_INCOMPLETE_LOCKED_EVIDENCE_CHAIN"
        for i, existing in enumerate(out["predictions"]):
            if existing.get("id") == pred.get("id"):
                out["predictions"][i] = pred
                break
    out["post_campaign_measured_components"] = measured_components
    return out


def render_markdown(payload: dict[str, Any]) -> str:
    lines = [
        f"# {payload.get('title', payload.get('prediction_id', 'post-campaign snapshot'))}",
        "",
        "Post-campaign adjudication snapshot. The locked pre-campaign template is unchanged; this file records only evidence chains executed in the v2.1.3/v2.2.0 campaign. Unexecuted Wave F4 evidence is not imputed.",
        "",
        "| Prediction | Result | CI95 | Verdict |",
        "|---|---|---|---|",
    ]
    for pred in payload.get("predictions", []):
        lines.append(
            "| {id} | {result} | {ci} | {verdict} |".format(
                id=pred.get("id", ""),
                result=fmt(pred.get("post_cycle8_result", "")),
                ci=fmt(pred.get("post_cycle8_ci95", "")),
                verdict=fmt(pred.get("post_cycle8_verdict", "")),
            )
        )
    lines.extend([
        "",
        "## Provenance",
        "",
        "```json",
        json.dumps(payload.get("post_campaign_basis", {}), indent=2, sort_keys=True),
        "```",
        "",
    ])
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template-dir", default="experiments/stage3_scorecard/templates")
    parser.add_argument("--wave-f3-evaluation", required=True)
    parser.add_argument("--wave-f3d-evaluation", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    template_dir = validate_input_directory(args.template_dir)
    output_dir = prepare_output_directory(args.output_dir)
    f3_eval = json.loads(validate_input_path(args.wave_f3_evaluation).read_text(encoding="utf-8"))
    f3d_eval = json.loads(validate_input_path(args.wave_f3d_evaluation).read_text(encoding="utf-8"))
    written = []
    for template in sorted(template_dir.glob("*_prospective_prediction_v2_template.json")):
        payload = adjudicate(template, f3_eval, f3d_eval)
        stem = template.name.removesuffix("_template.json")
        json_path = output_dir / f"{stem}_post_campaign_snapshot.json"
        md_path = output_dir / f"{stem}_post_campaign_snapshot.md"
        write_text_file(json_path, strict_json(payload))
        write_text_file(md_path, render_markdown(payload))
        written.extend([str(json_path), str(md_path)])
    print(json.dumps({"written": written}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
