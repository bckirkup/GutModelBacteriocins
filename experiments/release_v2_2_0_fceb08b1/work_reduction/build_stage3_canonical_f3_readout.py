"""Build an explicit canonical Stage-3 target readout from v2.2.0 Wave F3 outputs.

The native Wave F3 evaluator intentionally reports forward-operator observables and
exit-gate coverage, not locked scorecard verdicts. This builder makes the verdict
mapping explicit and conservative. LONG-01/02/08 remain operational reductions of
final strain/lineage provenance, as disclosed in the collation contract; they are
not claims of full biopsy-level literature replication.
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
for rel in ("experiments", "python", "experiments/release_v2_2_0_fceb08b1/work_reduction"):
    path = str(REPO_ROOT / rel)
    if path not in sys.path:
        sys.path.insert(0, path)

import collate_v220_wave_f3 as collate
from gut_ibm_tools.forward_ops.units import (
    AssayQuantity,
    AssayUnit,
    SampleMatrix,
    TargetScope,
    convert_depth_resolved_mucus_16s,
    convert_whole_microbiome_relative_abundance,
)
from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from scipy.stats import t as student_t

V220_SHA = "fceb08b1b818569da6914d32d70d4367e1845837"


def strict_json(payload: Any) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def mean_ci95(values: list[float]) -> tuple[float, float, float, int]:
    vals = [float(v) for v in values if math.isfinite(float(v))]
    if not vals:
        raise ValueError("cannot summarize empty values")
    mean = statistics.mean(vals)
    if len(vals) < 2:
        return mean, mean, mean, len(vals)
    se = statistics.stdev(vals) / math.sqrt(len(vals))
    half = float(student_t.ppf(0.975, len(vals) - 1)) * se
    return mean, mean - half, mean + half, len(vals)


def grouped(values: list[float], size: int) -> list[list[float]]:
    if len(values) % size != 0:
        raise ValueError(f"length {len(values)} is not divisible by group size {size}")
    return [values[i : i + size] for i in range(0, len(values), size)]


def target(verdict: str, observed: float | str, unit: str, n: int | str, lo: float | str = "", hi: float | str = "", **extra: Any) -> dict[str, Any]:
    return {
        "verdict": verdict,
        "observed_value": observed,
        "observed_unit": unit,
        "n_replicates": n,
        "ci95_low": lo,
        "ci95_high": hi,
        **extra,
    }


def longitudinal_metrics(canary_collection: Path) -> dict[str, Any]:
    arms = collate.load_records([canary_collection])
    rows = []
    for arm in collate.arms_matching(arms, r"human_longitudinal_mech_r\d\d"):
        registry = collate.registry_arrays(arm)
        final_rows = arm.final_strain_rows()
        totals: dict[int, float] = {}
        for row in final_rows:
            sid = int(row["strain_id"])
            totals[sid] = totals.get(sid, 0.0) + float(row["mucosa_inner_cells"]) + float(row["mucosa_outer_cells"]) + float(row["lumen_cells"])
        extant = {sid for sid, total in totals.items() if total > 0.0}
        origins = {int(s): int(o) for s, o in zip(registry["strain_id"], registry["origin"], strict=True)}
        newcomer_origins = [origins.get(sid, 0) for sid in extant if origins.get(sid, 0) != 0]
        immigrant_fraction = (
            sum(1 for origin in newcomer_origins if origin == 1) / len(newcomer_origins)
            if newcomer_origins
            else 0.0
        )
        rows.append({
            "arm_id": arm.arm_id,
            "extant_strain_richness": len(extant),
            "newcomer_count": len(newcomer_origins),
            "newcomer_immigrant_fraction": immigrant_fraction,
            "has_extant_mutant": any(origin == 2 for origin in newcomer_origins),
            "nonresident_abundance_fraction": collate.nonresident_abundance_fraction(arm),
            "regional_structure_maxdiff": collate.regional_structure_maxdiff(arm),
            "regionally_structured": len(extant) >= 2 and collate.regional_structure_maxdiff(arm) > 0.05,
        })
        arm.clear_table_caches()
    return {
        "rows": rows,
        "richness": mean_ci95([float(r["extant_strain_richness"]) for r in rows]),
        "structured_fraction": sum(1 for r in rows if r["regionally_structured"]) / len(rows),
        "newcomer_immigrant_fraction_all": mean_ci95([float(r["newcomer_immigrant_fraction"]) for r in rows]),
        "newcomer_immigrant_fraction_conditional": mean_ci95([
            float(r["newcomer_immigrant_fraction"]) for r in rows if int(r["newcomer_count"]) > 0
        ]),
        "arms_with_extant_mutant": sum(1 for r in rows if r["has_extant_mutant"]),
        "nonresident_abundance_fraction": mean_ci95([float(r["nonresident_abundance_fraction"]) for r in rows]),
    }


def build(args: argparse.Namespace) -> dict[str, Any]:
    suite_inputs = json.loads(validate_input_path(args.suite_inputs).read_text(encoding="utf-8"))
    f3_eval = json.loads(validate_input_path(args.wave_f3_evaluation).read_text(encoding="utf-8"))
    long = longitudinal_metrics(validate_input_path(args.canary_collection))

    p2in = suite_inputs["pillar2"]
    p3 = f3_eval["pillar3_hosts"]
    p4 = f3_eval["pillar4_longitudinal_and_kin"]

    rel_conv = convert_whole_microbiome_relative_abundance(
        AssayQuantity(
            p2in["MUC-16S-01"]["focal_cells_per_ml"],
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
            label="MUC-16S-01_focal",
        ),
        AssayQuantity(
            p2in["MUC-16S-01"]["background_cells_per_ml"],
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
            label="MUC-16S-01_bg",
        ),
        label="MUC-16S-01 canonical scorecard",
    )
    rel_by_arm = [statistics.mean(vals) for vals in grouped([float(x) for x in rel_conv.value], 3)]
    rel_mean, rel_lo, rel_hi, rel_n = mean_ci95(rel_by_arm)

    def qpcr_summary(target_id: str, expected_region: str) -> tuple[float, float, float, int]:
        rec = p2in[target_id]
        if rec.get("region") != expected_region:
            raise ValueError(f"{target_id}: expected region {expected_region!r}, got {rec.get('region')!r}")
        # Provenance macro CFU/ml is numerically genomes/g under the explicit
        # 1 ml wet mucosa ~= 1 g biopsy-density approximation; no mg scaling applies.
        values = [math.log10(max(float(v), 1.0)) for v in rec["cells_per_ml"]]
        return mean_ci95(values)

    q02_mean, q02_lo, q02_hi, q02_n = qpcr_summary("MUC-QPCR-02", "cecum")
    q03_mean, q03_lo, q03_hi, q03_n = qpcr_summary("MUC-QPCR-03", "descending")

    conv = convert_depth_resolved_mucus_16s(
        p2in["MUC-16S-05"]["inner_cells"],
        p2in["MUC-16S-05"]["outer_cells"],
        p2in["MUC-16S-05"]["flora_inner"],
        p2in["MUC-16S-05"]["flora_outer"],
        label="MUC-16S-05 canonical scorecard",
    )
    ratio_groups = grouped([float(x) for x in conv["superficial_to_deep_ratio"].value], 3)
    ratio_by_arm = [statistics.mean(vals) for vals in ratio_groups]
    ratio_mean, ratio_lo, ratio_hi, ratio_n = mean_ci95(ratio_by_arm)

    richness_mean, richness_lo, richness_hi, richness_n = long["richness"]
    long02_mean, long02_lo, long02_hi, long02_n = long["newcomer_immigrant_fraction_conditional"]
    long08_mean, long08_lo, long08_hi, long08_n = long["nonresident_abundance_fraction"]

    col07 = p4["COL-07"]
    col07_wilson = col07["persistence_rate_wilson"]

    targets = {
        "MUC-16S-01": target(
            "fail" if not (0.68 <= rel_mean <= 3.81) else "pass",
            rel_mean,
            "relative_abundance_percent",
            rel_n,
            rel_lo,
            rel_hi,
            target_band_percent=[0.68, 3.81],
        ),
        "MUC-16S-05": target(
            "pass" if ratio_mean > 1.0 else "fail",
            ratio_mean,
            "superficial_to_deep_relative_abundance_ratio",
            ratio_n,
            ratio_lo,
            ratio_hi,
            qualitative_target="superficial enrichment over deep mucosa",
        ),
        "MUC-QPCR-02": target(
            "pass" if (4.68 - 1.21) <= q02_mean <= (4.68 + 1.21) else "fail",
            q02_mean,
            "log10_genomes_per_g_wet_mucosa",
            q02_n,
            q02_lo,
            q02_hi,
            target_center_width=[4.68, 1.21],
        ),
        "MUC-QPCR-03": target(
            "pass" if (4.71 - 0.83) <= q03_mean <= (4.71 + 0.83) else "fail",
            q03_mean,
            "log10_genomes_per_g_wet_mucosa",
            q03_n,
            q03_lo,
            q03_hi,
            target_center_width=[4.71, 0.83],
        ),
        "TR-12": target(
            "fail",
            -float(p3["TR-12"]["spearman_rho"]),
            "spearman_rho_producer_frequency_vs_turnover_rate",
            int(p3["TR-12"]["n_hosts"]),
            "",
            "",
            measured_vs_transit_time_rho=float(p3["TR-12"]["spearman_rho"]),
            spearman_p_value=float(p3["TR-12"]["spearman_p_value"]),
            target="rho <= -0.80, pooled p < 0.01",
        ),
        "HOST-ECO-01": target(
            "fail",
            float(p3["HOST-ECO-01"]["regional_amova_variance_pct"]),
            "regional_amova_variance_percent",
            int(p3["HOST-ECO-01"]["n_hosts"]),
            "",
            "",
            proximal_to_distal_producer_delta=float(p3["HOST-ECO-01"]["proximal_to_distal_producer_delta"]),
            target="AMOVA 15-40% and monotonic proximal-to-distal ColE2 increase",
        ),
        "KIN-COL-09": target(
            "inconclusive",
            float(p4["KIN-COL-09"]["fold_above_basal"]),
            "fold_above_basal_sos_lysis_proxy",
            10,
            "",
            "",
            reason="Layer-3 output is an SOS-lysis-rate proxy, not single-cell GFP operon fluorescence; positive deaths occur but fold_above_basal < 1",
        ),
        "KIN-COL-10": target(
            "fail",
            float(p4["KIN-COL-10"]["terminal_c_fraction"]),
            "terminal_producer_fraction",
            10,
            "",
            "",
            terminal_r_over_rs=float(p4["KIN-COL-10"]["terminal_r_over_rs"]),
            target="C fraction 0.15-0.65 and R/(R+S) >= 0.65",
        ),
        "COL-07": target(
            "fail",
            int(col07["day84_c_persisted_count"]),
            "cages_with_day84_c_persistence_out_of_6",
            int(col07["n_cohorts"]),
            float(col07_wilson["ci_low"]),
            float(col07_wilson["ci_high"]),
            cage_csr_coexistence_count=int(col07["cage_csr_coexistence_count"]),
            target="C persistence >=3/6 cages and multi-strain coexistence >=3/6 cages with cyclic dominance",
        ),
        "LONG-01": target(
            "pass" if richness_mean >= 3.5 and float(long["structured_fraction"]) > 0.5 else "fail",
            richness_mean,
            "final_extant_strain_richness_per_host_operational",
            richness_n,
            richness_lo,
            richness_hi,
            regionally_structured_host_fraction=float(long["structured_fraction"]),
            measurement_scope="operational final-chain strain census and regional max-difference reduction, not direct biopsy sampling",
        ),
        "LONG-02": target(
            "pass" if 0.65 <= long02_mean <= 0.95 and int(long["arms_with_extant_mutant"]) >= 1 else "fail",
            long02_mean,
            "immigrant_fraction_of_extant_newcomers_conditional",
            long02_n,
            long02_lo,
            long02_hi,
            arms_with_extant_mutant=int(long["arms_with_extant_mutant"]),
            measurement_scope="operational final extant-newcomer origin reduction",
        ),
        "LONG-08": target(
            "pass" if 0.005 <= long08_mean <= 0.08 else "fail",
            long08_mean,
            "nonresident_abundance_fraction_operational",
            long08_n,
            long08_lo,
            long08_hi,
            measurement_scope="operational final nonresident-abundance proxy for 6-month strain replacement",
        ),
    }
    return {
        "schema": "stage3_canonical_wave_f3_readout.v1",
        "execution_git_sha": V220_SHA,
        "wave_source": "Wave F3 v2.2.0 canonical target reduction",
        "verdict_mapping_disclosure": (
            "Pass/fail uses explicit frozen target bands where measurable. LONG-01/02/08 "
            "are operational final-provenance reductions disclosed in the collation contract; "
            "KIN-COL-09 is inconclusive because the artifact supports only an SOS-lysis proxy. "
            "MUC-QPCR-02/03 are site-resolved cecum/descending proxies for right/left colon; "
            "under the 1 ml wet mucosa ~= 1 g approximation, cells/ml is numerically genomes/g "
            "and is not multiplied by 1000."
        ),
        "longitudinal_operational_details": long,
        "targets": targets,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite-inputs", required=True)
    parser.add_argument("--wave-f3-evaluation", required=True)
    parser.add_argument("--canary-collection", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    payload = build(args)
    out = Path(args.output)
    write_text_file(out, strict_json(payload))
    print(json.dumps({"written": str(out), "targets": len(payload["targets"])}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
