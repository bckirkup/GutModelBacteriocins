#!/usr/bin/env python3
"""Run the bounded local diagnostic slice and write the committed ledger.

This is a numerics/integration diagnostic only: tiny domains, short horizons,
one process at a time.  It is not ecological outcome evidence and it does not
authorize AWS Batch submission.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

from analyze import main as analyze_main
from design import build_factorial_config, build_stress_probe_config
from gut_ibm_tools.path_utils import write_text_file

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
OUT = ROOT / "out"
BIN = REPO / "build-serial" / "gut_ibm"
SEED = 20261211
OUTPUT_H5 = "output.h5"
INPUT_JSON = "input.json"
ARM_METADATA_JSON = "arm_metadata.json"


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")


def diagnostic_specs() -> list[dict]:
    specs = []
    missing_cells = [
        ("human_commensal", "vivo", "1pM"),
        ("murine_monoxenic", "vivo", "1uM"),
    ]
    for community, physical, b12 in missing_cells:
        for toxin in ["null", "cole2", "cole2_kill_null"]:
            specs.append({
                "community": community, "physical_regime": physical, "b12_label": b12,
                "producer_state": "inducible_lysogen", "toxin_arm": toxin,
            })
    # One-cell non-DNase/carriage-control slice.
    for toxin in ["cole1", "cole1_kill_null", "colia", "colia_kill_null", "colb", "colb_kill_null"]:
        specs.append({
            "community": "murine_monoxenic", "physical_regime": "vivo", "b12_label": "1uM",
            "producer_state": "inducible_lysogen", "toxin_arm": toxin,
        })
    # Cryptic and phage-immune phenocopy separation in the same canary cell.
    for state in ["cryptic_only", "phage_immune_control", "susceptible"]:
        specs.append({
            "community": "murine_monoxenic", "physical_regime": "vivo", "b12_label": "1uM",
            "producer_state": state, "toxin_arm": "cole2",
        })
    return specs


def arm_name(meta: dict) -> str:
    if meta.get("arm_kind") == "stress_probe":
        return f"stress_{meta['stress_name']}_s{SEED}"
    return (
        f"{meta['community_context']}_{meta['physical_regime']}_{meta['b12_label']}_"
        f"{meta['producer_state']}_{meta['toxin_arm']}_s{SEED}"
    )


def generate(out_dir: Path) -> list[str]:
    names = []
    manifest_rows = []
    for spec in diagnostic_specs():
        cfg, meta = build_factorial_config(**spec, seed=SEED, local_diagnostic=True)
        name = arm_name(meta)
        arm_dir = out_dir / name
        cfg["hdf5_file"] = str(arm_dir / OUTPUT_H5)
        write_json(arm_dir / INPUT_JSON, cfg)
        write_json(arm_dir / ARM_METADATA_JSON, meta)
        names.append(name)
        manifest_rows.append({"arm": name, "seed": SEED, "kind": "factorial", **meta})
    # Forced-release DNase cross-induction probes. These deliberately use a
    # high producer SOS basal hazard to exercise sublethal ColE2 exposure in a
    # short local diagnostic; they are mechanism probes, not ecological SOS-rate
    # parameter claims.  Null and carriage-matched kill-null arms remain paired.
    for physical in ["vitro", "vivo"]:
        for toxin in ["null", "cole2", "cole2_kill_null"]:
            cfg, meta = build_factorial_config(
                community="murine_monoxenic",
                physical_regime=physical,
                b12_label="1uM",
                producer_state="susceptible",
                toxin_arm=toxin,
                seed=SEED,
                local_diagnostic=True,
            )
            cfg["sos_basal_rate"] = 1.0e-3
            meta["arm_kind"] = "cross_induction_probe"
            meta["cross_probe_sos_basal_rate_per_s"] = 1.0e-3
            meta["cross_probe_interpretation"] = (
                "forced_producer_release_mechanism_probe_not_ecological_sos_rate"
            )
            name = f"xind_murine_{physical}_1uM_{toxin}_s{SEED}"
            arm_dir = out_dir / name
            cfg["hdf5_file"] = str(arm_dir / OUTPUT_H5)
            write_json(arm_dir / INPUT_JSON, cfg)
            write_json(arm_dir / ARM_METADATA_JSON, meta)
            names.append(name)
            manifest_rows.append({"arm": name, "seed": SEED, "kind": "cross_induction_probe", **meta})
    for stress in ["depaepe_mouse_low", "depaepe_mouse_high", "mitc_exvivo_low", "mitc_exvivo_high"]:
        cfg, meta = build_stress_probe_config(stress_name=stress, seed=SEED)
        name = arm_name(meta)
        arm_dir = out_dir / name
        cfg["hdf5_file"] = str(arm_dir / OUTPUT_H5)
        write_json(arm_dir / INPUT_JSON, cfg)
        write_json(arm_dir / ARM_METADATA_JSON, meta)
        names.append(name)
        manifest_rows.append({"arm": name, "seed": SEED, "kind": "stress_probe", **meta})
    write_json(out_dir / "manifest.json", {
        "arm_count": len(names),
        "aws_batch_authorized": False,
        "diagnostic_only": True,
        "arms": manifest_rows,
    })
    return names


def run_arms(out_dir: Path, names: list[str], timeout_s: int) -> list[dict]:
    rows = []
    for name in names:
        arm_dir = out_dir / name
        log_path = arm_dir / "run.log"
        started = time.time()
        with log_path.open("w") as log:
            proc = subprocess.run(
                [str(BIN), str((arm_dir / INPUT_JSON).resolve())],
                cwd=arm_dir,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout_s,
                check=False,
            )
        rows.append({
            "arm": name,
            "returncode": proc.returncode,
            "wall_s": round(time.time() - started, 3),
            "output_exists": (arm_dir / OUTPUT_H5).exists(),
        })
    return rows


def read_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def cross_contrast_lines(analysis_rows: list[dict]) -> list[str]:
    by_arm = {row.get("arm", ""): row for row in analysis_rows}
    lines = []
    for physical in ("vitro", "vivo"):
        prefix = f"xind_murine_{physical}_1uM"
        null = by_arm.get(f"{prefix}_null_s20261211", {})
        dnase = by_arm.get(f"{prefix}_cole2_s20261211", {})
        kill_null = by_arm.get(f"{prefix}_cole2_kill_null_s20261211", {})
        if not null or not dnase or not kill_null:
            continue

        def val(row: dict, key: str) -> float:
            try:
                return float(row.get(key, 0.0) or 0.0)
            except (TypeError, ValueError):
                return 0.0

        lines.append(
            "- {physical}: ColE2-null Δinductions={di:.3g}, "
            "Δinducible rate={dr:.3g}/bact/day; ColE2-kill-null "
            "Δinductions={dki:.3g}, Δinducible rate={dkr:.3g}/bact/day "
            "(single-seed forced-release mechanism probe).".format(
                physical=physical,
                di=val(dnase, "prophage_inductions") - val(null, "prophage_inductions"),
                dr=val(dnase, "prophage_rate_inducible_per_bacterium_day")
                - val(null, "prophage_rate_inducible_per_bacterium_day"),
                dki=val(dnase, "prophage_inductions") - val(kill_null, "prophage_inductions"),
                dkr=val(dnase, "prophage_rate_inducible_per_bacterium_day")
                - val(kill_null, "prophage_rate_inducible_per_bacterium_day"),
            )
        )
    return lines


def write_snapshot(out_dir: Path, snapshot_dir: Path) -> None:
    if snapshot_dir.exists():
        shutil.rmtree(snapshot_dir)
    snapshot_dir.mkdir(parents=True)
    for arm_dir in sorted(out_dir.iterdir()):
        if not arm_dir.is_dir() or arm_dir.name == "analysis":
            continue
        target = snapshot_dir / arm_dir.name
        target.mkdir(parents=True)
        for filename in ("summary.csv", "provenance.json", ARM_METADATA_JSON):
            source = arm_dir / filename
            if source.exists():
                shutil.copy2(source, target / filename)
    analysis = out_dir / "analysis"
    for filename in ("summary_by_arm.csv", "bounded_diagnostic_summary.json"):
        source = analysis / filename
        if source.exists():
            shutil.copy2(source, snapshot_dir / filename)


def write_ledger(run_rows: list[dict], analysis_rows: list[dict], ledger_path: Path) -> None:
    by_arm = {row["arm"]: row for row in analysis_rows}
    lines = [
        "# Prophage/biocontainment bounded local diagnostic ledger",
        "",
        "Scope: tiny-domain serial diagnostics at one seed: 30-minute factorial smoke rows plus 6-hour stress-hazard probes. These are integration and provenance checks, not ecological outcome evidence, not a canary, and not AWS Batch authorization.",
        "",
        "Campaign gate remains: geometry/seed validation, local smoke, then >=20 seeds at one factorial cell; stop after that canary for user review.",
        "",
        "## Structural gate status",
        "",
        "- `phage_immune_control` is a producer-side phenocopy of cryptic superinfection immunity because no independent non-prophage phage-immunity agent bit exists; the focal sensitive strain always starts susceptible.",
        "- Majeed ColE2/ColE7 reciprocal induction is blocked structurally: ColE7 is absent from the plasmid library. ColE2 nuclease cross-induction is measurable, but no ColE7 reciprocity claim is made.",
        "- Orthogonal containment is metadata-only (`orthogonal_kill_switch_required` on phage-immune ColE2 arms); the engine has no dynamic kill switch.",
        "- Henrot 2026 remains unreviewed observational context and is not used as a hard falsification gate.",
        "",
        "## Local diagnostic rows",
        "",
        "Summary scope-metadata violations: " + (
            "none" if not any(row.get("scope_metadata_violation") == "True" for row in analysis_rows)
            else "present; see summary_by_arm.csv"
        ),
        "",
        "| arm | rc | termination | inductions | community /bact/d | inducible /bact/d | stress meas/target | false-zero | scope conj/trans |",
        "|---|---:|---|---:|---:|---:|---:|---|---|",
    ]
    for run in run_rows:
        row = by_arm.get(run["arm"], {})
        lines.append(
            "| {arm} | {rc} | {term} | {ind} | {community} | {inducible} | {stress_ratio} | {false_zero} | {conj}/{trans} |".format(
                arm=run["arm"],
                rc=run["returncode"],
                term=row.get("termination_cause", "missing"),
                ind=row.get("prophage_inductions", ""),
                community=row.get("prophage_rate_community_per_bacterium_day", ""),
                inducible=row.get("prophage_rate_inducible_per_bacterium_day", ""),
                stress_ratio=row.get("stress_measured_over_target_hazard", ""),
                false_zero=row.get("false_zero_rate_violation", ""),
                conj=row.get("scope_conjugation_provenance", ""),
                trans=row.get("scope_transduction_provenance", ""),
            )
        )
    lines += [
        "",
        "## DNase cross-induction mechanism probes",
        "",
        "Kill-null here zeroes receptor mortality and bacteriocin SOS cross-induction but deliberately retains nuclease exposure in the Spec 14 prophage DNA-damage Hill term; it is a sublethal-damage probe, not a prophage-damage-negative control.",
        "",
        *cross_contrast_lines(analysis_rows),
        "",
        "## Interpretation boundaries",
        "",
        "- Zero factorial induction rows are expected at the 30-minute smoke horizon for low spontaneous hazards; they are not active-outbreak evidence. The positive stress rows are the active-outbreak false-zero regression readout.",
        "- Lopez 2025 is a human community contextual baseline only, not a ceiling on acute SOS or monoxenic mouse arms.",
        "- De Paepe 2016 and Frazao 2022 are regime-specific hazard sensitivity bounds; the stress probes are effective acute-SOS hazards, not ecological parameter claims.",
        "- Hu 2023 is reported only as a recovered-phage-DNA abundance multiplier (2.13x vitro / 11x vivo), not as a direct hazard multiplier.",
        "- Conventional-SPF and streptomycin-SPF niche-expansion templates are separate `host_regime_class`/`mouse_niche_regime` values and are never merged with germ-free/dixenic mechanistic rows.",
    ]
    write_text_file(ledger_path, "\n".join(lines) + "\n", allow_external=True)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--bin", type=Path, default=BIN)
    parser.add_argument("--timeout-s", type=int, default=900)
    parser.add_argument("--generate-only", action="store_true")
    parser.add_argument("--ledger", type=Path, default=ROOT / "LOCAL_DIAGNOSTIC_LEDGER.md")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    args.out = args.out.resolve()
    names = generate(args.out)
    print(f"generated {len(names)} diagnostic arms")
    if args.generate_only:
        return 0
    if not args.bin.exists():
        raise FileNotFoundError(f"missing serial executable: {args.bin}")
    run_rows = run_arms(args.out, names, args.timeout_s)
    write_json(args.out / "run_rows.json", {"rows": run_rows})
    analysis_rc = analyze_main(["--run-root", str(args.out)])
    analysis_rows = read_rows(args.out / "analysis" / "summary_by_arm.csv")
    write_ledger(run_rows, analysis_rows, args.ledger)
    write_snapshot(args.out, ROOT / "diagnostic_snapshot")
    failed = [row for row in run_rows if row["returncode"] != 0 or not row["output_exists"]]
    print(f"ran {len(run_rows)} arms; failed={len(failed)}; analyzer_rc={analysis_rc}")
    return 1 if failed or analysis_rc else 0


if __name__ == "__main__":
    sys.exit(main())
