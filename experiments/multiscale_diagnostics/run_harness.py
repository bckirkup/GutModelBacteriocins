#!/usr/bin/env python3
"""Run and summarize the Spec 13 post-merge multiscale diagnostic harness.

The harness executes the physical dt=60 s dynamics for the labelled horizons;
only observability is compressed to hourly samples. This runner writes one
combined measured/inferred/hypothesis markdown ledger for all seeds.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT_DIR = HERE / "out"
LEDGER = HERE / "MULTISCALE_DIAGNOSTIC_LEDGER.md"
DEFAULT_SEEDS = [20261201, 20261202]
REGIONS = ("cecum", "transverse", "descending")
TYPES = ("crypt", "exposed_proximal", "exposed_distal")
THRESHOLDS = (1, 10, 50)
HORIZONS = (86400.0, 172800.0, 259200.0)


def binary_path() -> Path:
    return REPO / "build-serial" / "tests" / "multiscale_diagnostics"


def run_seed(seed: int) -> Path:
    seed_text = str(seed)
    if re.fullmatch(r"\d{1,20}", seed_text) is None or not 0 <= seed <= 0xFFFFFFFFFFFFFFFF:
        raise ValueError(f"seed outside uint64 harness range: {seed}")
    binary = binary_path().resolve(strict=True)
    expected_binary = (REPO / "build-serial" / "tests" / "multiscale_diagnostics").resolve()
    if binary != expected_binary:
        raise RuntimeError(f"unexpected harness binary path: {binary}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    output = OUT_DIR / f"multiscale_diagnostics_seed{seed}.json"
    log_path = OUT_DIR / f"multiscale_diagnostics_seed{seed}.log"
    started = time.time()
    with log_path.open("w") as log:
        proc = subprocess.run(
            [str(binary), "--seed", seed_text, "--out", str(output)],
            cwd=REPO,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    if proc.returncode != 0:
        raise RuntimeError(f"seed {seed} exited {proc.returncode}; see {log_path}")
    if not output.exists():
        raise RuntimeError(f"seed {seed} did not write {output}")
    wall = time.time() - started
    with output.open() as fh:
        json.load(fh)
    print(f"seed {seed}: harness completed in {wall:.1f}s -> {output}", flush=True)
    return output


def load_results(paths: list[Path]) -> list[dict[str, Any]]:
    results = []
    for path in paths:
        with path.open() as fh:
            results.append(json.load(fh))
    return results


def samples_at(samples: list[dict[str, Any]], time_s: float) -> dict[str, Any]:
    for sample in samples:
        if abs(float(sample["time_s"]) - time_s) < 1e-6:
            return sample
    raise KeyError(f"missing physical sample at {time_s}")


def type_occupancy(scan: dict[str, Any], type_index: int) -> float:
    total = scan["type_patches"][type_index]
    return scan["type_occupied_ge1"][type_index] / max(total, 1)


def threshold_occupancy(scan: dict[str, Any], threshold_index: int) -> float:
    total = sum(scan["type_patches"])
    return scan["occupied_thresholds"][threshold_index] / max(total, 1)


def mean_window(
    samples: list[dict[str, Any]], lo_s: float, hi_s: float, value
) -> float:
    selected = [
        value(sample)
        for sample in samples
        if lo_s < float(sample["time_s"]) <= hi_s
    ]
    if not selected:
        return 0.0
    return sum(selected) / len(selected)


def saturation_metric(samples: list[dict[str, Any]], scan_getter, threshold_index: int) -> dict[str, float | bool]:
    def value(sample):
        return threshold_occupancy(scan_getter(sample), threshold_index)

    prior = mean_window(samples, 86400.0, 172800.0, value)
    tail = mean_window(samples, 172800.0, 259200.0, value)
    v24 = value(samples_at(samples, 86400.0))
    v48 = value(samples_at(samples, 172800.0))
    v72 = value(samples_at(samples, 259200.0))
    denom = max(abs(prior), 1e-12)
    rel_change = (tail - prior) / denom
    total_patches = sum(scan_getter(samples_at(samples, 259200.0))["type_patches"])
    one_patch = 1.0 / max(total_patches, 1)
    return {
        "occ24": v24,
        "occ48": v48,
        "occ72": v72,
        "mean24_48": prior,
        "mean48_72": tail,
        "relative_window_change": rel_change,
        "within_5pct_or_one_patch": abs(tail - prior) <= max(0.05 * abs(prior), one_patch),
    }


def destination_summary(reseeds: dict[str, Any]) -> dict[str, int]:
    grouped: dict[str, int] = {}
    for dest in reseeds["destinations"]:
        key = f"{dest['type']}/{'live' if dest['live'] else 'tabulated'}/{dest['status_after']}"
        grouped[key] = grouped.get(key, 0) + int(dest["cells"])
    return dict(sorted(grouped.items()))


def fmt_float(x: float) -> str:
    if abs(x) >= 1e4 or (0 < abs(x) < 1e-3):
        return f"{x:.3e}"
    return f"{x:.4g}"


def horizon_occupancy_rows(samples: list[dict[str, Any]], scan_getter) -> list[list[str]]:
    rows = []
    for horizon in HORIZONS:
        scan = scan_getter(samples_at(samples, horizon))
        fractions = [threshold_occupancy(scan, i) for i in range(len(THRESHOLDS))]
        type_fracs = [type_occupancy(scan, i) for i in range(len(TYPES))]
        rows.append(
            [
                f"{horizon / 3600:.0f}",
                *[f"{x:.4f}" for x in fractions],
                *[f"{x:.4f}" for x in type_fracs],
                str(scan["status_patches_active_bloom_spatial"][0]),
                str(scan["status_patches_active_bloom_spatial"][1]),
                str(scan["status_patches_active_bloom_spatial"][2]),
            ]
        )
    return rows


def table(headers: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    out.extend("| " + " | ".join(row) + " |" for row in rows)
    return "\n".join(out)


def layer2_scan_getter(sample):
    return sample["scan"]


def chain_region_scan_getter(region_index: int):
    def get(sample):
        return sample["regions"][region_index]

    return get


LAYER2_GATE_ARMS = (
    "layer2_bloom_factor_2_reference", "layer2_bloom_factor_10_reference",
    "layer2_bloom_factor_2_forced", "layer2_bloom_factor_10_forced",
    "layer2_live_crypt_probe",
)
LAYER2_BLOOM_ARMS = (
    "layer2_bloom_factor_2_reference", "layer2_bloom_factor_10_reference",
    "layer2_bloom_factor_2_forced", "layer2_bloom_factor_10_forced",
)


def _provenance_rows(results: list[dict[str, Any]], paths: list[Path]) -> list[list[str]]:
    prov_rows = []
    for result, path in zip(results, paths):
        prov_rows.append(
            [
                str(result["seed"]),
                result["git_sha"],
                str(result["dt_s"]),
                "86400/172800/259200",
                str(path.relative_to(REPO)),
            ]
        )
    return prov_rows


def _layer2_gate_flags(
    seed: str,
    arm_name: str,
    arm: dict[str, Any],
    result: dict[str, Any],
    ledger_delta: int,
    invalidating: list[str],
    zero_exposure: list[str],
) -> None:
    if ledger_delta <= 0 and "reference" not in arm_name:
        invalidating.append(f"seed {seed} {arm_name}: zero ledger reseeds")
    if arm["closure_failures"] != 0 or not arm["ledger"]["closed"]:
        invalidating.append(f"seed {seed} {arm_name}: population/death ledger nonclosure")
    if arm_name == "layer2_bloom_factor_2_forced" and arm["bloom_measurement"]["bloom_halt_events"] <= 0:
        invalidating.append(f"seed {seed} {arm_name}: bloom halt mechanism had zero events")
    if arm_name == "layer2_live_crypt_probe" and arm["ledger"]["biological_deaths"] <= 0:
        invalidating.append(f"seed {seed} {arm_name}: live biological death mechanism had zero events")
    if arm_name == "layer2_live_crypt_probe" and arm["audit_measurement"]["records"] <= 0:
        invalidating.append(f"seed {seed} {arm_name}: live audit mechanism had zero records")
    if "reference" in arm_name and (
        ledger_delta <= 0
        or arm["bloom_measurement"]["bloom_halt_events"] <= 0
        or arm["termination_cause"] != "horizon_reached"
    ):
        zero_exposure.append(
            f"seed {seed} {arm_name}: reseeds={ledger_delta}, "
            f"BloomHalted events={arm['bloom_measurement']['bloom_halt_events']}, "
            f"termination={arm['termination_cause']} after "
            f"{arm['steps_completed'] * result['dt_s'] / 3600.0:.2f} h"
        )


def _layer2_gate_row(seed: str, arm_name: str, arm: dict[str, Any], ledger_delta: int) -> list[str]:
    return [
        seed,
        arm_name,
        str(ledger_delta),
        str(arm["reseed_measurement"]["observed_cells"]),
        str(arm["bloom_measurement"]["bloom_halt_events"]),
        str(arm["ledger"]["biological_deaths"]),
        str(arm["audit_measurement"]["records"]),
        str(arm["closure_failures"]),
        str(arm["ledger"]["closed"]).lower(),
    ]


def _chain_gate_row(seed: str, chain: dict[str, Any], chain_reseeds: int) -> list[str]:
    return [
        seed,
        "layer3_chain",
        str(chain_reseeds),
        str(chain["reseed_measurement"]["observed_cells"]),
        "n/a",
        str(sum(x["biological_deaths"] for x in chain["segment_ledgers"])),
        "n/a",
        str(chain["closure_failures"]),
        str(chain["ledger"]["closed"]).lower(),
    ]


def _collect_gate_rows(results: list[dict[str, Any]]) -> tuple[list[list[str]], list[str], list[str]]:
    gate_rows = []
    invalidating = []
    zero_exposure = []
    for result in results:
        seed = str(result["seed"])
        arms = result["arms"]
        for arm_name in LAYER2_GATE_ARMS:
            arm = arms[arm_name]
            ledger_delta = arm["reseed_measurement"]["ledger_cells_at_end"] - arm["reseed_measurement"]["ledger_cells_at_start"]
            _layer2_gate_flags(seed, arm_name, arm, result, ledger_delta, invalidating, zero_exposure)
            gate_rows.append(_layer2_gate_row(seed, arm_name, arm, ledger_delta))
        chain = arms["layer3_chain"]
        chain_reseeds = chain["reseed_measurement"]["ledger_cells_at_end"] - chain["reseed_measurement"]["ledger_cells_at_start"]
        if chain_reseeds <= 0:
            invalidating.append(f"seed {seed} layer3_chain: zero ledger reseeds")
        if chain["closure_failures"] != 0 or not chain["ledger"]["closed"]:
            invalidating.append(f"seed {seed} layer3_chain: chain ledger nonclosure")
        gate_rows.append(_chain_gate_row(seed, chain, chain_reseeds))
    return gate_rows, invalidating, zero_exposure


def _destination_rows(results: list[dict[str, Any]]) -> list[list[str]]:
    dest_rows = []
    for result in results:
        seed = str(result["seed"])
        for arm_name in ("layer2_bloom_factor_10_forced", "layer2_live_crypt_probe", "layer3_chain"):
            grouped = destination_summary(result["arms"][arm_name]["reseed_measurement"])
            rendered = "; ".join(f"{k}: {v}" for k, v in grouped.items()) or "none"
            dest_rows.append([seed, arm_name, rendered])
    return dest_rows


def _bloom_row(seed: str, arm_name: str, arm: dict[str, Any], dt_s: float) -> list[str]:
    bloom = arm["bloom_measurement"]
    final_scan = arm["compressed_hourly_samples"][-1]["scan"]
    statuses = final_scan["status_patches_active_bloom_spatial"]
    return [
        seed,
        arm_name.removeprefix("layer2_bloom_factor_"),
        str(bloom["factor"]),
        str(bloom["bloom_halt_events"]),
        "n/a" if bloom["first_bloom_time_s"] < 0 else fmt_float(float(bloom["first_bloom_time_s"]) / 3600.0),
        "n/a" if bloom["first_bloom_time_s"] < 0 else fmt_float(bloom["first_bloom_count_over_baseline"]),
        "n/a" if bloom["first_bloom_time_s"] < 0 else fmt_float(bloom["first_bloom_required_ratio"]),
        fmt_float(bloom["max_active_count_over_baseline"]),
        f"{statuses[0]}/{statuses[1]}/{statuses[2]}",
        fmt_float(arm["steps_completed"] * dt_s / 3600.0),
        arm["termination_cause"],
    ]


def _bloom_rows(results: list[dict[str, Any]]) -> list[list[str]]:
    bloom_rows = []
    for result in results:
        seed = str(result["seed"])
        for arm_name in LAYER2_BLOOM_ARMS:
            bloom_rows.append(_bloom_row(seed, arm_name, result["arms"][arm_name], result["dt_s"]))
    return bloom_rows


def _occupancy_section_lines(results: list[dict[str, Any]]) -> list[str]:
    headers = [
        "h",
        "occ>=1",
        "occ>=10",
        "occ>=50",
        "crypt occ",
        "proximal occ",
        "distal occ",
        "Active patches",
        "BloomHalted",
        "SpatialHalted",
    ]
    lines: list[str] = []
    for result in results:
        seed = result["seed"]
        lines.append(f"#### Seed {seed}: standalone Layer 2 forced-exposure arm, bloom_factor=10")
        rows = horizon_occupancy_rows(
            result["arms"]["layer2_bloom_factor_10_forced"]["compressed_hourly_samples"],
            layer2_scan_getter,
        )
        lines.append(table(headers, rows))
        lines.append("")
        for region_index, region in enumerate(REGIONS):
            lines.append(f"#### Seed {seed}: Layer 3 {region}")
            rows = horizon_occupancy_rows(
                result["arms"]["layer3_chain"]["compressed_hourly_samples"],
                chain_region_scan_getter(region_index),
            )
            lines.append(table(headers, rows))
            lines.append("")
    return lines


def _type_occupancy_at(samples: list[dict[str, Any]], type_index: int, horizon_s: float) -> float:
    return type_occupancy(samples_at(samples, horizon_s)["scan"], type_index)


def _append_layer2_type_drift_rows(
    seed: str,
    samples: list[dict[str, Any]],
    drift_rows: list[list[str]],
) -> None:
    for type_index, patch_type in enumerate(TYPES):
        v24 = _type_occupancy_at(samples, type_index, 86400.0)
        v48 = _type_occupancy_at(samples, type_index, 172800.0)
        v72 = _type_occupancy_at(samples, type_index, 259200.0)
        drift_rows.append(
            [seed, "layer2", patch_type, f"{v24:.4f}", f"{v48:.4f}", f"{v72:.4f}", f"{v72 - v48:+.4f}"]
        )


def _append_layer2_saturation_rows(
    seed: str,
    samples: list[dict[str, Any]],
    drift_rows: list[list[str]],
    layer2_rel_changes: list[float],
) -> None:
    for threshold_index, threshold in enumerate(THRESHOLDS):
        metric = saturation_metric(samples, layer2_scan_getter, threshold_index)
        layer2_rel_changes.append(float(metric["relative_window_change"]))
        drift_rows.append(
            [
                seed,
                "layer2 saturation",
                f"occ>={threshold}",
                fmt_float(metric["occ24"]),
                fmt_float(metric["occ48"]),
                fmt_float(metric["occ72"]),
                f"rel48-72vs24-48 {metric['relative_window_change']:+.3f}",
            ]
        )


def _append_chain_saturation_rows(
    seed: str,
    chain_samples: list[dict[str, Any]],
    drift_rows: list[list[str]],
    chain_rel_changes: dict[int, list[float]],
) -> None:
    for region_index, region in enumerate(REGIONS):
        for threshold_index, threshold in enumerate(THRESHOLDS):
            metric = saturation_metric(
                chain_samples, chain_region_scan_getter(region_index), threshold_index
            )
            chain_rel_changes[threshold].append(float(metric["relative_window_change"]))
            drift_rows.append(
                [
                    seed,
                    f"layer3 {region} saturation",
                    f"occ>={threshold}",
                    fmt_float(metric["occ24"]),
                    fmt_float(metric["occ48"]),
                    fmt_float(metric["occ72"]),
                    f"rel48-72vs24-48 {metric['relative_window_change']:+.3f}",
                ]
            )


def _drift_rows(results: list[dict[str, Any]]) -> tuple[list[list[str]], list[float], dict[int, list[float]]]:
    drift_rows: list[list[str]] = []
    layer2_rel_changes: list[float] = []
    chain_rel_changes = {threshold: [] for threshold in THRESHOLDS}
    for result in results:
        seed = str(result["seed"])
        samples = result["arms"]["layer2_bloom_factor_10_forced"]["compressed_hourly_samples"]
        _append_layer2_type_drift_rows(seed, samples, drift_rows)
        audit = result["arms"]["layer2_live_crypt_probe"]["audit_measurement"]
        drift_rows.append(
            [
                seed,
                "live crypt audit",
                "live-vs-shadow rel diff",
                "n/a",
                "n/a",
                "n/a",
                f"final {fmt_float(audit['final_rel_diff'])}; max {fmt_float(audit['max_rel_diff'])} over 2 h",
            ]
        )
        _append_layer2_saturation_rows(seed, samples, drift_rows, layer2_rel_changes)
        chain_samples = result["arms"]["layer3_chain"]["compressed_hourly_samples"]
        _append_chain_saturation_rows(seed, chain_samples, drift_rows, chain_rel_changes)
    return drift_rows, layer2_rel_changes, chain_rel_changes


def _rel_phrase(values: list[float]) -> str:
    if not values:
        return "has no measurement"
    lo = min(values)
    hi = max(values)
    extent = f"relative window changes {lo:+.3f} to {hi:+.3f}"
    if lo > 0.05:
        return f"is still rising rather than saturated ({extent})"
    if hi < -0.05:
        return f"is still declining rather than saturated ({extent})"
    if abs(lo) <= 0.05 and abs(hi) <= 0.05:
        return f"is approximately stable ({extent})"
    return f"is mixed or unsettled ({extent})"


def _lumen_and_partition_rows(results: list[dict[str, Any]]) -> tuple[list[list[str]], list[list[str]]]:
    lumen_rows = []
    partition_rows = []
    for result in results:
        seed = str(result["seed"])
        chain_samples = result["arms"]["layer3_chain"]["compressed_hourly_samples"]
        for horizon in HORIZONS:
            sample = samples_at(chain_samples, horizon)
            if "lumen" not in sample:
                continue
            for region_index, region in enumerate(REGIONS):
                lum = sample["lumen"][region_index]
                lumen_rows.append(
                    [
                        seed,
                        f"{horizon / 3600:.0f}",
                        region,
                        fmt_float(lum["total_cells"]),
                        str(lum["n_lineages"]),
                        fmt_float(lum["mean_mu_per_s"]),
                        fmt_float(lum["carbon_mol_m3"]),
                        fmt_float(lum["acetate_mol_m3"]),
                    ]
                )
        final = chain_samples[-1]
        if "mucosal_patch_cells" in final:
            partition_rows.append(
                [
                    seed,
                    fmt_float(final["mucosal_patch_cells"]),
                    fmt_float(final["mucosal_pool_cells"]),
                    fmt_float(final["luminal_cells"]),
                    fmt_float(final["stocks"]),
                    fmt_float(final["stool_cfu_per_g"]),
                ]
            )
        else:
            partition_rows.append([seed, "n/a", "n/a", "n/a", "n/a", "n/a"])
    return lumen_rows, partition_rows


def _ledger_rows(results: list[dict[str, Any]]) -> list[list[str]]:
    ledger_rows = []
    for result in results:
        seed = str(result["seed"])
        for arm_name in LAYER2_GATE_ARMS:
            ledger = result["arms"][arm_name]["ledger"]
            ledger_rows.append(
                [
                    seed,
                    arm_name,
                    str(ledger["stock_residual"]),
                    str(ledger["death_split_residual"]),
                    str(ledger["biological_deaths"]),
                    str(ledger["sos_lysis_deaths"]),
                    str(ledger["toxin_kill_deaths"]),
                    str(ledger["prophage_lytic_deaths"]),
                ]
            )
        chain = result["arms"]["layer3_chain"]["ledger"]
        ledger_rows.append(
            [
                seed,
                "layer3_chain",
                fmt_float(chain["residual"]),
                "n/a",
                fmt_float(chain["mucosal_deaths"]),
                "n/a",
                "n/a",
                "n/a",
            ]
        )
    return ledger_rows


def _append_exposure_notes(lines: list[str], zero_exposure: list[str], invalidating: list[str]) -> None:
    if zero_exposure:
        lines.extend(f"- {item}" for item in zero_exposure)
    else:
        lines.append("- None.")
    lines += ["", "Invalidating measurements:", ""]
    if invalidating:
        lines.extend(f"- {item}" for item in invalidating)
    else:
        lines.append("- None in these runs: every forced/live/chain mechanism gate had nonzero events where exercised, and every final population/death ledger closed.")
    lines.append("")


def summarize(results: list[dict[str, Any]], paths: list[Path]) -> str:
    lines = [
        "# Multiscale post-merge empirical diagnostic ledger",
        "",
        "Date: 2026-12-04.",
        "",
        "This ledger is the validation handoff for the committed lightweight Layer-2/Layer-3 diagnostic harness. The harness executes the shipped dynamics at `bio_dt=60 s`; only observability is compressed into hourly samples. Horizon labels are simulated physical seconds, not rescaled time.",
        "",
        "## Measured",
        "",
        "### Run provenance",
        "",
    ]
    lines.append(
        table(
            ["seed", "commit SHA recorded by binary", "dt s", "physical horizons s", "raw JSON"],
            _provenance_rows(results, paths),
        )
    )
    lines += [
        "",
        "Raw JSON files are reproducible local artifacts under `experiments/multiscale_diagnostics/out/`; this markdown is the committed measured readout.",
        "",
        "### Mechanism exercise and closure gates",
        "",
    ]
    gate_rows, invalidating, zero_exposure = _collect_gate_rows(results)
    lines.append(
        table(
            [
                "seed",
                "arm",
                "ledger reseeds in tracked window",
                "tag-observed reseeded cells",
                "BloomHalted events",
                "biological deaths",
                "audit records",
                "closure failures",
                "final ledger closed",
            ],
            gate_rows,
        )
    )
    lines += [
        "",
        "`tag-observed` is a direct pool-to-patch tag intersection. It can undercount cells that depart and reseed within the same 60 s step; the ledger count is the authoritative event count. The `reference` standalone arms intentionally retain the sparse initial-occupancy/weak-reattachment diagnostic parameterization; zero events there mean the mechanism was not exposed in that arm, not that the implementation is broken. The `forced` standalone arms increase initial occupancy, reattachment, and retention specifically to exercise BloomHalted and reseeding.",
        "",
        "### Reseeding destinations",
        "",
    ]
    lines.append(table(["seed", "arm", "type/destination class/status after step -> cells"], _destination_rows(results)))

    lines += [
        "",
        "### BloomHalted versus Active guard behavior",
        "",
    ]
    lines.append(
        table(
            [
                "seed",
                "arm",
                "bloom_factor",
                "BloomHalted events",
                "first halt h",
                "first measured count/baseline",
                "rounded required ratio",
                "max Active count/baseline",
                "final Active/Bloom/Spatial patches",
                "completed h",
                "termination",
            ],
            _bloom_rows(results),
        )
    )

    lines += [
        "",
        "### Count-thresholded and patch-type occupancy at physical horizons",
        "",
        "Columns `occ>=N` are exact direct patch-count fractions, not Poisson reconstructions. Type occupancy uses the `N>=1` occupied definition.",
        "",
    ]
    lines.extend(_occupancy_section_lines(results))

    lines += [
        "### Crypt/live-patch drift and 24–72 h occupancy saturation",
        "",
        "The saturation metric compares mean exact occupancy in the physically labelled 24–48 h window against the 48–72 h window. The Layer-3 arm disables the one-time luminal purge so this is an unperturbed baseline saturation measurement. `within 5%` is a diagnostic stability criterion, not a biological correctness criterion.",
        "",
    ]
    drift_rows, layer2_rel_changes, chain_rel_changes = _drift_rows(results)
    lines.append(table(["seed", "scope", "measure", "24 h", "48 h", "72 h", "drift/saturation"], drift_rows))

    saturation_readout = (
        "Measured saturation readout: forced standalone Layer-2 occupancy "
        f"{_rel_phrase(layer2_rel_changes)}. In Layer 3, "
        f"occ>=1 {_rel_phrase(chain_rel_changes[1])}; "
        f"occ>=10 {_rel_phrase(chain_rel_changes[10])}; "
        f"occ>=50 {_rel_phrase(chain_rel_changes[50])}."
    )
    lines += [
        "",
        saturation_readout,
        "",
        "### Layer-3 luminal chemistry, growth, and stock partitioning",
        "",
        "`stool cells/g` is the continuous viable-export rate divided by configured stool mass; it is not yet a CFU-plating observation operator. Carbon and acetate are the luminal scalars in the shipped chain implementation, with their existing units and molar-basis caveats.",
        "",
    ]
    lumen_rows, partition_rows = _lumen_and_partition_rows(results)
    lines.append(
        table(
            ["seed", "h", "region", "luminal cells", "lineages", "mean mu /s", "carbon mol/m3", "acetate mol/m3"],
            lumen_rows,
        )
    )
    lines += [
        "",
        "Final stock partition and continuous stool export:",
        "",
        table(
            ["seed", "mucosal patch cells", "mucosal pool cells", "luminal cells", "total stocks", "stool cells/g"],
            partition_rows,
        ),
        "",
        "### Ledger closure and death accounting",
        "",
    ]
    lines.append(
        table(
            ["seed", "arm", "stock residual", "death split residual", "biological/mucosal deaths", "SOS lysis", "toxin kills", "prophage lytic"],
            _ledger_rows(results),
        )
    )

    lines += [
        "",
        "## Inferred, not independently measured",
        "",
        "- The paired forced bloom_factor=2 and bloom_factor=10 arms share the same seed and therefore measure guard sensitivity before their first halt; after the first halt their RNG trajectories are legitimately divergent.",
        "- A positive tag-observed reseed count and ledger closure in these arms support the narrow post-#487/#489/#491 mechanism-operation conclusion, but they do not validate host transit, stool mass, or mixed luminal washout as biology.",
        "- Occupancy stability over 24–72 h is measured only for the declared lightweight diagnostic parameterization and 200-patch-per-region resolution; it is not a campaign-scale claim.",
        "",
        "## Hypotheses / unresolved",
        "",
        "- Whether the Layer-3 occ>=1 near-saturation and low occ>=50 plateau are physically desirable, or artifacts of the current reseeding/loss balance, remains open; standalone Layer-2 did not reach a plateau in this 72 h diagnostic.",
        "- Whether host-transit, stool-mass, or mixed luminal washout changes are justified depends on the measured occupancy, stock-partition, luminal-chemistry, and closure evidence above, not on the prior short diagnostics alone. The carbon/acetate rows are measurements of the shipped scalar implementation and do not by themselves resolve the C6-vs-C1 molar-basis question.",
        "- No AWS Batch campaign is authorized by this ledger.",
        "",
        "## Zero-exposure and invalidating measurements",
        "",
        "Zero-exposure measurements are diagnostic exposure limitations, not proof that the implementation is broken:",
        "",
    ]
    _append_exposure_notes(lines, zero_exposure, invalidating)
    return "\n".join(lines)

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    parser.add_argument("--skip-run", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    binary = binary_path()
    paths = [OUT_DIR / f"multiscale_diagnostics_seed{seed}.json" for seed in args.seeds]
    if not args.skip_run:
        if not binary.exists():
            print(f"missing harness binary: {binary}", file=sys.stderr)
            return 2
        paths = [run_seed(seed) for seed in args.seeds]
    missing = [str(path) for path in paths if not path.exists()]
    if missing:
        print("missing harness outputs: " + ", ".join(missing), file=sys.stderr)
        return 2
    results = load_results(paths)
    ledger = summarize(results, paths)
    LEDGER.write_text(ledger)
    print(f"wrote {LEDGER}")
    invalidating = "None in these runs" not in ledger
    return 3 if invalidating else 0


if __name__ == "__main__":
    raise SystemExit(main())
