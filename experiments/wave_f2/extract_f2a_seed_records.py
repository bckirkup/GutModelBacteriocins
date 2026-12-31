#!/usr/bin/env python3
"""Extract production Wave F2a per-seed reducer records from collected output.h5 artifacts.

Bridges the batch_ops collection layout (``h5/<sub_wave>/<index>.h5``) and the
Wave F2 production manifests into the per-seed JSON contract consumed by
``scripts/generate_patch_table_v2_campaign.py --reduce`` (the Schema v2 lock
reducer).  Every record carries the fail-closed execution-provenance keys the
reducer demands: SPD010 motility pins, closure/conservation diagnostics, the
amended 96 h simulation horizon with the [86, 92] h evaluation gate window, and
the per-seed ``k_micro_per_mm2`` / ``mu_gross_per_s`` evaluation-window point
estimates extracted with the same windowed machinery the SPD010_SURF0
verification campaign used.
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
LOCAL_VERIF_DIR = EXPERIMENTS_DIR / "wave_f2" / "local_verification"
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR), str(LOCAL_VERIF_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import crypt_motility_diagnostic as cryptdiag
from gut_ibm_tools.path_utils import validate_input_path, write_text_file

SIMULATION_HORIZON_H = 96.0
EVALUATION_HORIZON_H = 92.0
TERMINAL_WINDOW_H = 6.0
GATE_WINDOW_H = [EVALUATION_HORIZON_H - TERMINAL_WINDOW_H, EVALUATION_HORIZON_H]

# Keys copied through from the extracted metrics when present; the reducer
# fail-closed validates every one of them.
METRIC_PASSTHROUGH_KEYS: tuple[str, ...] = (
    "k_micro_per_mm2",
    "k_micro_cells",
    "mu_gross_per_s",
    "shed_rate_per_s",
    "b_peak_cells",
    "negative_o2_excursions",
    "oxygen_species_present",
    "oxygen_grid_present",
    "terminal_o2_negative_cells",
    "o2_delivery_infeasible_cumulative",
    "strict_zero_clip_violation",
    "species_table_present",
    "max_clip_to_flux_ratio",
    "termination_cause",
    "termination_time_h",
    "cumulative_immigrations",
    "halt_reason_code",
    "n_in_crypt_max",
    "terminal_window_log_slope_per_h",
)


def load_manifest_arms(manifest_paths: list[str]) -> dict[str, dict[str, Any]]:
    """Index production manifest arms by arm_id with their metadata."""
    arms: dict[str, dict[str, Any]] = {}
    for raw in manifest_paths:
        manifest = json.loads(validate_input_path(Path(raw)).read_text(encoding="utf-8"))
        sub_wave = str(manifest.get("sub_wave"))
        for entry in manifest.get("arms", []):
            arm_id = str(entry["arm_id"])
            meta = dict(entry.get("metadata") or {})
            candidate = {
                "sub_wave": sub_wave,
                "index": int(entry["index"]),
                "block": str(entry.get("block") or meta.get("block") or ""),
                "seed": int(entry.get("seed") if entry.get("seed") is not None else meta.get("seed")),
                "stratum": str(meta.get("stratum", "")),
                "oxygen_regime": str(meta.get("oxygen_regime", "")),
                "supply_mult": float(meta.get("supply_mult", "nan")),
                "relative_config_path": str(entry.get("relative_config_path", "")),
                "metadata": meta,
            }
            existing = arms.get(arm_id)
            if existing is not None:
                # A recovery launch re-runs a failed arm under its original
                # arm_id: same measurement identity (seed/block/stratum/
                # regime/supply), new output. Tolerate exact semantic
                # duplicates with the later manifest winning; anything else
                # is a genuine ambiguity and stays fail-closed.
                identity_keys = ("seed", "block", "stratum", "oxygen_regime", "supply_mult")
                if any(existing[k] != candidate[k] for k in identity_keys):
                    raise ValueError(f"duplicate arm_id across manifests: {arm_id}")
                merged_paths = list(existing.get("config_paths_all") or [existing["relative_config_path"]])
                if candidate["relative_config_path"] not in merged_paths:
                    merged_paths.append(candidate["relative_config_path"])
                candidate["config_paths_all"] = merged_paths
            arms[arm_id] = candidate
    return arms


def load_arm_config(config_root: Path, rel_path: str) -> dict[str, Any]:
    return json.loads(validate_input_path(config_root / rel_path).read_text(encoding="utf-8"))


def load_arm_config_verified(config_root: Path, arm: dict[str, Any]) -> dict[str, Any]:
    """Load the arm config, enforcing config identity for recovery re-runs.

    A recovery launch re-runs a failed arm under its original arm_id. When
    manifests carried that arm more than once, every declared config must be
    the identical experiment; otherwise the arm_id is ambiguous and extraction
    would mislabel run provenance, so this fails closed.
    """
    primary = load_arm_config(config_root, arm["relative_config_path"])
    extra_paths = [
        p for p in (arm.get("config_paths_all") or []) if p != arm["relative_config_path"]
    ]
    canonical = json.dumps(primary, sort_keys=True)
    for rel in extra_paths:
        other = load_arm_config(config_root, rel)
        if json.dumps(other, sort_keys=True) != canonical:
            raise ValueError(
                f"recovery arm {arm.get('arm_id', '?')} declares differing configs "
                f"({arm['relative_config_path']} vs {rel}) — arm_id provenance is ambiguous"
            )
    return primary


def extract_record(
    *,
    h5_path: Path,
    arm: dict[str, Any],
    cfg: dict[str, Any],
) -> dict[str, Any]:
    metrics = cryptdiag.extract_hdf5_metrics_with_crypt(
        h5_path,
        evaluation_horizon_h=EVALUATION_HORIZON_H,
        simulation_horizon_h=SIMULATION_HORIZON_H,
        terminal_window_h=TERMINAL_WINDOW_H,
    )
    record: dict[str, Any] = {
        "seed": int(arm["seed"]),
        "block": str(arm["block"]),
        "stratum": str(arm["stratum"]),
        "oxygen_regime": str(arm["oxygen_regime"]),
        "supply_mult": float(arm["supply_mult"]),
        "arm_id": str(arm.get("arm_id") or ""),
        # SPD010_SURF0 execution provenance is read back out of the actual arm
        # configuration, never assumed: the reducer fail-closed compares these
        # against the locked pins.
        "motility_swim_speed_m_per_s": float(cfg["motility.swim_speed"]),
        "motility_surface_sensing_enabled": bool(cfg["motility.surface_sensing_enabled"]),
        "bio_dt_s": float(cfg["bio_dt"]),
        "gate_window_h": list(GATE_WINDOW_H),
    }
    for key in METRIC_PASSTHROUGH_KEYS:
        if key in metrics:
            record[key] = metrics[key]
    return record


def iter_validated_collection_arms(
    collection: dict[str, Any],
    arms: dict[str, dict[str, Any]],
) -> tuple[list[tuple[str, dict[str, Any], Path]], list[str]]:
    """Validate batch_ops collection rows against production manifests.

    Returns ``(valid, failures)`` where each valid entry is
    ``(arm_id, arm, h5_path)`` with the collection's batch status,
    execution-metadata, scientific-integrity, and artifact-presence gates
    already applied fail-closed.  Shared by the demographic and colicin-kernel
    extraction paths so the closure contract is enforced in exactly one place.
    """
    valid: list[tuple[str, dict[str, Any], Path]] = []
    failures: list[str] = []
    # batch_ops collections carry a flat records list keyed by sub_wave/index;
    # tolerate the older nested sub_waves/rows layout as well.
    flat_records = list(collection.get("records") or [])
    if not flat_records:
        for sub in (collection.get("sub_waves") or {}).values():
            flat_records.extend(sub.get("rows") or [])
    for row in sorted(flat_records, key=lambda r: (str(r.get("sub_wave")), int(r.get("index", 0)))):
        arm_id = str(row.get("arm_id") or "")
        if not arm_id:
            failures.append(f"{row.get('sub_wave')}/{row.get('index')}: missing arm_id")
            continue
        arm = arms.get(arm_id)
        if arm is None:
            failures.append(f"{arm_id}: not present in production manifests")
            continue
        arm = dict(arm)
        arm["arm_id"] = arm_id
        if row.get("batch_status") != "SUCCEEDED":
            failures.append(f"{arm_id}: batch status {row.get('batch_status')}")
            continue
        if row.get("execution_metadata_failures"):
            failures.append(
                f"{arm_id}: collection execution-metadata validation failed: "
                f"{row['execution_metadata_failures']}"
            )
            continue
        integrity_failures = (row.get("scientific_integrity") or {}).get("failures")
        if integrity_failures:
            failures.append(
                f"{arm_id}: collection scientific-integrity validation failed: {integrity_failures}"
            )
            continue
        h5_path = Path(str(row.get("h5_path", "")))
        if not h5_path.is_file():
            failures.append(f"{arm_id}: collected h5 missing at {h5_path}")
            continue
        valid.append((arm_id, arm, h5_path))
    return valid, failures


def finalize_extraction(
    *,
    schema: str,
    rows: list[dict[str, Any]],
    failures: list[str],
    ledger_path: Path,
) -> int:
    """Write the extraction ledger and return the process exit code.

    Shared by the demographic and colicin-kernel extraction paths so the
    ledger contract stays identical across both.
    """
    ledger = {
        "schema": schema,
        "n_written": len(rows),
        "n_failures": len(failures),
        "failures": failures,
        "rows": rows,
    }
    write_text_file(
        ledger_path,
        json.dumps(ledger, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(json.dumps({"written": len(rows), "failures": len(failures)}))
    return 0 if not failures else 1


def build_extraction_parser(description: str, extract_help: str, func: Any) -> argparse.ArgumentParser:
    """Shared CLI shape for the per-seed extraction entrypoints."""
    parser = argparse.ArgumentParser(description=description)
    sub = parser.add_subparsers(dest="command", required=True)
    ex = sub.add_parser("extract", help=extract_help)
    ex.add_argument("--collection", required=True, help="batch_ops collection JSON")
    ex.add_argument("--manifest", action="append", required=True, help="Production sub-wave manifest (repeatable)")
    ex.add_argument("--config-root", required=True, help="Directory containing manifest-relative arm configs")
    ex.add_argument("--output-dir", required=True, help="Directory for per-seed reducer record JSONs")
    ex.add_argument("--ledger", required=True, help="Extraction ledger output path")
    ex.set_defaults(func=func)
    return parser


def cmd_extract(args: argparse.Namespace) -> int:
    collection = json.loads(validate_input_path(Path(args.collection)).read_text(encoding="utf-8"))
    arms = load_manifest_arms(list(args.manifest))
    config_root = Path(args.config_root)
    out_dir = Path(args.output_dir)

    rows: list[dict[str, Any]] = []
    valid_rows, failures = iter_validated_collection_arms(collection, arms)
    for arm_id, arm, h5_path in valid_rows:
        try:
            cfg = load_arm_config_verified(config_root, arm)
            record = extract_record(h5_path=h5_path, arm=arm, cfg=cfg)
            write_text_file(
                out_dir / f"{arm_id}.json",
                json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n",
                allow_external=True,
            )
        except Exception as exc:  # noqa: BLE001 - extraction must report every arm
            failures.append(f"{arm_id}: extraction failed: {exc}")
            continue
        rows.append({"arm_id": arm_id, "seed": record["seed"], "block": record["block"]})

    return finalize_extraction(
        schema="wave_f2a_seed_record_extraction_v1",
        rows=rows,
        failures=failures,
        ledger_path=Path(args.ledger),
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    return build_extraction_parser(
        __doc__,
        "Extract per-seed reducer records from collected h5 artifacts",
        cmd_extract,
    ).parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
