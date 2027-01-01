#!/usr/bin/env python3
"""Coupled Layer-2 -> Layer-3 takeover check for the Wave F2 PatchTableV2 lock gate.

The Schema v2 lock gate requires evidence that the assembled locked table, when
driving the tabulated patch ecology inside a coupled Layer-3 chain, produces zero
supercritical takeover pathologies across >= 10 independent seeds.  This module:

  1. builds the 10-seed chain configs (``build``),
  2. submits them as one bounded AWS CPU-Spot array through the release wrapper
     with the locked table injected via PATCH_TABLE_V2_* (``submit``),
  3. collects per-arm artifacts and extracts the gate records (``collect``).

Design contract (documented for review at the lock gate):

  - host_preset ``human_mri`` with 20 patches/region, mirroring the ADV-014
    CPU-feasible regional biopsy panel;
  - colicin-enabled ColE2 producer + sensitive founder ecology with the
    post-Wave-F1 ``t_unit_patch_mol_m3`` injection, matching the coupled
    ecological contract the locked table is built to serve;
  - 96 h horizon at the signed Wave F0 ``bio_dt = 60 s``;
  - ``lumen_log10_cfu_ml`` is the max-over-time log10 of total chain lumen
    cells per ml (human_mri total lumen volume 0.561 L);
  - ``mucosa_frac_of_1e8`` is the max-over-time total mucosal cells / 1e8;
  - ``supercritical_takeover`` is true when either pre-registered ceiling is
    tripped (the gate re-derives the flag from the metrics regardless).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(REPO_ROOT), str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import validate_input_path, write_text_file
from wave_f1.collect_cpu_spot import (
    describe_jobs,
    list_array_children,
    parse_s3_uri,
    s3_exists,
)
from wave_f1.submit_cpu_spot import (
    assert_s3_prefix_empty,
    base_job_definition_checks,
    put_text,
    sanitize_job_fragment,
)
from wave_f1.submit_cpu_spot import validate_cpu_queue as validate_cpu_queue_base

from wave_f2.configs import TUnitPatchInjection, load_post_wave_f1_t_unit_patch

SCHEMA_VERSION = "wave_f2_coupled_takeover_v1"
QUEUE = "gutibm-cpu-spot"
REGION = "us-east-1"
INPUT_BUCKET = "gutibm-inputs-994254241749"
OUTPUT_BUCKET = "gutibm-outputs-994254241749"
EXPECTED_INSTANCE_TYPES = ["c6i.large"]
EXPECTED_VCPUS = 2
EXPECTED_MEMORY_MB = 3500
EXPECTED_TIMEOUT_S = 3600
ARCHIVAL_DIGEST = "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
CANONICAL_IMAGE_RE_DIGEST_LEN = 64

TAKEOVER_SEEDS: tuple[int, ...] = tuple(range(20264001, 20264011))
TAKEOVER_HORIZON_S = 345600.0  # 96 h, matching the calibration horizon
N_REGIONS = 3
N_PATCHES_PER_REGION = 20
N_PATCHES_TOTAL = N_REGIONS * N_PATCHES_PER_REGION
PATCH_LATERAL_M = 60.0e-6
PATCH_DEPTH_M = 150.0e-6
HUMAN_MRI_TOTAL_LUMEN_VOLUME_L = 0.203 + 0.198 + 0.160
# Adult human MRI regional mucosal surface areas (src/layer3/chain.cpp:73-74): 0.300 m^2
HUMAN_MRI_TOTAL_MUCOSAL_AREA_M2 = 0.087 + 0.098 + 0.115
# Locked human E. coli sparse microcolony occupancy fraction (PatchTableV2 contract)
F_ECOLI_DEFAULT_HUMAN = 0.003
SIMULATED_BIOPSY_AREA_M2 = N_PATCHES_TOTAL * (PATCH_LATERAL_M * PATCH_LATERAL_M)
# Focal biopsy -> whole-colon upscaling factor (f_ecoli * A_colon / A_sim = 4166.6667)
WHOLE_COLON_MUCOSA_UPSCALE_FACTOR = (
    F_ECOLI_DEFAULT_HUMAN * HUMAN_MRI_TOTAL_MUCOSAL_AREA_M2 / SIMULATED_BIOPSY_AREA_M2
)
MUCOSA_WHOLE_COLON_REF_CELLS = 1.0e8
LUMEN_LOG10_CEILING = 7.5
MUCOSA_FRAC_CEILING = 0.05
# Explicit non-collapse lower bounds (ADV-048) paired with MUCOSA_FRAC_CEILING:
#   - whole-colon upscaled terminal mucosal population >= 1.0e5 cells (1e-3 of 1e8; 2% of ceiling)
#   - raw focal 60-patch terminal census >= 100 cells (~463 cells/mm^2)
MUCOSA_FRAC_FLOOR = 1.0e-3
FOCAL_MUCOSA_CELLS_FLOOR = 100.0


def build_takeover_config(
    *,
    seed: int,
    bio_dt_s: float,
    t_unit_injection: TUnitPatchInjection,
    patch_table_v2_path: str = "data/patch_table_v2_locked.json",
) -> dict[str, Any]:
    """Build one coupled Layer-3 chain takeover-check config."""
    arm_id = f"f2a_coupled_takeover_seed{seed}"
    summary_steps = max(1, round(3600.0 / bio_dt_s))
    cfg: dict[str, Any] = {
        "_arm_id": arm_id,
        "seed": int(seed),
        "bio_dt": float(bio_dt_s),
        "total_time": TAKEOVER_HORIZON_S,
        "gpu_enabled": False,
        "closure.enforce_reaction_clip": True,
        "metabolism.yield_carbon": 3.18,
        "metabolism.acid_inhibition_enabled": False,
        "metabolism.acid_inhibition_Ki": 2.0,
        "initial_strains": [
            {"type": 1, "name": "ColE2_producer", "count": 10, "plasmids": ["ColE2"]},
            {"type": 2, "name": "sensitive", "count": 10, "plasmids": []},
        ],
        "layer2": {
            "enabled": False,
            "patch_lateral_m": PATCH_LATERAL_M,
            "patch_depth_m": PATCH_DEPTH_M,
            "use_dualzone_150um_stratum": True,
            "inner_penetration": 0.40,
            "outer_retention": 0.50,
            "initial_patch_fraction": 1.0,
            "initial_founder_cells": 20,
            "initial_pool_cells": 120,
            "contraction_rate_per_min": 0.5,
            "agent_loss_fraction": 0.2,
            "transit_half_life_s": 7200.0,
            "reattach_prob_per_transit": 0.5,
            "establish_prob_single": 0.05,
            "bloom_factor": 100.0,
            "bloom_sustain_s": 3600.0,
            "invalid_patch_fraction_stop": 1.0,
            "live_physics_mode": "inherit",
            "live_oxygen_preset": "tissue_robin_healthy_dtn",
        },
        "layer3": {
            "enabled": True,
            "host_preset": "human_mri",
            "n_patches_per_region": N_PATCHES_PER_REGION,
            "f_edge": 0.2,
            "reattach_p0": 5.0e-4,
            "lumen_seed_cells": 0.0,
            "purge_at_s": -1.0,
            "use_patch_table_v2": True,
            "patch_table_v2_path": patch_table_v2_path,
            "allow_reference_patch_table_v2": False,
            "colicin_enabled": True,
            "ligand_b12_mol_m3": 1.0e-9,
            "t_unit_patch_mol_m3": float(t_unit_injection.value_mol_m3),
            "t_unit_recalibration_status": t_unit_injection.schema_v2_status,
            "use_dualzone_150um_stratum": True,
            "summary_interval_steps": summary_steps,
            "timeseries_file": f"out/{arm_id}_ts.csv",
            "provenance_file": f"out/{arm_id}_prov.json",
            "checkpoint_final": False,
        },
    }
    return cfg


def build_manifest(
    *,
    bio_dt_s: float,
    t_unit_injection: TUnitPatchInjection,
    seeds: tuple[int, ...] = TAKEOVER_SEEDS,
    upstream_git_sha: str,
) -> tuple[dict[str, Any], list[tuple[dict[str, Any], str, str]]]:
    """Build the takeover batch manifest plus (config, payload, payload_sha) rows."""
    if len(seeds) < 10 or len(set(seeds)) != len(seeds):
        raise ValueError(f"coupled takeover check requires >= 10 unique seeds, got {len(seeds)}")
    rows: list[tuple[dict[str, Any], str, str]] = []
    arm_entries: list[dict[str, Any]] = []
    for index, seed in enumerate(seeds):
        cfg = build_takeover_config(
            seed=seed, bio_dt_s=bio_dt_s, t_unit_injection=t_unit_injection
        )
        arm_id = f"f2a_coupled_takeover_seed{seed}"
        submitted = dict(cfg)
        submitted["gpu_enabled"] = False
        payload = json.dumps(submitted, indent=1, sort_keys=True, allow_nan=False) + "\n"
        payload_sha = hashlib.sha256(payload.encode()).hexdigest()
        cfg_sha = hashlib.sha256(
            json.dumps(cfg, sort_keys=True, allow_nan=False).encode()
        ).hexdigest()
        rows.append((cfg, payload, payload_sha))
        arm_entries.append({
            "index": index,
            "arm_id": arm_id,
            "seed": int(seed),
            "relative_config_path": f"coupled_takeover/{arm_id}.json",
            "config_sha256": cfg_sha,
        })
    manifest = {
        "schema": SCHEMA_VERSION,
        "batch_id": "F2a_coupled_takeover",
        "arm_count": len(arm_entries),
        "bio_dt_s": float(bio_dt_s),
        "horizon_s": TAKEOVER_HORIZON_S,
        "upstream_git_sha": upstream_git_sha,
        "host_preset": "human_mri",
        "n_patches_per_region": N_PATCHES_PER_REGION,
        "t_unit_patch_mol_m3": float(t_unit_injection.value_mol_m3),
        "t_unit_source_sha256": t_unit_injection.source_sha256,
        "arms": arm_entries,
    }
    return manifest, rows


def cmd_build(args: argparse.Namespace) -> int:
    inj = load_post_wave_f1_t_unit_patch(args.t_unit_patch_json)
    manifest, rows = build_manifest(
        bio_dt_s=args.bio_dt_s,
        t_unit_injection=inj,
        upstream_git_sha=args.upstream_git_sha,
    )
    out = Path(args.output_dir)
    for (cfg, _payload, _sha), entry in zip(rows, manifest["arms"], strict=True):
        write_text_file(
            out / entry["relative_config_path"],
            json.dumps(cfg, indent=1, sort_keys=True, allow_nan=False) + "\n",
            allow_external=True,
        )
    write_text_file(
        out / "manifest_coupled_takeover.json",
        json.dumps(manifest, indent=1, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(json.dumps({"arms": manifest["arm_count"], "output_dir": str(out)}))
    return 0


def _validate_job_definition(batch: Any, job_definition: str, image: str) -> dict[str, Any]:
    definitions = batch.describe_job_definitions(jobDefinitions=[job_definition]).get("jobDefinitions", [])
    if len(definitions) != 1:
        raise RuntimeError(f"job definition {job_definition} did not resolve exactly once")
    definition = definitions[0]
    _container, problems = base_job_definition_checks(definition, image, EXPECTED_VCPUS, EXPECTED_MEMORY_MB)
    timeout = int(definition.get("timeout", {}).get("attemptDurationSeconds", 0))
    if timeout < EXPECTED_TIMEOUT_S:
        problems.append(f"timeout={timeout}")
    if problems:
        raise ValueError(f"unsafe job definition {job_definition}: {', '.join(problems)}")
    return {
        "job_definition_arn": definition["jobDefinitionArn"],
        "job_definition_name": definition["jobDefinitionName"],
        "revision": definition["revision"],
    }


def cmd_submit(args: argparse.Namespace) -> int:
    import boto3

    batch = boto3.client("batch", region_name=REGION)
    s3 = boto3.client("s3", region_name=REGION)

    if args.candidate_image.split("@", 1)[-1] == ARCHIVAL_DIGEST:
        raise ValueError("takeover check may never run on the immutable archival digest")
    validate_cpu_queue_base(
        batch, queue_name=QUEUE, expected_instance_types=EXPECTED_INSTANCE_TYPES,
        label="coupled-takeover",
    )
    _validate_job_definition(batch, args.job_definition, args.candidate_image)

    manifest = json.loads(validate_input_path(Path(args.manifest)).read_text(encoding="utf-8"))
    if manifest.get("schema") != SCHEMA_VERSION:
        raise ValueError(f"unsupported manifest schema {manifest.get('schema')!r}")
    config_root = Path(args.config_root)
    launch_id = args.launch_id or datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")

    root = f"cycle8/wave_f2_coupled_takeover/{args.execution_sha[:8]}/{launch_id}"
    input_prefix = f"s3://{INPUT_BUCKET}/{root}/inputs"
    output_prefix = f"s3://{OUTPUT_BUCKET}/{root}/outputs"
    if not args.dry_run:
        assert_s3_prefix_empty(s3, input_prefix, "takeover input prefix")
        assert_s3_prefix_empty(s3, output_prefix, "takeover output prefix")

    input_hashes: dict[str, str] = {}
    for position, entry in enumerate(manifest["arms"]):
        cfg_path = validate_input_path(config_root / str(entry["relative_config_path"]))
        cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
        submitted = dict(cfg)
        submitted["gpu_enabled"] = False
        payload = json.dumps(submitted, indent=1, sort_keys=True, allow_nan=False) + "\n"
        input_hashes[str(position)] = hashlib.sha256(payload.encode()).hexdigest()
        if not args.dry_run:
            put_text(s3, f"{input_prefix}/{position}/input.json", payload)

    environment = [
        {"name": "INPUT_S3_PREFIX", "value": input_prefix},
        {"name": "OUTPUT_S3_PREFIX", "value": output_prefix},
        {"name": "MPI_RANKS", "value": "1"},
        {"name": "OMP_NUM_THREADS", "value": "1"},
        {"name": "REQUIRE_GPU", "value": "0"},
        {"name": "BATCH_JOB_QUEUE", "value": QUEUE},
        {"name": "BATCH_JOB_DEFINITION", "value": args.job_definition},
        {"name": "GUTIBM_IMAGE_DIGEST", "value": args.candidate_image.split("@", 1)[-1]},
        {"name": "GUTIBM_EXECUTION_SHA", "value": args.execution_sha},
        {"name": "PATCH_TABLE_V2_S3_URI", "value": args.patch_table_v2_s3_uri},
        {"name": "PATCH_TABLE_V2_SHA256", "value": args.patch_table_v2_sha256},
    ]
    job_name = f"f2takeover-{sanitize_job_fragment(launch_id)}"[:128]
    record: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "batch_id": manifest["batch_id"],
        "array_size": len(manifest["arms"]),
        "arm_ids": [a["arm_id"] for a in manifest["arms"]],
        "seeds": [a["seed"] for a in manifest["arms"]],
        "job_name": job_name,
        "job_queue": QUEUE,
        "job_definition": args.job_definition,
        "execution_sha": args.execution_sha,
        "input_prefix": input_prefix,
        "output_prefix": output_prefix,
        "input_sha256": input_hashes,
        "patch_table_v2": {"s3_uri": args.patch_table_v2_s3_uri, "sha256": args.patch_table_v2_sha256},
        "submitted": not args.dry_run,
        "dry_run": bool(args.dry_run),
    }
    if not args.dry_run:
        response = batch.submit_job(
            jobName=job_name,
            jobQueue=QUEUE,
            jobDefinition=args.job_definition,
            arrayProperties={"size": len(manifest["arms"])},
            containerOverrides={"environment": environment},
            retryStrategy={"attempts": 3},
        )
        record["parent_job_id"] = response["jobId"]
        record["submitted_at_epoch"] = int(time.time())
    write_text_file(
        Path(args.record),
        json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(json.dumps({"job_name": job_name, "parent_job_id": record.get("parent_job_id"), "arms": record["array_size"]}))
    return 0


def _download_s3(s3: Any, uri: str, dest: Path) -> bool:
    bucket, key = parse_s3_uri(uri)
    try:
        exists, _head = s3_exists(s3, uri)
    except Exception:  # noqa: BLE001
        exists = False
    if not exists:
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    s3.download_file(bucket, key, str(dest))
    return True


def compute_mucosa_area_upscale_factor(
    *,
    n_patches_total: int = N_PATCHES_TOTAL,
    patch_lateral_m: float = PATCH_LATERAL_M,
    host_mucosal_area_m2: float = HUMAN_MRI_TOTAL_MUCOSAL_AREA_M2,
    f_ecoli: float = F_ECOLI_DEFAULT_HUMAN,
) -> float:
    """Return ``f_ecoli * A_colon / A_sim`` mapping focal patch cells to whole-colon scale."""
    if n_patches_total <= 0:
        raise ValueError(f"n_patches_total must be > 0, got {n_patches_total}")
    if not math.isfinite(patch_lateral_m) or patch_lateral_m <= 0.0:
        raise ValueError(f"patch_lateral_m must be finite and > 0, got {patch_lateral_m!r}")
    if not math.isfinite(host_mucosal_area_m2) or host_mucosal_area_m2 <= 0.0:
        raise ValueError(
            f"host_mucosal_area_m2 must be finite and > 0, got {host_mucosal_area_m2!r}"
        )
    if not math.isfinite(f_ecoli) or f_ecoli <= 0.0 or f_ecoli > 1.0:
        raise ValueError(f"f_ecoli must lie in (0, 1], got {f_ecoli!r}")
    sim_area_m2 = float(n_patches_total) * (float(patch_lateral_m) ** 2)
    return float(f_ecoli) * float(host_mucosal_area_m2) / sim_area_m2


def _step_sort_key(step_label: str) -> tuple[int, float, str]:
    try:
        return (0, float(step_label), step_label)
    except ValueError:
        return (1, 0.0, step_label)


def _aggregate_chain_steps(rows: list[dict[str, str]]) -> dict[str, dict[str, float]]:
    """Aggregate per-(step, region) chain timeseries rows to whole-chain totals per step."""
    by_step: dict[str, dict[str, float]] = {}
    for row in rows:
        step = str(row.get("step", ""))
        acc = by_step.setdefault(step, {"lumen": 0.0, "mucosa": 0.0, "finite_mucosa_rows": 0.0})
        lumen_cells = float(row.get("lumen_cells", "nan") or "nan")
        mucosa_inner = float(row.get("mucosa_inner_cells", "nan") or "nan")
        mucosa_outer = float(row.get("mucosa_outer_cells", "nan") or "nan")
        if math.isfinite(lumen_cells):
            acc["lumen"] += lumen_cells
        if math.isfinite(mucosa_inner) and math.isfinite(mucosa_outer):
            acc["mucosa"] += mucosa_inner + mucosa_outer
            acc["finite_mucosa_rows"] += 1.0
    return by_step


def extract_takeover_metrics(
    ts_csv: Path,
    *,
    n_patches_total: int = N_PATCHES_TOTAL,
    patch_lateral_m: float = PATCH_LATERAL_M,
    host_mucosal_area_m2: float = HUMAN_MRI_TOTAL_MUCOSAL_AREA_M2,
    f_ecoli: float = F_ECOLI_DEFAULT_HUMAN,
) -> dict[str, Any]:
    """Extract lumen density and area-upscaled whole-colon mucosal metrics from a chain timeseries.

    ``ColonicChain::region_phenotype_census()`` (``src/layer3/chain.cpp:2159-2162``)
    writes raw unscaled focal patch counts across the simulated biopsy panel
    (``60`` patches x ``60 um x 60 um = 0.216 mm^2``).  ``mucosa_frac_of_1e8``
    applies the ``PatchTableV2`` sparse-microcolony area upscaling factor
    ``f_ecoli * A_colon / A_sim`` before dividing by ``1.0e8`` (ADV-048).
    """
    with ts_csv.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"{ts_csv}: empty chain timeseries")
    upscale_factor = compute_mucosa_area_upscale_factor(
        n_patches_total=n_patches_total,
        patch_lateral_m=patch_lateral_m,
        host_mucosal_area_m2=host_mucosal_area_m2,
        f_ecoli=f_ecoli,
    )
    by_step = _aggregate_chain_steps(rows)
    lumen_volume_ml = HUMAN_MRI_TOTAL_LUMEN_VOLUME_L * 1000.0
    ordered_steps = sorted(by_step.keys(), key=_step_sort_key)
    lumen_logs = [
        math.log10(by_step[s]["lumen"] / lumen_volume_ml)
        for s in ordered_steps
        if by_step[s]["lumen"] > 0.0
    ]
    mucosa_series = [
        by_step[s]["mucosa"]
        for s in ordered_steps
        if by_step[s]["finite_mucosa_rows"] > 0.0
    ]
    if not mucosa_series:
        raise ValueError(f"{ts_csv}: no finite mucosal census rows")

    max_raw = max(mucosa_series)
    min_raw = min(mucosa_series)
    term_raw = mucosa_series[-1]
    upscaled_max = max_raw * upscale_factor
    return {
        "lumen_log10_cfu_ml": max(lumen_logs, default=0.0),
        "mucosa_frac_of_1e8": upscaled_max / MUCOSA_WHOLE_COLON_REF_CELLS,
        "terminal_mucosa_frac_of_1e8": (term_raw * upscale_factor) / MUCOSA_WHOLE_COLON_REF_CELLS,
        "min_mucosa_frac_of_1e8": (min_raw * upscale_factor) / MUCOSA_WHOLE_COLON_REF_CELLS,
        "raw_focal_mucosa_cells_max": max_raw,
        "raw_focal_mucosa_cells_min": min_raw,
        "terminal_raw_focal_mucosa_cells": term_raw,
        "raw_focal_mucosa_frac_of_1e8": max_raw / MUCOSA_WHOLE_COLON_REF_CELLS,
        "upscaled_whole_colon_mucosa_cells_max": upscaled_max,
        "mucosa_area_upscale_factor": upscale_factor,
        "n_timeseries_rows": len(rows),
    }


def evaluate_takeover_record(
    metrics: dict[str, Any],
    *,
    lumen_ceiling: float = LUMEN_LOG10_CEILING,
    mucosa_ceiling: float = MUCOSA_FRAC_CEILING,
    mucosa_floor: float = MUCOSA_FRAC_FLOOR,
    focal_cells_floor: float = FOCAL_MUCOSA_CELLS_FLOOR,
) -> dict[str, Any]:
    """Evaluate both supercritical takeover ceiling and mucosal non-collapse floor."""
    reasons: list[str] = []
    lumen_val = float(metrics.get("lumen_log10_cfu_ml", float("nan")))
    mucosa_max = float(metrics.get("mucosa_frac_of_1e8", float("nan")))
    mucosa_term = float(
        metrics.get("terminal_mucosa_frac_of_1e8", metrics.get("mucosa_frac_of_1e8", float("nan")))
    )
    raw_focal_term = metrics.get("terminal_raw_focal_mucosa_cells")

    takeover = False
    if not math.isfinite(lumen_val) or lumen_val >= lumen_ceiling:
        takeover = True
        reasons.append(f"lumen_log10_cfu_ml={lumen_val!r} >= ceiling {lumen_ceiling}")
    if not math.isfinite(mucosa_max) or mucosa_max > mucosa_ceiling:
        takeover = True
        reasons.append(f"mucosa_frac_of_1e8={mucosa_max!r} > ceiling {mucosa_ceiling}")

    collapse = False
    if not math.isfinite(mucosa_term) or mucosa_term < mucosa_floor:
        collapse = True
        reasons.append(
            f"terminal_mucosa_frac_of_1e8={mucosa_term!r} < non-collapse floor {mucosa_floor}"
        )
    if raw_focal_term is not None:
        focal_val = float(raw_focal_term)
        if not math.isfinite(focal_val) or focal_val < focal_cells_floor:
            collapse = True
            reasons.append(
                f"terminal_raw_focal_mucosa_cells={focal_val!r} < floor {focal_cells_floor}"
            )

    return {
        "supercritical_takeover": bool(takeover),
        "mucosal_collapse": bool(collapse),
        "passed": (not takeover) and (not collapse),
        "gate_reasons": reasons,
    }


def _validate_patch_table_sha256(raw: Any) -> str:
    if not isinstance(raw, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", raw.strip()):
        raise ValueError(
            f"launch record carries missing or invalid patch_table_v2.sha256: {raw!r}"
        )
    return raw.strip().lower()


def cmd_collect(args: argparse.Namespace) -> int:
    import boto3

    batch = boto3.client("batch", region_name=REGION)
    s3 = boto3.client("s3", region_name=REGION)
    record = json.loads(validate_input_path(Path(args.record)).read_text(encoding="utf-8"))
    parent = str(record.get("parent_job_id", ""))
    if not parent:
        raise ValueError("launch record carries no parent_job_id (dry-run?)")
    pt_block = record.get("patch_table_v2")
    executed_table_sha = _validate_patch_table_sha256(
        pt_block.get("sha256") if isinstance(pt_block, dict) else None
    )
    executed_table_s3_uri = pt_block.get("s3_uri") if isinstance(pt_block, dict) else None

    ids = list_array_children(batch, parent)
    described = describe_jobs(batch, ids)

    out_root = Path(args.output_dir)
    records: list[dict[str, Any]] = []
    failures: list[str] = []
    for index, arm_id in enumerate(record["arm_ids"]):
        seed = int(record["seeds"][index])
        job_id = f"{parent}:{index}"
        job = described.get(job_id, {"status": "MISSING"})
        status = str(job.get("status"))
        if status != "SUCCEEDED":
            failures.append(f"{arm_id}: batch status {status}")
            continue
        # Layer-2/3 artifact contract layout: the final layer2 manifest is written
        # only on success and carries the attempt holding the complete artifact set.
        stem_base = f"{record['output_prefix']}/{index}/output"
        manifest_local = out_root / arm_id / "output.layer2_manifest.json"
        if not _download_s3(s3, f"{stem_base}.layer2_manifest.json", manifest_local):
            failures.append(f"{arm_id}: missing final layer2 manifest at {stem_base}.layer2_manifest.json")
            continue
        try:
            attempt = int(json.loads(manifest_local.read_text(encoding="utf-8"))["attempt"])
        except (ValueError, KeyError, json.JSONDecodeError) as exc:
            failures.append(f"{arm_id}: unreadable layer2 manifest attempt: {exc}")
            continue
        stem = f"{stem_base}.layer2/attempt_{attempt}/{arm_id}_ts.csv"
        local = out_root / arm_id / "timeseries.csv"
        if not _download_s3(s3, stem, local):
            failures.append(f"{arm_id}: missing timeseries at {stem}")
            continue
        try:
            metrics = extract_takeover_metrics(local)
        except ValueError as exc:
            failures.append(f"{arm_id}: {exc}")
            continue
        gate_eval = evaluate_takeover_record(metrics)
        if gate_eval["supercritical_takeover"]:
            failures.append(f"{arm_id}: supercritical takeover ({'; '.join(gate_eval['gate_reasons'])})")
        if gate_eval["mucosal_collapse"]:
            failures.append(f"{arm_id}: mucosal collapse ({'; '.join(gate_eval['gate_reasons'])})")
        records.append({
            "seed": seed,
            "arm_id": arm_id,
            "patch_table_sha256": executed_table_sha,
            "supercritical_takeover": gate_eval["supercritical_takeover"],
            "mucosal_collapse": gate_eval["mucosal_collapse"],
            **metrics,
        })

    n_takeovers = sum(1 for r in records if r["supercritical_takeover"])
    n_collapses = sum(1 for r in records if r["mucosal_collapse"])
    ledger = {
        "schema": f"{SCHEMA_VERSION}_collection",
        "collected_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "parent_job_id": parent,
        "execution_sha": record.get("execution_sha"),
        "patch_table_sha256": executed_table_sha,
        "patch_table_v2": {
            "s3_uri": executed_table_s3_uri,
            "sha256": executed_table_sha,
        },
        "n_succeeded": len(records),
        "n_failures": len(failures),
        "n_supercritical_takeovers": n_takeovers,
        "n_mucosal_collapses": n_collapses,
        "failures": failures,
        "ceilings": {
            "lumen_log10_cfu_ml": LUMEN_LOG10_CEILING,
            "mucosa_frac_of_1e8": MUCOSA_FRAC_CEILING,
        },
        "floors": {
            "mucosa_frac_of_1e8": MUCOSA_FRAC_FLOOR,
            "focal_mucosa_cells": FOCAL_MUCOSA_CELLS_FLOOR,
        },
        "mucosa_area_upscale_factor": WHOLE_COLON_MUCOSA_UPSCALE_FACTOR,
        "records": records,
        "overall_pass": (
            len(failures) == 0
            and len(records) >= 10
            and n_takeovers == 0
            and n_collapses == 0
        ),
    }
    write_text_file(
        Path(args.ledger),
        json.dumps(ledger, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    write_text_file(
        Path(args.takeover_json),
        json.dumps(records, indent=2, sort_keys=True, allow_nan=False) + "\n",
        allow_external=True,
    )
    print(
        json.dumps(
            {
                "succeeded": len(records),
                "failures": len(failures),
                "takeovers": n_takeovers,
                "mucosal_collapses": n_collapses,
                "patch_table_sha256": executed_table_sha,
            }
        )
    )
    return 0


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    b = sub.add_parser("build", help="Build the 10-seed coupled takeover configs + manifest")
    b.add_argument("--output-dir", required=True)
    b.add_argument("--bio-dt-s", type=float, default=60.0)
    b.add_argument("--t-unit-patch-json", required=True)
    b.add_argument("--upstream-git-sha", required=True)
    b.set_defaults(func=cmd_build)

    s = sub.add_parser("submit", help="Submit the takeover array to AWS CPU-Spot")
    s.add_argument("--manifest", required=True)
    s.add_argument("--config-root", required=True)
    s.add_argument("--job-definition", required=True)
    s.add_argument("--candidate-image", required=True)
    s.add_argument("--execution-sha", required=True)
    s.add_argument("--patch-table-v2-s3-uri", required=True)
    s.add_argument("--patch-table-v2-sha256", required=True)
    s.add_argument("--launch-id", default=None)
    s.add_argument("--record", required=True)
    s.add_argument("--dry-run", action="store_true")
    s.set_defaults(func=cmd_submit)

    c = sub.add_parser("collect", help="Collect takeover artifacts and extract gate records")
    c.add_argument("--record", required=True)
    c.add_argument("--output-dir", required=True)
    c.add_argument("--ledger", required=True)
    c.add_argument("--takeover-json", required=True)
    c.set_defaults(func=cmd_collect)

    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
