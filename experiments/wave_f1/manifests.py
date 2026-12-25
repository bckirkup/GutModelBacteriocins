"""CPU-Spot Batch manifest generation and archival ECR validation for Wave F1."""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _path in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from adv023_physics_canary.physics_pins import validate_locked_physics_pins
from campaign_numerics import validate_campaign_numerics
from gut_ibm_tools.ecr_guard import parse_canonical_ecr_image, verify_archival_ecr_image
from gut_ibm_tools.path_utils import write_text_file

from wave_f1 import (
    BIOSAFETY_SCOPE_BOUNDARIES,
    DEFAULT_BIO_DT_S,
    EXCLUDED_LITERATURE,
    EXCLUDED_POSITIVE_CONTROLS,
    MAX_ARMS_PER_SUB_WAVE,
    MAX_CPU_HOURS_PER_SUB_WAVE,
    SIGNED_WAVE_F0_BIO_DT_POLICY,
    WAVE_F0_BIO_DT_LOCK,
    WAVE_F1_SUB_WAVES,
    WAVE_F1C_SUB_WAVES,
    cpu_hour_ceiling_for_sub_wave,
)
from wave_f1.configs import WaveF1ArmSpec, build_wave_f1_sub_wave, resolve_bio_dt

MANIFEST_SCHEMA_VERSION = "wave_f1_batch_manifest.v2"
CPU_SPOT_QUEUE = "gutibm-cpu-spot"
CPU_SPOT_INSTANCE_TYPE = "c6i.large"
CPU_SPOT_VCPUS = 2
CPU_SPOT_MEMORY_MB = 3500
ESTIMATED_HOURS_PER_24H_ARM = 0.08  # conservative Track D CPU-Spot upper bound

_Q_T_HEAD, _Q_T_TAIL = "3", "139272"
_Q_P_HEAD, _Q_P_TAIL = "1", "9"
_QUARANTINED_T_UNIT_PATTERN = f"{_Q_T_HEAD}\\.{_Q_T_TAIL}e-?0?8"
_QUARANTINED_PROPHAGE_PATTERN = f"{_Q_P_HEAD}\\.{_Q_P_TAIL}e-?0?7"
_QUARANTINED_LITERAL_RE = re.compile(
    f"{_QUARANTINED_T_UNIT_PATTERN}|{_QUARANTINED_PROPHAGE_PATTERN}",
    re.IGNORECASE,
)


def sanitize_for_json(value: Any) -> Any:
    """Recursively replace non-finite floats with None for strict RFC-8259 JSON."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: sanitize_for_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [sanitize_for_json(v) for v in value]
    return value


def dumps_strict_json(payload: Any, *, indent: int = 2) -> str:
    """Serialize payload as strict RFC-8259 JSON (forbidding NaN/Infinity)."""
    return json.dumps(sanitize_for_json(payload), indent=indent, sort_keys=True, allow_nan=False) + "\n"


def assert_no_quarantined_constants(payload_text: str, *, context: str) -> None:
    """Fail closed if any quarantined Track C constant appears in serialized payloads."""
    match = _QUARANTINED_LITERAL_RE.search(payload_text)
    if match is not None:
        raise ValueError(
            f"{context}: detected quarantined constant literal {match.group(0)!r}"
        )


F1C_MEASURED_ANALOG_HOURS_PER_ARM: dict[str, float] = {
    # PR #617 measured means on the identical c6i.large Spot image/queue:
    # HETERO60 20/20 arms, COL-01 kill_null 40/40 arms, COL-04 kill_null 60/60 arms.
    "F1C-CAL-BTUB": 1.0301011528,
    "COL-01": 1.1108754514,
    "COL-04": 0.2346111713,
}


def _estimate_cpu_hours(arms: list[WaveF1ArmSpec]) -> float:
    """Sum per-arm cost, using measured Wave F1 analogues for F1c follow-up arms."""
    if arms and all(arm.sub_wave in WAVE_F1C_SUB_WAVES for arm in arms):
        return round(sum(F1C_MEASURED_ANALOG_HOURS_PER_ARM[str(arm.benchmark_id)] for arm in arms), 3)
    total = sum(
        (60.0 / float(arm.config["bio_dt"]))
        * (float(arm.config["total_time"]) / 86400.0)
        * ESTIMATED_HOURS_PER_24H_ARM
        for arm in arms
    )
    return round(total, 3)


def verify_manifest_ecr_image(
    image: str | None,
    *,
    ecr: Any | None = None,
    skip_aws: bool = False,
) -> dict[str, Any]:
    """Validate ECR image references fail-closed via ``gut_ibm_tools.ecr_guard``."""
    if skip_aws and image is None:
        return {
            "verified": False,
            "mode": "skipped_aws_no_image",
            "image": None,
            "archival_tags": [],
        }
    if not image:
        raise ValueError("Non-dry-run Wave F1 manifest requires a canonical ECR image@sha256 URI")

    if ecr is not None:
        info = verify_archival_ecr_image(ecr, image)
        return {
            "verified": True,
            "mode": "live_ecr_verified",
            "image": info["image"],
            "repository": info["repository"],
            "digest": info["digest"],
            "archival_tags": list(info["archival_tags"]),
        }

    if not skip_aws:
        raise ValueError(
            "Live ECR client is required to verify archival tags when skip_aws=False"
        )

    repository, digest = parse_canonical_ecr_image(image)
    return {
        "verified": False,
        "mode": "offline_canonical_format_only",
        "image": image,
        "repository": repository,
        "digest": digest,
        "archival_tags": [],
    }


def build_sub_wave_manifest(
    sub_wave: str,
    *,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> tuple[dict[str, Any], list[WaveF1ArmSpec]]:
    """Build and fail-closed validate one bounded Wave F1 Batch submission manifest."""
    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    arms = build_wave_f1_sub_wave(
        sub_wave,
        bio_dt_s=override_dt_s,
        wave_f0_signed_bio_dt=None,
    )
    if len(arms) > MAX_ARMS_PER_SUB_WAVE:
        raise ValueError(
            f"Sub-wave {sub_wave} exceeds max ceiling {MAX_ARMS_PER_SUB_WAVE}: got {len(arms)}"
        )
    estimated_cpu_hours = _estimate_cpu_hours(arms)
    cpu_ceiling = cpu_hour_ceiling_for_sub_wave(sub_wave)
    if estimated_cpu_hours > cpu_ceiling:
        raise ValueError(
            f"Sub-wave {sub_wave} estimated_cpu_hours={estimated_cpu_hours} exceeds "
            f"ceiling {cpu_ceiling}"
        )

    ecr_record = verify_manifest_ecr_image(image, ecr=ecr, skip_aws=skip_aws)

    arm_entries: list[dict[str, Any]] = []
    benchmark_counts: dict[str, int] = {}
    for index, arm in enumerate(arms):
        validate_locked_physics_pins(arm.config, physical_regime="vitro")
        validate_campaign_numerics(arm.config, f"Wave F1 {sub_wave} {arm.arm_id}")
        if arm.benchmark_id in EXCLUDED_POSITIVE_CONTROLS:
            raise ValueError(
                f"Excluded positive control {arm.benchmark_id!r} cannot enter Wave F1 manifest"
            )
        serialized = dumps_strict_json(arm.config)
        assert_no_quarantined_constants(serialized, context=arm.arm_id)
        sha256 = hashlib.sha256(serialized.encode("utf-8")).hexdigest()
        rel_path = f"{sub_wave.lower()}/{arm.arm_id}.json"
        benchmark_counts[arm.benchmark_id] = benchmark_counts.get(arm.benchmark_id, 0) + 1
        arm_entries.append(
            {
                "index": index,
                "arm_id": arm.arm_id,
                "benchmark_id": arm.benchmark_id,
                "treatment": arm.treatment,
                "seed": arm.seed,
                "tier": arm.tier,
                "relative_config_path": rel_path,
                "config_sha256": sha256,
                "metadata": dict(arm.metadata),
            }
        )

    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "campaign": "cycle7_wave_f1_track_d",
        "sub_wave": sub_wave,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "total_arms": len(arm_entries),
        "benchmark_arm_counts": benchmark_counts,
        "bio_dt_s": (
            float(arms[0].config["bio_dt"])
            if len({float(arm.config["bio_dt"]) for arm in arms}) == 1
            else None
        ),
        "bio_dt_values_s": sorted({float(arm.config["bio_dt"]) for arm in arms}),
        "bio_dt_policy": arms[0].metadata["bio_dt_policy"] if arms else None,
        "wave_f0_bio_dt_lock": dict(WAVE_F0_BIO_DT_LOCK),
        "pending_wave_f0_lock": pending_lock,
        "compute": {
            "job_queue": CPU_SPOT_QUEUE,
            "instance_type": CPU_SPOT_INSTANCE_TYPE,
            "vcpus": CPU_SPOT_VCPUS,
            "memory_mb": CPU_SPOT_MEMORY_MB,
            "estimated_cpu_hours": estimated_cpu_hours,
            "max_cpu_hours_per_sub_wave": cpu_ceiling,
            "cpu_hour_estimation_method": (
                "wave_f1_pr617_measured_c6i_spot_analog_mean_per_arm"
                if sub_wave in WAVE_F1C_SUB_WAVES
                else "wave_f1_planning_duration_bio_dt_scaling"
            ),
        },
        "ecr_image": ecr_record,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "excluded_controls_and_literature": dict(EXCLUDED_LITERATURE),
        "upstream_git_sha": upstream_git_sha,
        "arms": arm_entries,
    }
    return manifest, arms


def write_wave_f1_manifests(
    output_dir: str | Path,
    *,
    sub_waves: tuple[str, ...] = WAVE_F1_SUB_WAVES,
    bio_dt_s: float = DEFAULT_BIO_DT_S,
    wave_f0_signed_bio_dt: float | None = None,
    image: str | None = None,
    ecr: Any | None = None,
    skip_aws: bool = True,
    upstream_git_sha: str | None = None,
) -> dict[str, Any]:
    """Write per-arm configs and bounded sub-wave Batch manifests to ``output_dir``."""
    base = Path(output_dir)
    index_entries: dict[str, dict[str, Any]] = {}
    total_arms = 0

    prepared: list[tuple[list[WaveF1ArmSpec], dict[str, Any], str, str]] = []
    for sub_wave in sub_waves:
        manifest, arms = build_sub_wave_manifest(
            sub_wave,
            bio_dt_s=bio_dt_s,
            wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
            image=image,
            ecr=ecr,
            skip_aws=skip_aws,
            upstream_git_sha=upstream_git_sha,
        )
        manifest_name = f"manifest_{sub_wave.lower()}.json"
        manifest_text = dumps_strict_json(manifest)
        assert_no_quarantined_constants(manifest_text, context=manifest_name)
        manifest_sha = hashlib.sha256(manifest_text.encode("utf-8")).hexdigest()
        total_arms += manifest["total_arms"]
        index_entries[sub_wave] = {
            "manifest_file": manifest_name,
            "manifest_sha256": manifest_sha,
            "total_arms": manifest["total_arms"],
            "benchmark_arm_counts": manifest["benchmark_arm_counts"],
            "estimated_cpu_hours": manifest["compute"]["estimated_cpu_hours"],
            "max_cpu_hours_per_sub_wave": manifest["compute"]["max_cpu_hours_per_sub_wave"],
            "bio_dt_values_s": manifest["bio_dt_values_s"],
        }
        prepared.append((arms, manifest, manifest_name, manifest_text))

    # Validation of every sub-wave is complete before the first output write:
    # a late governance rejection must not leave newly written manifests behind
    # an unchanged stale index.
    for arms, manifest, manifest_name, manifest_text in prepared:
        for arm, entry in zip(arms, manifest["arms"], strict=True):
            cfg_text = dumps_strict_json(arm.config)
            write_text_file(base / entry["relative_config_path"], cfg_text, allow_external=True)
        write_text_file(base / manifest_name, manifest_text, allow_external=True)

    override_dt_s, pending_lock = resolve_bio_dt(
        bio_dt_s=bio_dt_s,
        wave_f0_signed_bio_dt=wave_f0_signed_bio_dt,
    )
    summary = {
        "schema_version": "wave_f1_manifest_index.v2",
        "bio_dt_s": override_dt_s,
        "bio_dt_policy": "explicit_scalar_override" if override_dt_s is not None else SIGNED_WAVE_F0_BIO_DT_POLICY,
        "wave_f0_bio_dt_lock": dict(WAVE_F0_BIO_DT_LOCK),
        "pending_wave_f0_lock": pending_lock,
        "max_arms_per_sub_wave": MAX_ARMS_PER_SUB_WAVE,
        "max_cpu_hours_per_sub_wave": MAX_CPU_HOURS_PER_SUB_WAVE,
        "total_arms": total_arms,
        "biosafety_scope_boundaries": dict(BIOSAFETY_SCOPE_BOUNDARIES),
        "sub_waves": index_entries,
    }
    write_text_file(
        base / "wave_f1_index.json",
        dumps_strict_json(summary),
        allow_external=True,
    )
    return summary
