"""Wave F0 return-bundle assembly, ECR provenance checks, and SHA-256 manifest builder.

Generates the Phase-0B stop-gate artifacts specified in
docs/stage0/WAVE_F0_VERIFICATION_PROTOCOL.md §2 and §4:
1. WAVE_F0_VERIFICATION_REPORT.md
2. wave_f0_summary.csv
3. wave_f0_sha256_manifest.txt

Reuses python/gut_ibm_tools/ecr_guard.py for all production archival image checks.
Never fabricates passing results: any missing or failed gate renders FAIL/PENDING.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from gut_ibm_tools.ecr_guard import verify_archival_ecr_image
from gut_ibm_tools.path_utils import write_text_file

from wave_f0 import WAVE_F0_GATES

REQUIRED_MUTABILITY_MODE = "MUTABLE_WITH_EXCLUSION"
REQUIRED_EXCLUSION_FILTERS: frozenset[tuple[str, str]] = frozenset(
    {("WILDCARD", "campaign-*"), ("WILDCARD", "release-*")}
)
OCI_REVISION_LABEL = "org.opencontainers.image.revision"


@dataclass(frozen=True)
class ProvenanceEvidence:
    """Verified Phase-0B image, ECR mutability, and PR provenance metadata."""

    full_sha: str
    production_image: str
    production_archival_tag: str
    production_oci_revision: str
    gputest_image: str
    gputest_tag: str
    gputest_oci_revision: str
    ecr_mutability_readout: dict[str, Any]
    ecr_guard_dry_run: dict[str, Any]
    merged_pr_urls: dict[str, str]


def verify_ecr_mutability_readout(readout: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed validation of `aws ecr describe-repositories` mutability readout."""
    mutability = readout.get("mutability") or readout.get("imageTagMutability")
    if mutability != REQUIRED_MUTABILITY_MODE:
        raise ValueError(
            f"ECR imageTagMutability must be {REQUIRED_MUTABILITY_MODE!r}, got {mutability!r}"
        )
    raw_filters = readout.get("filters") or readout.get("imageTagMutabilityExclusionFilters") or []
    actual = {
        (item.get("filterType"), item.get("filter"))
        for item in raw_filters
        if isinstance(item, dict)
    }
    missing = sorted(REQUIRED_EXCLUSION_FILTERS - actual)
    if missing:
        raise ValueError(f"ECR mutability exclusion filters missing: {missing}")
    return {
        "mutability": mutability,
        "filters": [
            {"filterType": ft, "filter": flt} for ft, flt in sorted(actual)
        ],
        "verified": True,
    }


def verify_paired_image_provenance(
    *,
    full_sha: str,
    production_oci_revision: str,
    gputest_oci_revision: str,
) -> None:
    """Verify both paired same-SHA images carry identical org.opencontainers.image.revision."""
    if not full_sha or len(full_sha) < 7:
        raise ValueError(f"Invalid full_sha: {full_sha!r}")
    if production_oci_revision != full_sha:
        raise ValueError(
            f"Production image {OCI_REVISION_LABEL}={production_oci_revision!r} != {full_sha!r}"
        )
    if gputest_oci_revision != full_sha:
        raise ValueError(
            f"GPU-test image {OCI_REVISION_LABEL}={gputest_oci_revision!r} != {full_sha!r}"
        )


def run_ecr_guard_dry_run_checks(
    ecr: Any,
    *,
    production_image: str,
    gputest_image: str,
    mutable_cuda_ref: str,
    untagged_image: str,
) -> dict[str, Any]:
    """Verify production archival digest passes and mutable/gputest/untagged refs fail closed."""
    accepted = verify_archival_ecr_image(ecr, production_image)
    rejections: dict[str, str] = {}
    for label, candidate in (
        ("mutable_cuda", mutable_cuda_ref),
        ("gputest_image", gputest_image),
        ("untagged_digest", untagged_image),
    ):
        try:
            verify_archival_ecr_image(ecr, candidate)
        except (TypeError, ValueError) as exc:
            rejections[label] = str(exc)
        else:
            raise ValueError(
                f"ECR guard dry-run unexpectedly accepted {label} ({candidate!r})"
            )
    return {
        "accepted_production": accepted,
        "rejected_candidates": rejections,
    }


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _gate_status_label(result: dict[str, Any] | None) -> str:
    if result is None:
        return "PENDING"
    return "PASS" if bool(result.get("passed")) else "FAIL"


def _gate_key_metric(gate: str, result: dict[str, Any] | None) -> str:
    if result is None:
        return "not_executed"
    if gate == "F0-1":
        ratio = result.get("dtn_to_o2_off_ratio")
        flag = result.get("flag_pre_wave_f1_gpu_isolation")
        return (
            f"gpu_tests={result.get('gpu_tests_passed')}/{result.get('gpu_tests_total')}, "
            f"dtn_o2_off_ratio={ratio:.4f}x, isolation_flag={flag}"
        )
    if gate == "F0-2":
        return f"pairs={result.get('pair_count')}, failures={len(result.get('failures', []))}"
    if gate == "F0-3":
        return f"arms={result.get('arm_count')}, locked_bio_dt={result.get('locked_bio_dt_s')}s"
    if gate == "F0-4":
        smokes = result.get("smokes", {})
        passed = sum(1 for s in smokes.values() if s.get("passed"))
        return f"smokes_passed={passed}/{len(smokes)}"
    if gate == "F0-5":
        arms = result.get("arms", [])
        passed = sum(1 for a in arms if a.get("passed"))
        return f"seeds_passed={passed}/{len(arms)}"
    if gate == "F0-6":
        atten = result.get("pooled_attenuation")
        pro_err = result.get("prophage_reconciliation_error")
        sos_err = result.get("sos_reconciliation_error")
        return (
            f"pooled_attenuation={atten:.4f}, "
            f"prophage_recon_err={pro_err:.4f}, sos_recon_err={sos_err:.4f}"
        )
    return "unknown"


def _write_item_rows(
    writer: csv.DictWriter[str],
    gate: str,
    res: dict[str, Any],
    item_key: str,
) -> None:
    for item in res.get(item_key, []):
        label = str(item.get("seed", item.get("path", "item")))
        item_fails = item.get("failures", [])
        item_passed = item.get("passed", len(item_fails) == 0)
        writer.writerow(
            {
                "gate": gate,
                "record_type": item_key.rstrip("s"),
                "arm_or_pair": label,
                "status": "PASS" if item_passed else "FAIL",
                "metric_summary": json.dumps(
                    {k: v for k, v in item.items() if k not in ("failures", "path")},
                    sort_keys=True,
                ),
                "failures": "; ".join(item_fails),
            }
        )


def _write_smoke_rows(
    writer: csv.DictWriter[str],
    gate: str,
    res: dict[str, Any],
) -> None:
    for smoke_id, smoke in res.get("smokes", {}).items():
        writer.writerow(
            {
                "gate": gate,
                "record_type": "smoke",
                "arm_or_pair": smoke_id,
                "status": "PASS" if smoke.get("passed") else "FAIL",
                "metric_summary": json.dumps(smoke.get("metrics", {}), sort_keys=True),
                "failures": "; ".join(smoke.get("failures", [])),
            }
        )


def _build_summary_csv_text(gate_results: dict[str, dict[str, Any]]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(
        buf,
        fieldnames=["gate", "record_type", "arm_or_pair", "status", "metric_summary", "failures"],
        lineterminator="\n",
    )
    writer.writeheader()
    for gate in WAVE_F0_GATES:
        res = gate_results.get(gate)
        writer.writerow(
            {
                "gate": gate,
                "record_type": "gate_summary",
                "arm_or_pair": "ALL",
                "status": _gate_status_label(res),
                "metric_summary": _gate_key_metric(gate, res),
                "failures": "; ".join(res.get("failures", [])) if res else "not_executed",
            }
        )
        if res is None:
            continue
        _write_item_rows(writer, gate, res, "pairs")
        _write_item_rows(writer, gate, res, "arms")
        _write_smoke_rows(writer, gate, res)
    return buf.getvalue()


def _build_report_markdown(
    gate_results: dict[str, dict[str, Any]],
    provenance: ProvenanceEvidence,
) -> str:
    all_passed = all(
        gate in gate_results and bool(gate_results[gate].get("passed"))
        for gate in WAVE_F0_GATES
    )
    overall = "PASS" if all_passed else "FAIL / INCOMPLETE"
    f0_1 = gate_results.get("F0-1")
    ratio_str = (
        f"{f0_1['dtn_to_o2_off_ratio']:.4f}x"
        if f0_1 and isinstance(f0_1.get("dtn_to_o2_off_ratio"), (int, float))
        else "PENDING"
    )
    lines = [
        "# Wave F0 Verification Report",
        "",
        f"- **Overall Status:** `{overall}`",
        f"- **Git SHA:** `{provenance.full_sha}`",
        f"- **Production Archival Image:** `{provenance.production_image}` (`{provenance.production_archival_tag}`)",
        f"- **GPU-Test Image:** `{provenance.gputest_image}` (`{provenance.gputest_tag}`)",
        f"- **T4 O2 Fallback Wall-Clock Ratio (`dtn / o2_off`):** `{ratio_str}`",
        f"- **ECR Mutability Mode:** `{provenance.ecr_mutability_readout.get('mutability')}`",
        "",
        "## Gate Summary",
        "",
        "| Gate | Status | Key Readout | Failures |",
        "| :--- | :---: | :--- | :--- |",
    ]
    for gate in WAVE_F0_GATES:
        res = gate_results.get(gate)
        status = _gate_status_label(res)
        summary = _gate_key_metric(gate, res)
        fails = "; ".join(res.get("failures", [])) if res else "not_executed"
        lines.append(f"| `{gate}` | `{status}` | {summary} | {fails or 'none'} |")

    lines.extend(["", "## Merged Stage-0 PRs", ""])
    for pr_id, url in sorted(provenance.merged_pr_urls.items()):
        lines.append(f"- `{pr_id}`: {url}")
    lines.append("")
    return "\n".join(lines)


def _build_sha256_manifest_text(
    artifact_checksums: dict[str, str],
    provenance: ProvenanceEvidence,
) -> str:
    lines = [
        "# Wave F0 SHA-256 Artifact & Provenance Manifest",
        f"full_sha={provenance.full_sha}",
        f"production_image={provenance.production_image}",
        f"production_archival_tag={provenance.production_archival_tag}",
        f"production_oci_revision={provenance.production_oci_revision}",
        f"gputest_image={provenance.gputest_image}",
        f"gputest_tag={provenance.gputest_tag}",
        f"gputest_oci_revision={provenance.gputest_oci_revision}",
        f"ecr_mutability_readout={json.dumps(provenance.ecr_mutability_readout, sort_keys=True)}",
        f"ecr_guard_dry_run={json.dumps(provenance.ecr_guard_dry_run, sort_keys=True)}",
        "",
        "# Artifact SHA-256 Checksums",
    ]
    for rel_name in sorted(artifact_checksums):
        lines.append(f"{artifact_checksums[rel_name]}  {rel_name}")
    lines.append("")
    return "\n".join(lines)


def build_wave_f0_return_bundle(
    output_dir: str | Path,
    *,
    gate_results: dict[str, dict[str, Any]],
    provenance: ProvenanceEvidence,
    extra_artifact_paths: list[Path] | None = None,
) -> dict[str, Any]:
    """Validate provenance and write the 3 required Wave F0 return-bundle files."""
    verified_mutability = verify_ecr_mutability_readout(provenance.ecr_mutability_readout)
    verify_paired_image_provenance(
        full_sha=provenance.full_sha,
        production_oci_revision=provenance.production_oci_revision,
        gputest_oci_revision=provenance.gputest_oci_revision,
    )
    normalized_prov = ProvenanceEvidence(
        full_sha=provenance.full_sha,
        production_image=provenance.production_image,
        production_archival_tag=provenance.production_archival_tag,
        production_oci_revision=provenance.production_oci_revision,
        gputest_image=provenance.gputest_image,
        gputest_tag=provenance.gputest_tag,
        gputest_oci_revision=provenance.gputest_oci_revision,
        ecr_mutability_readout=verified_mutability,
        ecr_guard_dry_run=provenance.ecr_guard_dry_run,
        merged_pr_urls=provenance.merged_pr_urls,
    )

    out_root = Path(output_dir)
    csv_text = _build_summary_csv_text(gate_results)
    md_text = _build_report_markdown(gate_results, normalized_prov)

    csv_path = out_root / "wave_f0_summary.csv"
    md_path = out_root / "WAVE_F0_VERIFICATION_REPORT.md"
    write_text_file(csv_path, csv_text, allow_external=True)
    write_text_file(md_path, md_text, allow_external=True)

    checksums: dict[str, str] = {
        "WAVE_F0_VERIFICATION_REPORT.md": _sha256_bytes(md_text.encode("utf-8")),
        "wave_f0_summary.csv": _sha256_bytes(csv_text.encode("utf-8")),
    }
    for extra in extra_artifact_paths or []:
        data = extra.read_bytes()
        checksums[extra.name] = _sha256_bytes(data)

    manifest_text = _build_sha256_manifest_text(checksums, normalized_prov)
    manifest_path = out_root / "wave_f0_sha256_manifest.txt"
    write_text_file(manifest_path, manifest_text, allow_external=True)

    all_passed = all(
        gate in gate_results and bool(gate_results[gate].get("passed"))
        for gate in WAVE_F0_GATES
    )
    return {
        "all_passed": all_passed,
        "report_path": str(md_path),
        "summary_csv_path": str(csv_path),
        "manifest_path": str(manifest_path),
        "checksums": checksums,
    }
