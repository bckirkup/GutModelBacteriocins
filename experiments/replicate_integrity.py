"""Shared replicate-output tie and execution-independence audits.

Output equality is evidence, not automatically execution aliasing: discrete
initialization states and absorbing boundaries can legitimately tie across
independent seeds.  These helpers therefore report pairwise ties as telemetry
and reserve fail-closed output rejection for excessive non-boundary duplicate
clusters.  Provenance independence (distinct jobs and effective inputs with
valid completion receipts) is audited separately.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION = 0.20

_EXECUTION_REQUIRED_FIELDS = (
    "batch_job_id",
    "batch_status",
    "input_sha256",
    "input_uri",
    "completion_receipt_valid",
    "completion_receipt_schema",
)


def _items(values: Mapping[Any, Any] | Sequence[tuple[Any, Any]]) -> list[tuple[Any, Any]]:
    return list(values.items()) if isinstance(values, Mapping) else list(values)


def _validated_arrays(
    values: Mapping[Any, Any] | Sequence[tuple[Any, Any]],
    *,
    label: str,
) -> tuple[list[str], list[np.ndarray]]:
    raw_items = _items(values)
    if len(raw_items) < 2:
        raise ValueError(
            f"{label}: at least 2 distinct-seed trajectories are required; got {len(raw_items)}"
        )
    keys: list[str] = []
    arrays: list[np.ndarray] = []
    seen: set[str] = set()
    expected_len: int | None = None
    for raw_key, raw_value in raw_items:
        key = str(raw_key)
        if key in seen:
            raise ValueError(f"{label}: duplicate seed/trajectory key {key!r}")
        seen.add(key)
        arr = np.asarray(raw_value, dtype=np.float64).ravel()
        if arr.size == 0 or not np.all(np.isfinite(arr)):
            raise ValueError(f"{label}: trajectory {key!r} must be non-empty and finite")
        if expected_len is None:
            expected_len = int(arr.size)
        elif int(arr.size) != expected_len:
            raise ValueError(
                f"{label}: trajectory {key!r} length {arr.size} != expected {expected_len}"
            )
        keys.append(key)
        arrays.append(arr)
    return keys, arrays


def _boundary_index(value: float, boundary_values: Sequence[float], tol: float) -> int | None:
    for idx, boundary in enumerate(boundary_values):
        if abs(value - float(boundary)) <= tol:
            return idx
    return None


def _tie_clusters(
    keys: Sequence[str],
    tie_pairs: Sequence[dict[str, Any]],
    absorbing_pair_keys: set[tuple[str, str]],
) -> list[dict[str, Any]]:
    adjacency: dict[str, set[str]] = {}
    for pair in tie_pairs:
        a = str(pair["key_a"])
        b = str(pair["key_b"])
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)

    clusters: list[dict[str, Any]] = []
    unseen = set(adjacency)
    while unseen:
        start = min(unseen)
        stack = [start]
        unseen.remove(start)
        members: list[str] = []
        while stack:
            node = stack.pop()
            members.append(node)
            for nxt in adjacency[node]:
                if nxt in unseen:
                    unseen.remove(nxt)
                    stack.append(nxt)
        members = sorted(members)
        member_set = set(members)
        pairs = [
            pair
            for pair in tie_pairs
            if str(pair["key_a"]) in member_set and str(pair["key_b"]) in member_set
        ]
        all_absorbing = bool(pairs) and all(
            tuple(sorted((str(pair["key_a"]), str(pair["key_b"])))) in absorbing_pair_keys
            for pair in pairs
        )
        clusters.append(
            {
                "keys": members,
                "size": len(members),
                "n_tie_pairs": len(pairs),
                "max_pairwise_max_abs_diff": max(float(p["max_abs_diff"]) for p in pairs),
                "absorbing_boundary_tie_cluster": all_absorbing,
            }
        )
    return sorted(clusters, key=lambda row: (-int(row["size"]), row["keys"]))


def audit_pairwise_output_ties(
    values: Mapping[Any, Any] | Sequence[tuple[Any, Any]],
    *,
    tol: float,
    label: str,
    boundary_values: Sequence[float] = (),
    max_nonboundary_cluster_fraction: float = MAX_NONBOUNDARY_DUPLICATE_CLUSTER_FRACTION,
) -> dict[str, Any]:
    """Audit pairwise output ties without discarding or reweighting replicates.

    ``passed`` is false for insufficient replicates or when non-boundary tied
    replicates exceed ``max_nonboundary_cluster_fraction`` of the group.  Isolated
    ties and ties at declared absorbing boundaries remain valid telemetry.
    """
    tol_f = float(tol)
    if not math.isfinite(tol_f) or tol_f < 0.0:
        raise ValueError(f"{label}: uniqueness tolerance must be finite and >= 0; got {tol!r}")
    max_frac = float(max_nonboundary_cluster_fraction)
    if not math.isfinite(max_frac) or max_frac <= 0.0 or max_frac >= 1.0:
        raise ValueError(
            f"{label}: max non-boundary duplicate cluster fraction must lie in (0, 1); got {max_frac!r}"
        )

    raw_items = _items(values)
    if len(raw_items) < 2:
        reason = (
            f"{label}: at least 2 distinct-seed trajectories are required; "
            f"got {len(raw_items)}"
        )
        return {
            "schema": "replicate_output_tie_audit.v1",
            "label": str(label),
            "passed": False,
            "failure_reasons": [reason],
            "n_trajectories": len(raw_items),
            "n_pairs": 0,
            "tolerance": tol_f,
            "tol": tol_f,
            "min_pairwise_max_abs_diff": None,
            "min_pairwise_l2_diff": None,
            "closest_pair": [],
            "n_tie_pairs": 0,
            "tie_pair_fraction": 0.0,
            "tie_pairs": [],
            "tie_clusters": [],
            "largest_tie_cluster_size": 0,
            "largest_tie_cluster_fraction": 0.0,
            "largest_nonboundary_tie_cluster_size": 0,
            "largest_nonboundary_tie_cluster_fraction": 0.0,
            "total_nonboundary_tied_replicate_count": 0,
            "total_nonboundary_tied_replicate_fraction": 0.0,
            "max_nonboundary_cluster_fraction": max_frac,
            "boundary_values": [float(v) for v in boundary_values],
            "structural_duplicate_fraction_exceeded": False,
            "insufficient_replicates": True,
        }

    keys, arrays = _validated_arrays(raw_items, label=label)
    endpoints = [float(arr[-1]) for arr in arrays]
    endpoint_boundary = [
        _boundary_index(value, boundary_values, tol_f) for value in endpoints
    ]

    tie_pairs: list[dict[str, Any]] = []
    absorbing_pair_keys: set[tuple[str, str]] = set()
    n_pairs = 0
    min_linf = math.inf
    min_l2 = math.inf
    closest_pair: tuple[str, str] | None = None
    for i in range(len(arrays)):
        for j in range(i + 1, len(arrays)):
            diff = np.abs(arrays[i] - arrays[j])
            d_linf = float(np.max(diff))
            d_l2 = float(np.linalg.norm(diff))
            n_pairs += 1
            if d_linf < min_linf:
                min_linf = d_linf
                closest_pair = (keys[i], keys[j])
            min_l2 = min(min_l2, d_l2)
            if d_linf <= tol_f:
                key_pair = tuple(sorted((keys[i], keys[j])))
                absorbing = (
                    endpoint_boundary[i] is not None
                    and endpoint_boundary[i] == endpoint_boundary[j]
                )
                if absorbing:
                    absorbing_pair_keys.add(key_pair)
                tie_pairs.append(
                    {
                        "key_a": keys[i],
                        "key_b": keys[j],
                        "max_abs_diff": d_linf,
                        "l2_diff": d_l2,
                        "endpoint_a": endpoints[i],
                        "endpoint_b": endpoints[j],
                        "absorbing_boundary_tie": bool(absorbing),
                    }
                )

    clusters = _tie_clusters(keys, tie_pairs, absorbing_pair_keys)
    n_items = len(arrays)
    for cluster in clusters:
        cluster["fraction_of_group"] = float(cluster["size"]) / float(n_items)
    nonboundary_clusters = [c for c in clusters if not c["absorbing_boundary_tie_cluster"]]
    largest_cluster_size = max((int(c["size"]) for c in clusters), default=0)
    largest_nonboundary_size = max((int(c["size"]) for c in nonboundary_clusters), default=0)
    largest_nonboundary_fraction = float(largest_nonboundary_size) / float(n_items)
    total_nonboundary_tied_size = sum(int(c["size"]) for c in nonboundary_clusters)
    total_nonboundary_tied_fraction = float(total_nonboundary_tied_size) / float(n_items)
    structural_failure = total_nonboundary_tied_fraction > max_frac
    failure_reasons = []
    if structural_failure:
        failure_reasons.append(
            f"non-boundary duplicate-output ties involve {total_nonboundary_tied_size}/{n_items} "
            f"replicates ({total_nonboundary_tied_fraction:.3f}) > allowed {max_frac:.3f}"
        )

    return {
        "schema": "replicate_output_tie_audit.v1",
        "label": str(label),
        "passed": not structural_failure,
        "failure_reasons": failure_reasons,
        "n_trajectories": n_items,
        "n_pairs": n_pairs,
        "tolerance": tol_f,
        "tol": tol_f,
        "min_pairwise_max_abs_diff": min_linf if n_pairs else None,
        "min_pairwise_l2_diff": min_l2 if n_pairs else None,
        "closest_pair": list(closest_pair) if closest_pair is not None else [],
        "n_tie_pairs": len(tie_pairs),
        "tie_pair_fraction": float(len(tie_pairs)) / float(n_pairs) if n_pairs else 0.0,
        "tie_pairs": tie_pairs,
        "tie_clusters": clusters,
        "largest_tie_cluster_size": largest_cluster_size,
        "largest_tie_cluster_fraction": float(largest_cluster_size) / float(n_items),
        "largest_nonboundary_tie_cluster_size": largest_nonboundary_size,
        "largest_nonboundary_tie_cluster_fraction": largest_nonboundary_fraction,
        "total_nonboundary_tied_replicate_count": total_nonboundary_tied_size,
        "total_nonboundary_tied_replicate_fraction": total_nonboundary_tied_fraction,
        "max_nonboundary_cluster_fraction": max_frac,
        "boundary_values": [float(v) for v in boundary_values],
        "structural_duplicate_fraction_exceeded": structural_failure,
    }


def execution_independence_fields_from_collection_row(row: Mapping[str, Any]) -> dict[str, Any]:
    """Extract the flat provenance fields evaluators audit from a batch_ops row."""
    metadata = row.get("execution_metadata") if isinstance(row.get("execution_metadata"), Mapping) else {}
    receipt = row.get("completion_receipt") if isinstance(row.get("completion_receipt"), Mapping) else {}
    return {
        "batch_job_id": row.get("batch_job_id"),
        "batch_status": row.get("batch_status"),
        "input_sha256": metadata.get("effective_input_sha256") or metadata.get("input_sha256"),
        "input_uri": metadata.get("input_uri"),
        "completion_receipt_valid": row.get("completion_receipt_valid"),
        "completion_receipt_schema": receipt.get("schema"),
    }


def audit_execution_independence(
    records: Sequence[Mapping[str, Any]],
    *,
    label: str,
    require_provenance: bool = False,
    expected_record_count: int | None = None,
) -> dict[str, Any]:
    """Audit distinct Batch jobs/effective inputs and valid completion receipts.

    With ``require_provenance=False``, absent provenance is reported as
    ``not_provided`` so synthetic unit inputs can exercise output-tie semantics.
    Partially present provenance is always incomplete and therefore fails.
    """
    failures: list[str] = []
    rows = list(records)
    arm_ids: set[str] = set()
    for idx, rec in enumerate(rows):
        arm_id = str(rec.get("arm_id", f"{label}[{idx}]"))
        if arm_id in arm_ids:
            failures.append(f"{arm_id}: duplicate arm_id")
        arm_ids.add(arm_id)

    presence = [
        {field: (rec.get(field) is not None) for field in _EXECUTION_REQUIRED_FIELDS}
        for rec in rows
    ]
    any_provenance = any(any(row.values()) for row in presence)
    all_provenance = bool(rows) and all(all(row.values()) for row in presence)
    status = "verified" if all_provenance else ("not_provided" if not any_provenance else "incomplete")

    if expected_record_count is not None and len(rows) != int(expected_record_count):
        failures.append(
            f"{label}: expected {int(expected_record_count)} execution record(s), got {len(rows)}"
        )
    if not rows:
        if require_provenance:
            failures.append(f"{label}: execution provenance is required but no records supplied")
    elif require_provenance and not all_provenance:
        failures.append(f"{label}: execution provenance is required but status={status}")
    elif any_provenance and not all_provenance:
        failures.append(f"{label}: execution provenance is incomplete across records")

    if all_provenance:
        for field, noun in (("batch_job_id", "Batch job id"), ("input_sha256", "effective input SHA-256")):
            seen: dict[str, str] = {}
            for idx, rec in enumerate(rows):
                arm_id = str(rec.get("arm_id", f"{label}[{idx}]"))
                value = str(rec.get(field))
                if value in seen:
                    failures.append(f"{arm_id}: duplicate {noun} shared with {seen[value]}")
                else:
                    seen[value] = arm_id
        for idx, rec in enumerate(rows):
            arm_id = str(rec.get("arm_id", f"{label}[{idx}]"))
            if str(rec.get("batch_status")) != "SUCCEEDED":
                failures.append(f"{arm_id}: batch_status={rec.get('batch_status')!r}")
            if rec.get("completion_receipt_valid") is not True:
                failures.append(f"{arm_id}: completion_receipt_valid is not true")
            if str(rec.get("completion_receipt_schema")) != "gutibm_completion_receipt.v1":
                failures.append(
                    f"{arm_id}: completion receipt schema={rec.get('completion_receipt_schema')!r}"
                )

    return {
        "schema": "execution_independence_audit.v1",
        "label": str(label),
        "passed": len(failures) == 0,
        "status": status,
        "required": bool(require_provenance),
        "n_records": len(rows),
        "expected_record_count": expected_record_count,
        "failures": failures,
    }
