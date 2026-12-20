"""Wave F0 Stage-0 verification harness (gates F0-1 through F0-6).

This package provides config generators, the forced-SIGTERM Spot restart
driver, fail-closed gate evaluators, ECR archival/mutability validation,
and return-bundle / SHA-256 manifest assembly per:
- docs/stage0/WAVE_F0_VERIFICATION_PROTOCOL.md
- docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md
- docs/stage0/STAGE0_PATCH_BLUEPRINT.md (PR-S0-5)
"""

from __future__ import annotations

WAVE_F0_GATES: tuple[str, ...] = ("F0-1", "F0-2", "F0-3", "F0-4", "F0-5", "F0-6")

__all__ = ["WAVE_F0_GATES"]
