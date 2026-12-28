#!/usr/bin/env python3
"""Build a Wave F4a evaluator arm index from a Cycle 8 collection and manifest.

The collection JSON must be beside its collector output tree so each arm can be
rebuilt as ``<collection-dir>/h5/<sub-wave>/<index:03d>.h5`` without relying on
absolute paths from the machine that originally ran the collection.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.wave_f4.package_cycle8_readout import (
    build_cycle8_arms_index,
    run_packaging_cli,
)

F4A_SCHEMA = "wave_f4a_cycle8_arms_index.v1"


def build_arms_index(
    collection: dict[str, Any],
    manifest: dict[str, Any],
    *,
    collection_dir: Path,
) -> dict[str, Any]:
    return build_cycle8_arms_index(
        collection,
        [manifest],
        collection_dir=collection_dir,
        schema=F4A_SCHEMA,
        wave_label="F4a",
        include_sub_wave=False,
    )


def main(argv: list[str] | None = None) -> int:
    return run_packaging_cli(
        argv,
        description=__doc__,
        schema=F4A_SCHEMA,
        wave_label="F4a",
        include_sub_wave=False,
        multiple_manifests=False,
    )


if __name__ == "__main__":
    raise SystemExit(main())
