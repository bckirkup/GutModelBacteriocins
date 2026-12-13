#!/usr/bin/env python3
"""Dynamic ADV-023 tissue_robin_healthy oxygen-boundary audit.

The engine constants are read from src/io/oxygen_presets.h and
src/io/chem_environment_config.h; this script intentionally carries no copy of
the preset values or pass/fail prose.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

MMHG_MOL_M3 = 1.3095e-3
ROOT = Path(__file__).resolve().parents[2]
PRESET_HEADER = ROOT / "src/io/oxygen_presets.h"
CHEM_ENV_HEADER = ROOT / "src/io/chem_environment_config.h"
PRESET_JSON = ROOT / "examples/oxygen_boundary_presets/tissue_robin_healthy.json"
sys.path.insert(0, str(ROOT / "python"))

from gut_ibm_tools.path_utils import write_text_file


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-json", type=Path, default=Path(__file__).with_name("OXYGEN_PRESET_AUDIT.json"))
    parser.add_argument("--output-md", type=Path, default=Path(__file__).with_name("OXYGEN_PRESET_AUDIT.md"))
    return parser.parse_args()


def constexpr_real(source: str, name: str) -> float:
    match = re.search(rf"inline\s+constexpr\s+Real\s+{re.escape(name)}\s*=\s*([^;]+);", source)
    if not match:
        raise ValueError(f"missing constexpr Real {name}")
    return float(match.group(1).strip())


def assigned_real(source: str, name: str) -> float:
    match = re.search(rf"Real\s+{re.escape(name)}\s*=\s*([^;]+);", source)
    if not match:
        raise ValueError(f"missing Real assignment {name}")
    return float(match.group(1).strip())


def robin_profile(depth_m: float, z_m: float, *, d_free: float, sink_rate: float,
                  transfer_coeff: float, tissue_conc: float) -> float:
    attenuation = math.sqrt(d_free / sink_rate)
    x = depth_m / attenuation
    scale = transfer_coeff / (
        transfer_coeff * math.cosh(x) + (d_free / attenuation) * math.sinh(x)
    )
    return tissue_conc * scale * math.cosh((depth_m - z_m) / attenuation)


def robin_patch_mean(depth_m: float, *, d_free: float, sink_rate: float,
                     transfer_coeff: float, tissue_conc: float) -> float:
    attenuation = math.sqrt(d_free / sink_rate)
    x = depth_m / attenuation
    scale = transfer_coeff / (
        transfer_coeff * math.cosh(x) + (d_free / attenuation) * math.sinh(x)
    )
    return tissue_conc * scale * math.sinh(x) * attenuation / depth_m


def live_preset_constants() -> dict[str, float]:
    preset_source = PRESET_HEADER.read_text()
    chem_env_source = CHEM_ENV_HEADER.read_text()
    constants = {
        "oxygen_D_free_m2_s": assigned_real(chem_env_source, "D_free"),
        "oxygen_vbf_sink_per_s": constexpr_real(preset_source, "healthy_vbf_sink"),
        "oxygen_epithelial_transfer_m_s": constexpr_real(preset_source, "healthy_transfer_coeff"),
        "oxygen_tissue_conc_mol_m3": constexpr_real(preset_source, "tissue_conc"),
        "mmHg_mol_m3": MMHG_MOL_M3,
    }
    preset_json = json.loads(PRESET_JSON.read_text())
    example = {
        "oxygen_vbf_sink_per_s": float(preset_json["oxygen.vbf_sink"]),
        "oxygen_epithelial_transfer_m_s": float(preset_json["oxygen.epithelial_transfer_coeff"]),
        "oxygen_tissue_conc_mol_m3": float(preset_json["oxygen.epithelial_conc"]),
    }
    mismatches = {
        key: {"engine": constants[key], "example_json": value}
        for key, value in example.items()
        if not math.isclose(constants[key], value, rel_tol=0.0, abs_tol=1e-15)
    }
    if mismatches:
        raise ValueError(f"example tissue_robin_healthy preset diverges from engine constants: {mismatches}")
    return constants


def evaluate() -> dict[str, Any]:
    constants = live_preset_constants()
    attenuation_m = math.sqrt(constants["oxygen_D_free_m2_s"] / constants["oxygen_vbf_sink_per_s"])
    depths = [0.0, 100.0e-6, 200.0e-6, 500.0e-6]
    rows = []
    for depth_um in (200.0, 500.0):
        depth_m = depth_um * 1e-6
        values = {}
        for z_m in depths:
            if z_m <= depth_m + 1.0e-12:
                conc = robin_profile(
                    depth_m,
                    z_m,
                    d_free=constants["oxygen_D_free_m2_s"],
                    sink_rate=constants["oxygen_vbf_sink_per_s"],
                    transfer_coeff=constants["oxygen_epithelial_transfer_m_s"],
                    tissue_conc=constants["oxygen_tissue_conc_mol_m3"],
                )
                values[f"z_{int(z_m * 1e6)}um"] = {"mol_m3": conc, "mmHg": conc / MMHG_MOL_M3}
        rows.append({"domain_depth_um": depth_um, "profile": values})
    profile_500 = rows[-1]["profile"]
    patch_mean_conc = robin_patch_mean(
        100.0e-6,
        d_free=constants["oxygen_D_free_m2_s"],
        sink_rate=constants["oxygen_vbf_sink_per_s"],
        transfer_coeff=constants["oxygen_epithelial_transfer_m_s"],
        tissue_conc=constants["oxygen_tissue_conc_mol_m3"],
    )
    patch_mean_mmhg = patch_mean_conc / MMHG_MOL_M3
    passes = {
        "lt_1mmHg_at_200um": bool(profile_500["z_200um"]["mmHg"] < 1.0),
        "lt_1mmHg_at_500um": bool(profile_500["z_500um"]["mmHg"] < 1.0),
        "crypt_adjacent_patch_mean_microaerophilic": bool(1.0 < patch_mean_mmhg < 15.0),
    }
    return {
        "audit": "ADV-023 tissue_robin_healthy dynamic oxygen preset audit",
        "source_of_truth": {
            "engine_constants": str(PRESET_HEADER.relative_to(ROOT)),
            "engine_diffusivity": str(CHEM_ENV_HEADER.relative_to(ROOT)),
            "example_config": str(PRESET_JSON.relative_to(ROOT)),
        },
        "constants": constants,
        "first_order_attenuation_length_um": attenuation_m * 1e6,
        "steady_planar_profiles": rows,
        "patch_mean_100um": {"mol_m3": patch_mean_conc, "mmHg": patch_mean_mmhg},
        "criteria": passes,
        "pass": all(passes.values()),
        "scope_caveat": (
            "The shipped Layer-1 patch depth is 100 um; 200-500 um is a boundary-consistent "
            "mucus-scale extrapolation using the same planar first-order sink model."
        ),
    }


def write_outputs(result: dict[str, Any], output_json: Path, output_md: Path) -> None:
    write_text_file(output_json, json.dumps(result, indent=1, sort_keys=True) + "\n", allow_external=True)
    profile_500 = result["steady_planar_profiles"][-1]["profile"]
    verdict = "PASS" if result["pass"] else "FAIL"
    lines = [
        "# ADV-023 dynamic oxygen preset audit",
        "",
        "## Live `tissue_robin_healthy` boundary",
        "",
        (
            f"- Engine constants: `D={result['constants']['oxygen_D_free_m2_s']:.3g} m^2/s`, "
            f"`vbf_sink={result['constants']['oxygen_vbf_sink_per_s']:.3g} /s`, "
            f"`k={result['constants']['oxygen_epithelial_transfer_m_s']:.3g} m/s`, "
            f"`C_tissue={result['constants']['oxygen_tissue_conc_mol_m3']:.3g} mol/m^3`."
        ),
        f"- First-order attenuation length: `{result['first_order_attenuation_length_um']:.1f} um`.",
        f"- At 200 um in the planar 500-um mucus profile: `{profile_500['z_200um']['mmHg']:.3f} mmHg`.",
        f"- At 500 um: `{profile_500['z_500um']['mmHg']:.3f} mmHg`.",
        f"- Canonical 100-um patch mean: `{result['patch_mean_100um']['mmHg']:.3f} mmHg`.",
        f"- Verdict: **{verdict}** against `<1 mmHg` at 200/500 um plus a 1-15 mmHg crypt-adjacent patch mean.",
        f"- Scope caveat: {result['scope_caveat']}",
        "",
    ]
    write_text_file(output_md, "\n".join(lines), allow_external=True)


def main() -> int:
    args = parse_args()
    result = evaluate()
    write_outputs(result, args.output_json, args.output_md)
    print(json.dumps({"output_json": str(args.output_json), "pass": result["pass"]}))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
