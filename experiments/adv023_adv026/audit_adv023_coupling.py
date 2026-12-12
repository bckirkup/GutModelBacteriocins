#!/usr/bin/env python3
"""ADV-023 coupling audit for locked oxygen and Layer-3 SCFA/prophage paths."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from gut_ibm_tools.path_utils import write_text_file

MMHG_MOL_M3 = 1.3095e-3


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-md", type=Path, required=True)
    return parser.parse_args()


def robin_profile(depth_m: float, z_m: float, *, d_free: float, sink_rate: float,
                  transfer_coeff: float, tissue_conc: float) -> float:
    """Steady planar D C'' - k C = 0 with Robin tissue delivery at z=0 and no-flux at z=L."""
    attenuation = math.sqrt(d_free / sink_rate)
    x = depth_m / attenuation
    scale = transfer_coeff / (
        transfer_coeff * math.cosh(x) + (d_free / attenuation) * math.sinh(x)
    )
    return tissue_conc * scale * math.cosh((depth_m - z_m) / attenuation)


def main() -> int:
    args = parse_args()
    constants = {
        "oxygen_D_free_m2_s": 2.1e-9,
        "oxygen_vbf_sink_per_s": 1.0e-3,
        "oxygen_epithelial_transfer_m_s": 1.2e-6,
        "oxygen_tissue_conc_mol_m3": 5.5e-2,
        "mmHg_mol_m3": MMHG_MOL_M3,
    }
    attenuation_m = math.sqrt(constants["oxygen_D_free_m2_s"] / constants["oxygen_vbf_sink_per_s"])
    depths = [0.0, 100.0e-6, 200.0e-6, 500.0e-6]
    rows = []
    for depth_um in (200.0, 500.0):
        depth_m = depth_um * 1e-6
        values = {}
        for z_m in depths:
            if z_m <= depth_m + 1.0e-12:
                conc = robin_profile(depth_m, z_m, d_free=constants["oxygen_D_free_m2_s"],
                                     sink_rate=constants["oxygen_vbf_sink_per_s"],
                                     transfer_coeff=constants["oxygen_epithelial_transfer_m_s"],
                                     tissue_conc=constants["oxygen_tissue_conc_mol_m3"])
                values[f"z_{int(z_m * 1e6)}um"] = {
                    "mol_m3": conc,
                    "mmHg": conc / MMHG_MOL_M3,
                }
        rows.append({"domain_depth_um": depth_um, "profile": values})
    profile_500 = rows[-1]["profile"]
    coupling = {
        "oxygen_tissue_robin_healthy": {
            "source_locations": [
                "src/layer2/segment.cpp:624-655",
                "src/io/chem_environment_config.h:31-54",
            ],
            "constants": constants,
            "first_order_attenuation_length_um": attenuation_m * 1e6,
            "steady_planar_profiles": rows,
            "passes_lt_1mmHg_at_200um": bool(profile_500["z_200um"]["mmHg"] < 1.0),
            "passes_lt_1mmHg_at_500um": bool(profile_500["z_500um"]["mmHg"] < 1.0),
            "interpretation": (
                "FAIL under the locked constants. Cellular respiration can lower the "
                "boundary-only planar values locally, but the locked background sink alone "
                "cannot establish a <1 mmHg luminal margin at 200-500 um. The shipped "
                "Layer-1 patch depth is 100 um, so 200-500 um is a mucus-scale extrapolation "
                "using the same boundary constants, not a native Layer-1 output. Independent "
                "ADV-012 patch-scale measurements under tissue_robin_healthy reported mean "
                "oxygen 0.05463-0.05470 mol/m^3 (41.7 mmHg), corroborating the failure."
            ),
            "adv012_patch_mean_oxygen": {
                "mol_m3": [0.05463, 0.05470],
                "mmHg": [0.05463 / MMHG_MOL_M3, 0.05470 / MMHG_MOL_M3],
                "source": "experiments/adv012_checks/ADV012_POSTFIX_LEDGER.md",
            },
        },
        "propionate_reca_scfa": {
            "layer3_background_scfa_mol_m3": {
                "cecum": 125.0,
                "transverse": 100.0,
                "descending": 80.0,
            },
            "implemented_coupling": (
                "Layer-3 background SCFA is added to endogenous acetate in "
                "LumenCompartment::compute and therefore couples to weak-acid growth "
                "inhibition only. FixProphage damage input is limited to explicit "
                "damage_stimulus, nuclease exposure, and ROS induction rate."
            ),
            "prophage_coupling_present": False,
            "pro04_evidence_class": (
                "2.13x in-vitro and 11x in-vivo fold change in total recovered fecal "
                "phage DNA after dietary D-xylose/propionate perturbation; this integrates "
                "burst, growth, decay, and clearance and is not a direct microscopic "
                "propionate-to-RecA hazard multiplier."
            ),
            "decision": (
                "Do not lock a direct propionate/SCFA-to-RecA hazard coupling from PRO-04. "
                "Any use is bounded exploratory sensitivity only and requires an explicit "
                "new mechanism parameter plus paired null validation."
            ),
            "source_locations": [
                "src/layer3/layer3_config.h:134-141",
                "src/layer3/lumen.cpp:80-84",
                "src/fixes/fix_prophage.cpp:103-117",
                "docs/CYCLE2_EMPIRICAL_CALIBRATION_REVIEW.md:143",
            ],
        },
    }
    write_text_file(args.output_json, json.dumps(coupling, indent=1, sort_keys=True) + "\n", allow_external=True)
    md = [
        "# ADV-023 coupling audit",
        "",
        "## Locked `tissue_robin_healthy` oxygen boundary",
        "",
        f"- First-order attenuation length: `{attenuation_m * 1e6:.0f} um` from `sqrt(D/k)` with `D=2.1e-9 m^2/s`, `k=1e-3/s`.",
        f"- At 200 um in the conservative planar 500-um mucus profile: `{profile_500['z_200um']['mmHg']:.2f} mmHg`.",
        f"- At 500 um: `{profile_500['z_500um']['mmHg']:.2f} mmHg`.",
        "- Verdict: **FAIL**; locked constants do not establish `<1 mmHg` beyond 200-500 um before any additional cellular respiration.",
        "- Independent ADV-012 patch-scale measurements under the same preset reported mean oxygen `0.05463-0.05470 mol/m^3` (`41.7 mmHg`).",
        "- Scope caveat: shipped Layer-1 patch depth is 100 um; depths beyond that are a boundary-consistent mucus-scale extrapolation, not a native patch output.",
        "",
        "## PRO-04 propionate/SCFA to RecA coupling",
        "",
        "- Layer-3 regional background SCFA is already `125/100/80 mM` (cecum/transverse/descending) and enters luminal weak-acid growth inhibition.",
        "- No implemented path couples those SCFA values to `FixProphage` induction hazard.",
        "- PRO-04 is a total recovered phage-DNA fold-change endpoint (`2.13x` in vitro, `11x` in vivo), not a direct propionate-to-RecA microscopic hazard multiplier.",
        "- Decision: do not lock direct coupling; treat it as an exploratory sensitivity requiring a new explicit mechanism parameter and paired null validation.",
        "",
    ]
    write_text_file(args.output_md, "\n".join(md), allow_external=True)
    print(json.dumps({"output_json": str(args.output_json), "oxygen_pass": coupling["oxygen_tissue_robin_healthy"]["passes_lt_1mmHg_at_200um"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
