"""
1D Steady-State and Transient O2 Boundary-Value Problem (BVP) Verification
for GutIBM Stage 0 Foundation Physics (Cycle 6, Gates ADV-031 and ADV-040).

Compares:
  1. PR-A1 Baseline (reflecting Neumann top wall, k_transfer=6.0e-6 m/s, vbf_sink=0.10 s^-1)
  2. PR-A1 + DtN Radiation Outflow (same k_transfer=6.0e-6, vbf_sink=0.10, k_out=sqrt(D*vbf_sink))
  3. Locked Stage-0 Uniform-Sink DtN Healthy Preset
     (k_transfer=6.0e-6 m/s, vbf_sink=0.40 s^-1, k_out=sqrt(D*vbf_sink)=2.898275e-5 m/s)
  4. Zoned Two-Layer Sink DtN Healthy Preset (sensitivity comparison:
     sterile inner mucus 0 <= z < 50 um with vbf_inner=0.0 s^-1,
     colonized outer mucus/lumen z >= 50 um with vbf_outer=0.80 s^-1,
     k_transfer=4.0e-6 m/s, k_out=sqrt(D*vbf_outer)=4.098780e-5 m/s)
  5. Locked Stage-0 Antibiotic-Depleted DtN Preset
     (k_transfer=6.0e-6 m/s, vbf_sink=0.04 s^-1 [10x anaerobe depletion],
     k_out=sqrt(D*vbf_sink)=9.165151e-6 m/s)
  6. Locked Stage-0 Inflamed/Severe-Dysbiosis DtN Preset
     (k_transfer=3.6e-6 m/s, vbf_sink=2.0e-4 s^-1 [upstream oxygen_presets.h],
     k_out=sqrt(D*vbf_sink)=6.480741e-7 m/s)

Evaluates both exact continuum analytical solutions and GutIBM's exact discrete
finite-volume (FV) M-matrix tridiagonal stencil (matching
src/fields/chemical_field.cpp:solve_stiff_oxygen_tridiagonal) across:
  - Domain heights L in {60, 100, 150, 500} um
  - Grid spacings dz in {2, 4, 5} um
  - Transient backward-Euler / Z-coupled integration from C(z, 0) = 0 and
    C(z, 0) = C_tissue verifying 0 negative O2 excursions and steady-state convergence.

Outputs (saved in the script's directory):
  - o2_bvp_verification_summary.csv
  - o2_profile_comparison.png
  - o2_profile_comparison.svg
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

# ---------------------------------------------------------------------------
# Physical constants (matched verbatim to src/io/oxygen_presets.h &
# src/io/chem_environment_config.h @ commit 0438578)
# ---------------------------------------------------------------------------
D_O2 = 2.1e-9                # m^2/s, free O2 diffusivity in mucus/water
C_TISSUE = 0.055             # mol/m^3 (= 42.0 mmHg)
PO2_TISSUE_MMHG = 42.0       # mmHg
MMHG_PER_MOL_M3 = PO2_TISSUE_MMHG / C_TISSUE  # 763.6363636363636 mmHg/(mol/m^3)

# Advisory Board Hard Gates (Cycle 5 microbial_physiologist.md &
# numerical_stochastic_analyst.md)
GATE_PO2_APICAL_MIN = 4.0    # mmHg
GATE_PO2_APICAL_MAX = 10.0   # mmHg
GATE_BI_LAMBDA_MIN = 0.105
GATE_BI_LAMBDA_MAX = 0.312
GATE_PO2_150_MAX = 1.0       # strict <= 1.0 mmHg (soft window <= 2.0 mmHg)
GATE_PO2_200_MAX = 1.0       # < 1.0 mmHg
GATE_REFLECTION_PCT_MAX = 5.0
GATE_ANTIBIOTIC_RATIO_MIN = 3.0

# Preset and figure label constants
PRESET_BASELINE = "pr_a1_neumann_baseline"
PRESET_BASELINE_DTN = "pr_a1_dtn_outflow"
PRESET_LOCKED_HEALTHY = "stage0_locked_healthy_dtn"
PRESET_ZONED_HEALTHY = "zoned_2layer_healthy_dtn"
PRESET_ANTIBIOTIC = "stage0_locked_antibiotic_dtn"
PRESET_INFLAMED = "stage0_locked_inflamed_dtn"

BC_NEUMANN = "neumann"
BC_DTN = "dtn_radiation"
STENCIL_CELL_CENTER = "gutibm_cell_center"
STENCIL_FACE_EXTRAP = "face_extrapolated_2nd"

XLABEL_Z_UM = "Distance from epithelium z (um)"
YLABEL_PO2_MMHG = "Oxygen partial pressure pO2 (mmHg)"

PRESET_COLORS: dict[str, str] = {
    PRESET_BASELINE: "#C62828",        # Crimson red
    PRESET_BASELINE_DTN: "#EF6C00",    # Deep orange
    PRESET_LOCKED_HEALTHY: "#1565C0",  # Royal blue
    PRESET_ZONED_HEALTHY: "#2E7D32",   # Forest green
    PRESET_ANTIBIOTIC: "#6A1B9A",      # Purple
    PRESET_INFLAMED: "#AD1457",        # Magenta
}


@dataclass(frozen=True)
class O2Preset:
    name: str
    label: str
    category: str             # "baseline", "healthy", "antibiotic_inflamed"
    k_transfer: float         # m/s, epithelial Robin transfer coeff at z=0
    vbf_inner: float          # s^-1, VBF first-order sink for z < z_inner
    vbf_outer: float          # s^-1, VBF first-order sink for z >= z_inner
    z_inner_um: float         # um, inner mucus thickness (0.0 => uniform sink)
    top_bc: str               # "neumann" or "dtn_radiation"

    @property
    def k_out(self) -> float:
        if self.top_bc == BC_NEUMANN:
            return 0.0
        return math.sqrt(D_O2 * self.vbf_outer)

    @property
    def lambda_outer_um(self) -> float:
        return math.sqrt(D_O2 / self.vbf_outer) * 1.0e6

    @property
    def bi_lambda(self) -> float:
        # Advisory Board definition (microbial_physiologist.md L46):
        # Bi_lambda = k_transfer * lambda_outer / D = k_transfer / sqrt(D * vbf_outer)
        return self.k_transfer / math.sqrt(D_O2 * self.vbf_outer)


PRESETS: list[O2Preset] = [
    O2Preset(
        name=PRESET_BASELINE,
        label="PR-A1 Baseline (Neumann wall, k_vbf=0.10 /s)",
        category="baseline",
        k_transfer=6.0e-6,
        vbf_inner=0.10,
        vbf_outer=0.10,
        z_inner_um=0.0,
        top_bc=BC_NEUMANN,
    ),
    O2Preset(
        name=PRESET_BASELINE_DTN,
        label="PR-A1 + DtN Outflow (k_vbf=0.10 /s)",
        category="baseline",
        k_transfer=6.0e-6,
        vbf_inner=0.10,
        vbf_outer=0.10,
        z_inner_um=0.0,
        top_bc=BC_DTN,
    ),
    O2Preset(
        name=PRESET_LOCKED_HEALTHY,
        label="Locked Stage-0 Healthy DtN (uniform k_vbf=0.40 /s)",
        category="healthy",
        k_transfer=6.0e-6,
        vbf_inner=0.40,
        vbf_outer=0.40,
        z_inner_um=0.0,
        top_bc=BC_DTN,
    ),
    O2Preset(
        name=PRESET_ZONED_HEALTHY,
        label="Zoned 2-Layer Healthy DtN (50 um sterile, k_out=0.80 /s)",
        category="healthy",
        k_transfer=4.0e-6,
        vbf_inner=0.0,
        vbf_outer=0.80,
        z_inner_um=50.0,
        top_bc=BC_DTN,
    ),
    O2Preset(
        name=PRESET_ANTIBIOTIC,
        label="Locked Stage-0 Antibiotic-Depleted DtN (k_vbf=0.04 /s)",
        category="antibiotic_inflamed",
        k_transfer=6.0e-6,
        vbf_inner=0.04,
        vbf_outer=0.04,
        z_inner_um=0.0,
        top_bc=BC_DTN,
    ),
    O2Preset(
        name=PRESET_INFLAMED,
        label="Locked Stage-0 Inflamed DtN (k_tr=3.6e-6, k_vbf=2e-4 /s)",
        category="antibiotic_inflamed",
        k_transfer=3.6e-6,
        vbf_inner=2.0e-4,
        vbf_outer=2.0e-4,
        z_inner_um=0.0,
        top_bc=BC_DTN,
    ),
]


def _preset_by_name(name: str) -> O2Preset:
    return next(p for p in PRESETS if p.name == name)


# ---------------------------------------------------------------------------
# 1. Exact Continuum Analytical Solutions (1D Steady-State Reaction-Diffusion)
# ---------------------------------------------------------------------------
def _analytic_uniform_sink(
    z_m: np.ndarray, domain_len_m: float, lam: float, k_tr: float, gamma: float
) -> np.ndarray:
    bi = k_tr * lam / D_O2
    if abs(gamma - 1.0) < 1e-14:
        c0_ratio = bi / (1.0 + bi)
        return PO2_TISSUE_MMHG * c0_ratio * np.exp(-z_m / lam)
    x_l = domain_len_m / lam
    phi_0 = math.cosh(x_l) + gamma * math.sinh(x_l)
    dphi_0_scaled = math.sinh(x_l) + gamma * math.cosh(x_l)
    a_over_ct = bi / (dphi_0_scaled + bi * phi_0)
    xz = (domain_len_m - z_m) / lam
    return PO2_TISSUE_MMHG * a_over_ct * (np.cosh(xz) + gamma * np.sinh(xz))


def _analytic_two_layer_sink(
    z_m: np.ndarray,
    domain_len_m: float,
    z_in_m: float,
    lam: float,
    k_tr: float,
    gamma: float,
) -> np.ndarray:
    if domain_len_m < z_in_m:
        raise ValueError("Domain height must be >= z_inner for two-layer preset.")
    r_epi = 1.0 / k_tr
    r_in = z_in_m / D_O2
    out = np.empty_like(z_m)
    m_in = z_m <= z_in_m

    if abs(gamma - 1.0) < 1e-14:
        r_out = lam / D_O2
        r_tot = r_epi + r_in + r_out
        flux_over_ct = 1.0 / r_tot
        c_zin_over_ct = r_out / r_tot
        out[m_in] = PO2_TISSUE_MMHG * (1.0 - flux_over_ct * (r_epi + z_m[m_in] / D_O2))
        out[~m_in] = PO2_TISSUE_MMHG * c_zin_over_ct * np.exp(-(z_m[~m_in] - z_in_m) / lam)
        return out

    x_rem = (domain_len_m - z_in_m) / lam
    phi_in = math.cosh(x_rem) + gamma * math.sinh(x_rem)
    dphi_in = math.sinh(x_rem) + gamma * math.cosh(x_rem)
    r_out_eff = (lam / D_O2) * (phi_in / dphi_in)
    r_tot = r_epi + r_in + r_out_eff
    flux_over_ct = 1.0 / r_tot
    c_zin_over_ct = r_out_eff / r_tot
    out[m_in] = PO2_TISSUE_MMHG * (1.0 - flux_over_ct * (r_epi + z_m[m_in] / D_O2))
    xz = (domain_len_m - z_m[~m_in]) / lam
    out[~m_in] = PO2_TISSUE_MMHG * c_zin_over_ct * (
        (np.cosh(xz) + gamma * np.sinh(xz)) / phi_in
    )
    return out


def analytic_po2_profile(
    preset: O2Preset, z_um: np.ndarray, l_um: float
) -> np.ndarray:
    """
    Exact continuum steady-state pO2(z) [mmHg] on [0, l_um] for:
      -D C''(z) + k_vbf(z) C(z) = 0
      -D C'(0) = k_transfer * (C_tissue - C(0))
      -D C'(L) = k_out * C(L)
    Handles both uniform sink and two-layer sterile inner mucus (vbf_inner=0).
    """
    z_m = np.asarray(z_um, dtype=np.float64) * 1.0e-6
    domain_len_m = l_um * 1.0e-6
    lam = math.sqrt(D_O2 / preset.vbf_outer)
    gamma = preset.k_out * lam / D_O2
    z_in_m = preset.z_inner_um * 1.0e-6

    if z_in_m <= 0.0 or abs(preset.vbf_inner - preset.vbf_outer) < 1e-15:
        return _analytic_uniform_sink(z_m, domain_len_m, lam, preset.k_transfer, gamma)

    if not math.isclose(preset.vbf_inner, 0.0, abs_tol=1e-15):
        raise ValueError("Nonzero distinct vbf_inner not configured.")
    return _analytic_two_layer_sink(
        z_m, domain_len_m, z_in_m, lam, preset.k_transfer, gamma
    )


# ---------------------------------------------------------------------------
# 2. Discrete Finite-Volume Solver (Exact GutIBM Tridiagonal M-Matrix Stencil)
# ---------------------------------------------------------------------------
def build_vbf_sink_array(preset: O2Preset, nz: int, dz_m: float) -> np.ndarray:
    z_centers_um = (np.arange(nz) + 0.5) * dz_m * 1.0e6
    return np.where(z_centers_um < preset.z_inner_um, preset.vbf_inner, preset.vbf_outer)


def solve_tridiagonal(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Thomas algorithm for strictly diagonally dominant tridiagonal systems."""
    n = len(b)
    cp = np.empty(n, dtype=np.float64)
    dp = np.empty(n, dtype=np.float64)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x = np.empty(n, dtype=np.float64)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def _effective_robin_coeffs(
    preset: O2Preset, dz: float, face_extrapolated_robin: bool
) -> tuple[float, float]:
    if face_extrapolated_robin:
        k_tr_eff = preset.k_transfer / (1.0 + preset.k_transfer * dz / (2.0 * D_O2))
        k_out_eff = preset.k_out / (1.0 + preset.k_out * dz / (2.0 * D_O2))
        return k_tr_eff, k_out_eff
    return preset.k_transfer, preset.k_out


def _engine_nz(l_um: float, dz_um: float) -> int:
    """Match src/core/domain.cpp:32-33 (std::max(1, std::round(sz / grid_dx)))."""
    return max(1, math.floor(l_um / dz_um + 0.5))


def fv_steady_state(
    preset: O2Preset,
    l_um: float,
    dz_target_um: float,
    face_extrapolated_robin: bool = False,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """
    Exact discrete FV steady-state solve matching GutIBM's cell-centered stencil:
      chemical_field.cpp:solve_stiff_oxygen_tridiagonal (cell-center Robin)
      OR optional 2nd-order face-extrapolated Robin (k_eff = k / (1 + k*dz/(2D))).

    Matches src/core/domain.cpp:24-44 verbatim: keeps dz = grid_dx unchanged
    and rounds nz = max(1, std::round(L / grid_dx)) (e.g., L=150 um, grid_dx=4 um
    gives nz=38, dz=4.0 um, effective discrete height 152.0 um; grid_dx=5 um gives
    nz=30, dz=5.0 um, exact height 150.0 um).

    Returns: (z_centers_um, po2_cells_mmhg, po2_z0_face_mmhg, po2_zl_face_mmhg)
    """
    nz = _engine_nz(l_um, dz_target_um)
    dz_um = dz_target_um
    dz = dz_um * 1.0e-6
    z_centers_um = (np.arange(nz) + 0.5) * dz_um
    vbf = build_vbf_sink_array(preset, nz, dz)
    k_tr_eff, k_out_eff = _effective_robin_coeffs(preset, dz, face_extrapolated_robin)

    inv_dz2 = D_O2 / (dz * dz)
    a = np.full(nz, -inv_dz2, dtype=np.float64)
    c = np.full(nz, -inv_dz2, dtype=np.float64)
    b = 2.0 * inv_dz2 + vbf
    d = np.zeros(nz, dtype=np.float64)

    a[0] = 0.0
    b[0] = inv_dz2 + k_tr_eff / dz + vbf[0]
    d[0] = (k_tr_eff / dz) * C_TISSUE

    c[-1] = 0.0
    b[-1] = inv_dz2 + k_out_eff / dz + vbf[-1]

    conc = solve_tridiagonal(a, b, c, d)
    po2_cells = conc * MMHG_PER_MOL_M3

    if face_extrapolated_robin:
        flux_0 = k_tr_eff * (C_TISSUE - conc[0])
        po2_z0 = (C_TISSUE - flux_0 / preset.k_transfer) * MMHG_PER_MOL_M3
        flux_l = k_out_eff * conc[-1]
        po2_zl = (
            (flux_l / preset.k_out) * MMHG_PER_MOL_M3
            if preset.k_out > 0.0
            else po2_cells[-1]
        )
    else:
        po2_z0 = po2_cells[0]
        po2_zl = po2_cells[-1]

    return z_centers_um, po2_cells, po2_z0, po2_zl


def fv_transient_verify(
    preset: O2Preset,
    l_um: float,
    dz_target_um: float,
    dt_s: float = 60.0,
    n_steps: int = 200,
    init_conc: float = 0.0,
    face_extrapolated_robin: bool = False,
) -> dict[str, float]:
    """
    Transient implicit backward-Euler verification matching
    src/fields/chemical_field.cpp:solve_stiff_oxygen_tridiagonal and
    src/core/domain.cpp:24-44 fixed grid_dx spacing.
    Verifies strict M-matrix positivity (0 negative excursions) and
    convergence to the exact discrete FV steady state.
    """
    nz = _engine_nz(l_um, dz_target_um)
    dz_um = dz_target_um
    dz = dz_um * 1.0e-6
    vbf = build_vbf_sink_array(preset, nz, dz)
    k_tr_eff, k_out_eff = _effective_robin_coeffs(preset, dz, face_extrapolated_robin)

    alpha = D_O2 * dt_s / (dz * dz)
    beta_bot = k_tr_eff * dt_s / dz
    beta_top = k_out_eff * dt_s / dz

    a = np.full(nz, -alpha, dtype=np.float64)
    c = np.full(nz, -alpha, dtype=np.float64)
    b = 1.0 + 2.0 * alpha + vbf * dt_s
    a[0] = 0.0
    b[0] = 1.0 + alpha + beta_bot + vbf[0] * dt_s
    c[-1] = 0.0
    b[-1] = 1.0 + alpha + beta_top + vbf[-1] * dt_s

    conc = np.full(nz, init_conc, dtype=np.float64)
    neg_count = 0
    min_conc = float(np.min(conc))
    for _ in range(n_steps):
        rhs = conc.copy()
        rhs[0] += beta_bot * C_TISSUE
        conc = solve_tridiagonal(a, b, c, rhs)
        cur_min = float(np.min(conc))
        min_conc = min(min_conc, cur_min)
        neg_count += int(np.sum(conc < 0.0))

    _, po2_ss, _, _ = fv_steady_state(preset, l_um, dz_target_um, face_extrapolated_robin)
    po2_final = conc * MMHG_PER_MOL_M3
    max_abs_err_mmhg = float(np.max(np.abs(po2_final - po2_ss)))
    rel_l2_err = float(
        np.linalg.norm(po2_final - po2_ss) / max(np.linalg.norm(po2_ss), 1e-30)
    )
    flux_in = k_tr_eff * (C_TISSUE - conc[0])
    flux_out = k_out_eff * conc[-1]
    flux_sink = float(np.sum(vbf * conc) * dz)
    mass_residual_rel = abs(flux_in - flux_out - flux_sink) / max(abs(flux_in), 1e-30)

    return {
        "neg_excursions": neg_count,
        "min_po2_mmhg": min_conc * MMHG_PER_MOL_M3,
        "steady_state_max_err_mmhg": max_abs_err_mmhg,
        "steady_state_rel_l2_err": rel_l2_err,
        "mass_balance_rel_residual": mass_residual_rel,
    }


def outer_mucus_mean_po2(
    preset: O2Preset, l_um: float = 150.0, z_lo_um: float = 100.0, z_hi_um: float = 150.0
) -> float:
    z_grid = np.linspace(z_lo_um, z_hi_um, 501)
    return float(trapezoid(analytic_po2_profile(preset, z_grid, l_um), z_grid) / (z_hi_um - z_lo_um))


# ---------------------------------------------------------------------------
# 3. Verification Sweep Helpers
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class PresetRefMetrics:
    c_150_end: float
    c_500_200: float
    refl_err_max_pct: float
    outer_mean_150: float
    outer_ratio_vs_healthy: float
    z150_ratio_vs_healthy: float


def _compute_preset_ref_metrics(
    preset: O2Preset, healthy_outer_mean: float, healthy_150_val: float
) -> PresetRefMetrics:
    z_probe_150 = np.array([0.0, 60.0, 100.0, 150.0])
    z_probe_500 = np.array([0.0, 60.0, 100.0, 150.0, 200.0, 500.0])
    c_500 = analytic_po2_profile(preset, z_probe_500, 500.0)
    c_150 = analytic_po2_profile(preset, z_probe_150, 150.0)

    refl_err_0_pct = abs(c_150[0] - c_500[0]) / max(c_500[0], 1e-12) * 100.0
    refl_err_150_pct = abs(c_150[3] - c_500[3]) / max(c_500[3], 1e-12) * 100.0
    outer_mean_150 = outer_mucus_mean_po2(preset, 150.0, 100.0, 150.0)

    return PresetRefMetrics(
        c_150_end=float(c_150[3]),
        c_500_200=float(c_500[4]),
        refl_err_max_pct=max(refl_err_0_pct, refl_err_150_pct),
        outer_mean_150=outer_mean_150,
        outer_ratio_vs_healthy=outer_mean_150 / healthy_outer_mean,
        z150_ratio_vs_healthy=float(c_150[3]) / healthy_150_val,
    )


def _evaluate_gate_flags(
    preset: O2Preset,
    po2_0_ana: float,
    ref: PresetRefMetrics,
    fv_refl_err_pct: float,
    neg_total: int,
) -> dict[str, bool]:
    pass_refl = (ref.refl_err_max_pct <= GATE_REFLECTION_PCT_MAX) and (
        fv_refl_err_pct <= GATE_REFLECTION_PCT_MAX
    )
    pass_neg = neg_total == 0

    if preset.category in ("healthy", "baseline"):
        pass_apical = GATE_PO2_APICAL_MIN <= po2_0_ana <= GATE_PO2_APICAL_MAX
        pass_bi = GATE_BI_LAMBDA_MIN <= preset.bi_lambda <= GATE_BI_LAMBDA_MAX
        pass_150 = ref.c_150_end <= GATE_PO2_150_MAX
        pass_200 = ref.c_500_200 < GATE_PO2_200_MAX
        all_pass = pass_apical and pass_bi and pass_150 and pass_200 and pass_refl and pass_neg
    else:
        pass_apical = True
        pass_bi = True
        pass_150 = True
        pass_200 = True
        all_pass = (ref.outer_ratio_vs_healthy >= GATE_ANTIBIOTIC_RATIO_MIN) and pass_refl and pass_neg

    return {
        "pass_apical_4_10": pass_apical,
        "pass_bi_0105_0312": pass_bi,
        "pass_po2_150_le_1": pass_150,
        "pass_po2_200_lt_1": pass_200,
        "pass_refl_le_5pct": pass_refl,
        "pass_zero_neg": pass_neg,
        "all_gates_pass": all_pass,
    }


def _evaluate_sweep_row(
    preset: O2Preset,
    ref: PresetRefMetrics,
    l_um: float,
    dz_um: float,
    stencil_mode: str,
    face_extrap: bool,
) -> dict[str, object]:
    zc, po2_fv, po2_0_fv, po2_l_fv = fv_steady_state(
        preset, l_um, dz_um, face_extrapolated_robin=face_extrap
    )
    l_eff_um = len(zc) * dz_um
    c_ana_eff = analytic_po2_profile(preset, np.array([0.0, l_eff_um]), l_eff_um)
    po2_0_ana = float(c_ana_eff[0])
    po2_l_ana = float(c_ana_eff[1])
    po2_150_ana = (
        float(analytic_po2_profile(preset, np.array([150.0]), l_eff_um)[0])
        if l_eff_um >= 150.0
        else math.nan
    )
    po2_200_ana = (
        float(analytic_po2_profile(preset, np.array([200.0]), l_eff_um)[0])
        if l_eff_um >= 200.0
        else math.nan
    )
    po2_500_ana = (
        float(analytic_po2_profile(preset, np.array([500.0]), l_eff_um)[0])
        if l_eff_um >= 500.0
        else math.nan
    )
    z_dense = np.linspace(0.0, l_eff_um, 1001)
    po2_mean_ana = float(
        trapezoid(analytic_po2_profile(preset, z_dense, l_eff_um), z_dense) / l_eff_um
    )

    po2_ana_at_cells = analytic_po2_profile(preset, zc, l_eff_um)
    fv_vs_ana_max_err_mmhg = float(np.max(np.abs(po2_fv - po2_ana_at_cells)))
    fv_vs_ana_rel_pct = (
        fv_vs_ana_max_err_mmhg / max(float(np.max(po2_ana_at_cells)), 1e-12) * 100.0
    )

    zc_500, po2_fv_500, _, _ = fv_steady_state(
        preset, 500.0, dz_um, face_extrapolated_robin=face_extrap
    )
    po2_500_at_zc = np.interp(zc, zc_500, po2_fv_500)
    fv_refl_err_pct = (
        float(np.max(np.abs(po2_fv - po2_500_at_zc) / np.maximum(po2_500_at_zc, 1e-12))) * 100.0
    )

    tr_zero = fv_transient_verify(
        preset, l_um, dz_um, dt_s=60.0, n_steps=200,
        init_conc=0.0, face_extrapolated_robin=face_extrap,
    )
    tr_high = fv_transient_verify(
        preset, l_um, dz_um, dt_s=60.0, n_steps=200,
        init_conc=C_TISSUE, face_extrapolated_robin=face_extrap,
    )
    neg_total = int(tr_zero["neg_excursions"]) + int(tr_high["neg_excursions"])
    gates = _evaluate_gate_flags(preset, po2_0_ana, ref, fv_refl_err_pct, neg_total)

    return {
        "preset": preset.name,
        "category": preset.category,
        "top_bc": preset.top_bc,
        "k_transfer_m_s": f"{preset.k_transfer:.6e}",
        "vbf_inner_s_inv": f"{preset.vbf_inner:.6g}",
        "vbf_outer_s_inv": f"{preset.vbf_outer:.6g}",
        "z_inner_um": f"{preset.z_inner_um:.1f}",
        "k_out_m_s": f"{preset.k_out:.6e}",
        "lambda_outer_um": f"{preset.lambda_outer_um:.4f}",
        "Bi_lambda": f"{preset.bi_lambda:.6f}",
        "Bi_L": f"{preset.k_transfer * (l_eff_um * 1e-6) / D_O2:.6f}",
        "L_um": f"{l_um:.1f}",
        "L_eff_um": f"{l_eff_um:.1f}",
        "dz_um": f"{dz_um:.1f}",
        "stencil_mode": stencil_mode,
        "po2_z0_ana_mmHg": f"{po2_0_ana:.4f}",
        "po2_zL_ana_mmHg": f"{po2_l_ana:.4f}",
        "po2_150_ana_mmHg": f"{po2_150_ana:.4f}" if not math.isnan(po2_150_ana) else "NA",
        "po2_200_ana_mmHg": f"{po2_200_ana:.4f}" if not math.isnan(po2_200_ana) else "NA",
        "po2_500_ana_mmHg": f"{po2_500_ana:.4f}" if not math.isnan(po2_500_ana) else "NA",
        "po2_mean_ana_mmHg": f"{po2_mean_ana:.4f}",
        "po2_z0_fv_mmHg": f"{po2_0_fv:.4f}",
        "po2_zL_fv_mmHg": f"{po2_l_fv:.4f}",
        "po2_cell0_fv_mmHg": f"{float(po2_fv[0]):.4f}",
        "po2_cellLast_fv_mmHg": f"{float(po2_fv[-1]):.4f}",
        "fv_vs_ana_max_err_mmHg": f"{fv_vs_ana_max_err_mmhg:.4f}",
        "fv_vs_ana_rel_pct": f"{fv_vs_ana_rel_pct:.4f}",
        "ana_refl_150_vs_500_pct": f"{ref.refl_err_max_pct:.4f}",
        "fv_refl_vs_500_pct": f"{fv_refl_err_pct:.4f}",
        "outer_100_150_mean_mmHg": f"{ref.outer_mean_150:.4f}",
        "outer_ratio_vs_healthy": f"{ref.outer_ratio_vs_healthy:.4f}",
        "z150_ratio_vs_healthy": f"{ref.z150_ratio_vs_healthy:.4f}",
        "transient_neg_excursions": neg_total,
        "transient_ss_rel_l2_err": f"{max(tr_zero['steady_state_rel_l2_err'], tr_high['steady_state_rel_l2_err']):.3e}",
        "mass_balance_rel_residual": f"{tr_zero['mass_balance_rel_residual']:.3e}",
        **gates,
    }


def _run_verification_sweep(
    healthy_outer_mean: float, healthy_150_val: float
) -> list[dict[str, object]]:
    domains_um = [60.0, 100.0, 150.0, 500.0]
    dz_stencils = [
        (dz_um, mode, face_extrap)
        for dz_um in (2.0, 4.0, 5.0)
        for mode, face_extrap in (
            (STENCIL_CELL_CENTER, False),
            (STENCIL_FACE_EXTRAP, True),
        )
    ]
    rows: list[dict[str, object]] = []
    for preset in PRESETS:
        ref = _compute_preset_ref_metrics(preset, healthy_outer_mean, healthy_150_val)
        for l_um in domains_um:
            for dz_um, stencil_mode, face_extrap in dz_stencils:
                rows.append(
                    _evaluate_sweep_row(preset, ref, l_um, dz_um, stencil_mode, face_extrap)
                )
    return rows


def _write_summary_csv(csv_path: Path, rows: list[dict[str, object]]) -> None:
    fieldnames = list(rows[0].keys())
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _print_summary_tables(rows: list[dict[str, object]], healthy_outer_mean: float) -> None:
    print("\n--- Continuum Analytical Summary across Presets (L=150 um vs L=500 um & L=60 um) ---")
    hdr = (
        f"{'Preset':30s} | {'Bi_lam':>6s} | {'lam(um)':>7s} | {'pO2(0)@60':>9s} | "
        f"{'pO2(0)@150':>10s} | {'pO2(150)':>8s} | {'pO2(200)':>8s} | {'Refl%':>6s} | {'Out/Hlth':>8s} | {'Pass'}"
    )
    print(hdr)
    print("-" * len(hdr))
    for p in PRESETS:
        p60 = float(analytic_po2_profile(p, np.array([0.0]), 60.0)[0])
        p150_0 = float(analytic_po2_profile(p, np.array([0.0]), 150.0)[0])
        p150_l = float(analytic_po2_profile(p, np.array([150.0]), 150.0)[0])
        p500_0 = float(analytic_po2_profile(p, np.array([0.0]), 500.0)[0])
        p500_150 = float(analytic_po2_profile(p, np.array([150.0]), 500.0)[0])
        p500_200 = float(analytic_po2_profile(p, np.array([200.0]), 500.0)[0])
        refl = max(
            abs(p150_0 - p500_0) / p500_0,
            abs(p150_l - p500_150) / max(p500_150, 1e-12),
        ) * 100.0
        out_ratio = outer_mucus_mean_po2(p, 150.0, 100.0, 150.0) / healthy_outer_mean
        row_150_4 = next(
            r for r in rows
            if r["preset"] == p.name
            and r["L_um"] == "150.0"
            and r["dz_um"] == "4.0"
            and r["stencil_mode"] == STENCIL_CELL_CENTER
        )
        print(
            f"{p.name:30s} | {p.bi_lambda:6.4f} | {p.lambda_outer_um:7.2f} | {p60:9.3f} | "
            f"{p150_0:10.3f} | {p150_l:8.3f} | {p500_200:8.3f} | {refl:6.2f} | {out_ratio:8.2f}x | {row_150_4['all_gates_pass']}"
        )

    print("\n--- Discrete FV Check for Locked Stage-0 Healthy DtN (L=60, 150, 500 um; dz=2, 4, 5 um) ---")
    for r in rows:
        if r["preset"] == PRESET_LOCKED_HEALTHY and r["L_um"] in ("60.0", "150.0", "500.0"):
            print(
                f"  L={r['L_um']:>5s} um | dz={r['dz_um']:>3s} um | {r['stencil_mode']:21s} | "
                f"pO2_c0={r['po2_cell0_fv_mmHg']:>6s} | pO2_cEnd={r['po2_cellLast_fv_mmHg']:>6s} | "
                f"fv_vs_ana={r['fv_vs_ana_rel_pct']:>6s}% | fv_refl={r['fv_refl_vs_500_pct']:>6s}% | "
                f"neg={r['transient_neg_excursions']} | ss_L2={r['transient_ss_rel_l2_err']}"
            )


# ---------------------------------------------------------------------------
# 4. Publication-Grade Diagnostic Figure Helpers (2x2 multi-panel)
# ---------------------------------------------------------------------------
def _plot_panel_a(ax: object, locked_healthy: O2Preset, z150: np.ndarray) -> None:
    ax.axhspan(4.0, 10.0, xmin=0.0, xmax=0.18, color="#BBDEFB", alpha=0.55, label="Healthy apical gate [4, 10] mmHg")
    ax.axhline(1.0, color="#455A64", linestyle=":", linewidth=1.2, label="Luminal anoxia threshold (1.0 mmHg)")
    ax.axvline(100.0, color="#90A4AE", linestyle="--", linewidth=0.9, alpha=0.8)
    ax.text(102.5, 3.6, "Outer mucus\n(100-150 um)", fontsize=7.8, color="#546E7A", va="center")

    panel_specs = [
        (PRESET_BASELINE, "-", 2.0, "PR-A1 Neumann"),
        (PRESET_BASELINE_DTN, "--", 1.7, "PR-A1 + DtN"),
        (PRESET_LOCKED_HEALTHY, "-", 2.3, "Locked Stage-0 DtN"),
        (PRESET_ZONED_HEALTHY, "-.", 1.9, "Zoned 2-Layer DtN"),
    ]
    for name, ls, lw, base_lbl in panel_specs:
        p = _preset_by_name(name)
        y = analytic_po2_profile(p, z150, 150.0)
        short_lbl = f"{base_lbl} ({y[0]:.2f} -> {y[-1]:.2f} mmHg)"
        ax.plot(z150, y, color=PRESET_COLORS[name], linestyle=ls, linewidth=lw, label=short_lbl)

    zc_fv, po2_fv, _, _ = fv_steady_state(locked_healthy, 150.0, 4.0, face_extrapolated_robin=False)
    ax.scatter(
        zc_fv[::3], po2_fv[::3], s=22, facecolors="none", edgecolors=PRESET_COLORS[PRESET_LOCKED_HEALTHY],
        linewidths=1.1, zorder=5, label="GutIBM FV (dz=4 um, cell-center)",
    )
    ax.set_title("A. 150 um Dual-Zone Mucus O2 Profiles (Healthy)")
    ax.set_xlabel(XLABEL_Z_UM)
    ax.set_ylabel(YLABEL_PO2_MMHG)
    ax.set_xlim(0.0, 155.0)
    ax.set_ylim(0.0, 16.5)
    ax.grid(alpha=0.22, linewidth=0.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.3)


def _plot_panel_b(ax: object, locked_healthy: O2Preset) -> None:
    p_base = _preset_by_name(PRESET_BASELINE)
    for l_um, ls, alpha_v, lbl_s in [
        (60.0, ":", 0.95, "PR-A1 Neumann L=60 um"),
        (150.0, "--", 0.95, "PR-A1 Neumann L=150 um"),
        (500.0, "-", 0.55, "PR-A1 Neumann L=500 um"),
    ]:
        z_arr = np.linspace(0.0, min(l_um, 260.0), 261)
        ax.plot(
            z_arr, analytic_po2_profile(p_base, z_arr, l_um),
            color=PRESET_COLORS[PRESET_BASELINE], linestyle=ls, linewidth=1.8, alpha=alpha_v, label=lbl_s,
        )

    for l_um, marker, lbl_s in [
        (60.0, "o", "Locked DtN L=60 um (0.00% drift)"),
        (150.0, "s", "Locked DtN L=150 um (0.00% drift)"),
        (500.0, None, "Locked DtN L=500 um (reference)"),
    ]:
        z_arr = np.linspace(0.0, min(l_um, 260.0), 261)
        y_arr = analytic_po2_profile(locked_healthy, z_arr, l_um)
        if marker is None:
            ax.plot(z_arr, y_arr, color=PRESET_COLORS[PRESET_LOCKED_HEALTHY], linewidth=2.3, label=lbl_s)
        else:
            step = 15 if l_um < 100.0 else 25
            ax.scatter(
                z_arr[::step], y_arr[::step], s=26, marker=marker,
                color=PRESET_COLORS[PRESET_LOCKED_HEALTHY], zorder=5, label=lbl_s,
            )

    po2_base_60_0 = float(analytic_po2_profile(p_base, np.array([0.0]), 60.0)[0])
    po2_base_60_l = float(analytic_po2_profile(p_base, np.array([60.0]), 60.0)[0])
    po2_lock_200 = float(analytic_po2_profile(locked_healthy, np.array([200.0]), 500.0)[0])

    ax.axhline(10.0, color="#78909C", linestyle="--", linewidth=0.9)
    ax.axhline(1.0, color="#455A64", linestyle=":", linewidth=1.1)
    ax.axvline(200.0, color="#B0BEC5", linestyle=":", linewidth=0.9)
    ax.annotate(
        f"Locked DtN at 200 um:\n{po2_lock_200:.2f} mmHg (< 1.0 gate)",
        xy=(200.0, po2_lock_200), xytext=(178.0, 5.4),
        fontsize=7.5, color="#1565C0", ha="center",
        arrowprops={"arrowstyle": "->", "color": "#1565C0", "lw": 0.9},
    )
    ax.annotate(
        f"Cecal 60 um hyperoxia:\n{po2_base_60_0:.2f} -> {po2_base_60_l:.2f} mmHg",
        xy=(60.0, po2_base_60_l), xytext=(88.0, 20.5),
        fontsize=7.6, color="#B71C1C",
        arrowprops={"arrowstyle": "->", "color": "#B71C1C", "lw": 1.0},
    )
    ax.set_title("B. Domain-Height Invariance: Neumann vs Matched DtN")
    ax.set_xlabel(XLABEL_Z_UM)
    ax.set_ylabel(YLABEL_PO2_MMHG)
    ax.set_xlim(0.0, 265.0)
    ax.set_ylim(0.0, 24.5)
    ax.grid(alpha=0.22, linewidth=0.6)
    ax.legend(loc="center right", frameon=True, framealpha=0.92, fontsize=7.3)


def _plot_panel_c(ax: object, locked_healthy: O2Preset, z150: np.ndarray) -> None:
    p_abx = _preset_by_name(PRESET_ANTIBIOTIC)
    p_inf = _preset_by_name(PRESET_INFLAMED)
    om_hlth = outer_mucus_mean_po2(locked_healthy, 150.0, 100.0, 150.0)
    om_abx = outer_mucus_mean_po2(p_abx, 150.0, 100.0, 150.0)
    om_inf = outer_mucus_mean_po2(p_inf, 150.0, 100.0, 150.0)
    ax.axvspan(100.0, 150.0, color="#ECEFF1", alpha=0.85, label="Outer mucus zone (100-150 um)")
    for p_cur, lbl_s, ls in [
        (locked_healthy, f"Healthy DtN (outer mean {om_hlth:.2f} mmHg, 1.00x)", "-"),
        (p_abx, f"Antibiotic DtN (outer mean {om_abx:.2f} mmHg, {om_abx / om_hlth:.2f}x)", "--"),
        (p_inf, f"Inflamed DtN (outer mean {om_inf:.2f} mmHg, {om_inf / om_hlth:.2f}x)", "-."),
    ]:
        ax.plot(
            z150, analytic_po2_profile(p_cur, z150, 150.0),
            color=PRESET_COLORS[p_cur.name], linestyle=ls, linewidth=2.2, label=lbl_s,
        )
    ax.axhline(1.0, color="#455A64", linestyle=":", linewidth=1.1)
    ax.set_title("C. Outer-Mucus Oxygenation: Healthy vs Dysbiosis")
    ax.set_xlabel(XLABEL_Z_UM)
    ax.set_ylabel(YLABEL_PO2_MMHG)
    ax.set_xlim(0.0, 155.0)
    ax.set_ylim(0.0, 40.0)
    ax.grid(alpha=0.22, linewidth=0.6)
    ax.legend(loc="center left", frameon=True, framealpha=0.92, fontsize=7.4)


def _plot_panel_d(ax: object, locked_healthy: O2Preset) -> None:
    dz_tr = 5.0e-6
    nz_tr = 30
    dt_tr = 60.0
    vbf_tr = build_vbf_sink_array(locked_healthy, nz_tr, dz_tr)
    alpha_tr = D_O2 * dt_tr / (dz_tr * dz_tr)
    beta_b = locked_healthy.k_transfer * dt_tr / dz_tr
    beta_t = locked_healthy.k_out * dt_tr / dz_tr
    a_t = np.full(nz_tr, -alpha_tr)
    c_t = np.full(nz_tr, -alpha_tr)
    b_t = 1.0 + 2.0 * alpha_tr + vbf_tr * dt_tr
    a_t[0] = 0.0
    b_t[0] = 1.0 + alpha_tr + beta_b + vbf_tr[0] * dt_tr
    c_t[-1] = 0.0
    b_t[-1] = 1.0 + alpha_tr + beta_t + vbf_tr[-1] * dt_tr

    steps_t = np.arange(0, 16)
    times_min = steps_t * dt_tr / 60.0
    c_from0 = np.zeros(nz_tr)
    c_from_hi = np.full(nz_tr, C_TISSUE)
    apical_0, distal_0, apical_hi, distal_hi = [], [], [], []
    for _ in steps_t:
        apical_0.append(c_from0[0] * MMHG_PER_MOL_M3)
        distal_0.append(c_from0[-1] * MMHG_PER_MOL_M3)
        apical_hi.append(c_from_hi[0] * MMHG_PER_MOL_M3)
        distal_hi.append(c_from_hi[-1] * MMHG_PER_MOL_M3)
        r0 = c_from0.copy()
        r0[0] += beta_b * C_TISSUE
        c_from0 = solve_tridiagonal(a_t, b_t, c_t, r0)
        rh = c_from_hi.copy()
        rh[0] += beta_b * C_TISSUE
        c_from_hi = solve_tridiagonal(a_t, b_t, c_t, rh)

    ax.plot(times_min, apical_0, color="#1565C0", marker="o", markersize=3.5, linewidth=1.8, label="z=2.5 um from C(0)=0")
    ax.plot(times_min, distal_0, color="#42A5F5", marker="s", markersize=3.5, linewidth=1.6, linestyle="--", label="z=147.5 um from C(0)=0")
    ax.plot(times_min, apical_hi, color="#2E7D32", marker="^", markersize=3.5, linewidth=1.8, label="z=2.5 um from C(0)=42 mmHg")
    ax.plot(times_min, distal_hi, color="#66BB6A", marker="v", markersize=3.5, linewidth=1.6, linestyle="--", label="z=147.5 um from C(0)=42 mmHg")
    ax.axhline(0.0, color="#212121", linewidth=0.9)
    ax.text(
        7.5, 22.0,
        "M-matrix implicit solve (dt = 60 s):\n0 negative O2 excursions\nConverged < 2 min (< 1e-12 rel L2 at 200 steps)",
        fontsize=7.8, color="#1B5E20",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#E8F5E9", "edgecolor": "#81C784", "lw": 0.8},
    )
    ax.set_title("D. Transient Implicit Convergence (L=150 um, dz=5 um)")
    ax.set_xlabel("Simulation time t (min)")
    ax.set_ylabel(YLABEL_PO2_MMHG)
    ax.set_xlim(0.0, 15.2)
    ax.set_ylim(-0.5, 44.0)
    ax.grid(alpha=0.22, linewidth=0.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.3)


def _generate_comparison_figure(
    locked_healthy: O2Preset, png_path: Path, svg_path: Path
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=300)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()
    z150 = np.linspace(0.0, 150.0, 301)

    _plot_panel_a(ax_a, locked_healthy, z150)
    _plot_panel_b(ax_b, locked_healthy)
    _plot_panel_c(ax_c, locked_healthy, z150)
    _plot_panel_d(ax_d, locked_healthy)

    fig.tight_layout(pad=1.6)
    fig.savefig(png_path, dpi=300)
    fig.savefig(svg_path)
    plt.close(fig)
    print(f"Saved figure: {png_path} and {svg_path}")


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    csv_path = out_dir / "o2_bvp_verification_summary.csv"
    png_path = out_dir / "o2_profile_comparison.png"
    svg_path = out_dir / "o2_profile_comparison.svg"

    locked_healthy = _preset_by_name(PRESET_LOCKED_HEALTHY)
    healthy_outer_mean = outer_mucus_mean_po2(locked_healthy, 150.0, 100.0, 150.0)
    healthy_150_val = float(analytic_po2_profile(locked_healthy, np.array([150.0]), 150.0)[0])

    print("=" * 98)
    print("GutIBM Stage 0 1D O2 BVP Analytical & Finite-Volume Verification Summary")
    print("=" * 98)

    rows = _run_verification_sweep(healthy_outer_mean, healthy_150_val)
    _write_summary_csv(csv_path, rows)
    _print_summary_tables(rows, healthy_outer_mean)
    print(f"\nSaved CSV ({len(rows)} rows): {csv_path}")
    _generate_comparison_figure(locked_healthy, png_path, svg_path)


if __name__ == "__main__":
    main()
