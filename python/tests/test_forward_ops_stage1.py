"""Stage 1 PR-C2 forward_ops tests (C2-04 through C2-07)."""

from __future__ import annotations

import importlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
import pytest

from gut_ibm_tools.forward_ops import (
    capabilities,
    hierarchy,
    layer3_ecology_ops,
    lean_snapshot,
    units,
)
from gut_ibm_tools.forward_ops.capabilities import (
    build_forward_ops_capability_summary,
)
from gut_ibm_tools.forward_ops.hierarchy import (
    HierarchySpec,
    export_layer3_luminal_lineages,
    export_layer3_stool_lineages,
    read_layer3_stool_compartment,
    score_long07_dual_taylor_law,
)
from gut_ibm_tools.forward_ops.layer3_ecology_ops import (
    score_col04_paired_advantage,
    score_host_eco01_porcine_amova,
    score_kin_col09_sos_induction_fraction,
    score_kin_col10_csr_dynamics,
    score_kin_col11_luminal_toxin_persistence,
    score_tr12_turnover_gradient,
)
from gut_ibm_tools.forward_ops.lean_snapshot import (
    AGENT_RECORD_DTYPE,
    LATTICE_PATCH_DTYPE,
    score_lean_snapshot_spat08_spat09_spat03,
)
from gut_ibm_tools.forward_ops.units import (
    AssayUnit,
    SampleMatrix,
    TargetScope,
    convert_depth_resolved_mucus_16s,
)


def _write_v4_checkpoint(
    path: Path,
    *,
    lumen_counts: dict[int, float],
    stool_records: list[tuple[int, int, float, float]],
    window_start_s: float = 0.0,
    window_end_s: float = 86400.0,
    include_stool: bool = True,
    format_version: int = 4,
    pre_v4_unallocated_exports: float = 0.0,
) -> Path:
    with h5py.File(path, "w") as h5:
        h5["format_version"] = np.int64(format_version)
        lumen = h5.create_group("regions/2/lumen")
        lumen["n_lineages"] = np.int64(len(lumen_counts))
        lumen["lineage_ids"] = np.asarray(list(lumen_counts.keys()), dtype=np.int64)
        lumen["counts"] = np.asarray(list(lumen_counts.values()), dtype=np.float64)
        if include_stool:
            stool = h5.create_group("stool")
            stool["n_lineages"] = np.int64(len(stool_records))
            stool["lineage_ids"] = np.asarray([r[0] for r in stool_records], dtype=np.int64)
            stool["lineage_strain_ids"] = np.asarray([r[1] for r in stool_records], dtype=np.int64)
            stool["window_counts"] = np.asarray([r[2] for r in stool_records], dtype=np.float64)
            stool["cum_counts"] = np.asarray([r[3] for r in stool_records], dtype=np.float64)
            stool["window_start_s"] = np.float64(window_start_s)
            stool["window_end_s"] = np.float64(window_end_s)
            stool["total_stool_exports"] = np.float64(
                sum(r[3] for r in stool_records) + pre_v4_unallocated_exports
            )
            stool["pre_v4_unallocated_exports"] = np.float64(pre_v4_unallocated_exports)
    return path


class TestC204StoolFluxAndDualTaylorLaw:
    """C2-04: format_version 3/4 compatibility, /stool/ export, and LONG-07 Taylor law."""

    def test_luminal_lineage_reader_accepts_v3_and_v4(self, tmp_path: Path) -> None:
        p3 = _write_v4_checkpoint(
            tmp_path / "v3.h5",
            lumen_counts={10: 60.0, 20: 40.0},
            stool_records=[],
            include_stool=False,
            format_version=3,
        )
        p4 = _write_v4_checkpoint(
            tmp_path / "v4.h5",
            lumen_counts={10: 30.0, 30: 70.0},
            stool_records=[(10, 1, 5.0, 15.0)],
            include_stool=True,
            format_version=4,
        )
        paths = np.empty((1, 1, 2), dtype=object)
        paths[0, 0, 0] = p3
        paths[0, 0, 1] = p4
        spec = HierarchySpec(
            1,
            1,
            2,
            matrix=SampleMatrix.LUMEN,
            sample_kind="lumen_checkpoint",
            unit=AssayUnit.LINEAGE_FRACTION,
            target_scope=TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE,
        )
        ids, samples = export_layer3_luminal_lineages(paths, spec, region=2)
        assert ids == (10, 20, 30)
        np.testing.assert_allclose(samples[0].true_counts, [60.0, 40.0, 0.0])
        np.testing.assert_allclose(samples[1].true_counts, [30.0, 0.0, 70.0])

    def test_export_layer3_stool_lineages_window_cumulative_and_strain_aggregation(
        self, tmp_path: Path
    ) -> None:
        # Two lineages share strain_id=1 to verify strain-level aggregation.
        p0 = _write_v4_checkpoint(
            tmp_path / "day1.h5",
            lumen_counts={101: 500.0},
            stool_records=[(101, 1, 80.0, 80.0), (102, 1, 20.0, 20.0), (201, 2, 100.0, 100.0)],
            window_start_s=0.0,
            window_end_s=86400.0,
        )
        p1 = _write_v4_checkpoint(
            tmp_path / "day2.h5",
            lumen_counts={101: 400.0},
            stool_records=[(101, 1, 10.0, 90.0), (201, 2, 30.0, 130.0)],
            window_start_s=86400.0,
            window_end_s=172800.0,
        )

        rec = read_layer3_stool_compartment(p0)
        assert rec["window_duration_s"] == pytest.approx(86400.0)
        assert rec["total_stool_exports"] == pytest.approx(200.0)

        paths = np.empty((1, 1, 2), dtype=object)
        paths[0, 0, 0] = p0
        paths[0, 0, 1] = p1
        spec = HierarchySpec(
            1,
            1,
            2,
            matrix=SampleMatrix.FECES,
            sample_kind="fecal_pellet",
            unit=AssayUnit.LINEAGE_FRACTION,
            target_scope=TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE,
        )
        win = export_layer3_stool_lineages(paths, spec, mode="window")
        assert win["lineage_ids"] == (101, 102, 201)
        assert win["lineage_strain_ids"] == (1, 1, 2)
        np.testing.assert_allclose(win["samples"][0].true_counts, [80.0, 20.0, 100.0])
        np.testing.assert_allclose(win["samples"][1].true_counts, [10.0, 0.0, 30.0])
        np.testing.assert_allclose(win["samples"][1].true_fractions, [0.25, 0.0, 0.75])

        cum = export_layer3_stool_lineages(paths, spec, mode="cumulative")
        np.testing.assert_allclose(cum["samples"][1].true_counts, [90.0, 0.0, 130.0])

        strain_spec = HierarchySpec(
            1,
            1,
            2,
            matrix=SampleMatrix.FECES,
            sample_kind="fecal_pellet",
            unit=AssayUnit.STRAIN_FRACTION,
            target_scope=TargetScope.STRAIN_WITHIN_E_COLI,
        )
        by_strain = export_layer3_stool_lineages(
            paths, strain_spec, mode="window", aggregate_by="strain"
        )
        assert by_strain["lineage_ids"] == (1, 2)
        np.testing.assert_allclose(by_strain["samples"][0].true_counts, [100.0, 100.0])
        np.testing.assert_allclose(by_strain["samples"][1].true_counts, [10.0, 30.0])

    def test_stool_reader_fails_closed_on_v3_or_missing_stool_group(self, tmp_path: Path) -> None:
        v3 = _write_v4_checkpoint(
            tmp_path / "v3_no_stool.h5",
            lumen_counts={1: 10.0},
            stool_records=[],
            include_stool=False,
            format_version=3,
        )
        with pytest.raises(ValueError, match="format_version=4"):
            read_layer3_stool_compartment(v3)

        v4_missing = _write_v4_checkpoint(
            tmp_path / "v4_no_stool.h5",
            lumen_counts={1: 10.0},
            stool_records=[],
            include_stool=False,
            format_version=4,
        )
        with pytest.raises(ValueError, match="missing the /stool/ group"):
            read_layer3_stool_compartment(v4_missing)

    def test_stool_export_rejects_mismatched_spec_and_partial_v3_history(
        self, tmp_path: Path
    ) -> None:
        p0 = _write_v4_checkpoint(
            tmp_path / "partial_v3_restart.h5",
            lumen_counts={101: 200.0},
            stool_records=[(101, 1, 40.0, 40.0), (102, 1, 10.0, 10.0), (201, 2, 50.0, 50.0)],
            window_start_s=86400.0,
            window_end_s=172800.0,
            pre_v4_unallocated_exports=500.0,
        )
        paths = np.empty((1, 1, 1), dtype=object)
        paths[0, 0, 0] = p0

        # Devin #4: default HierarchySpec (STRAIN_FRACTION / STRAIN_WITHIN_E_COLI)
        # must fail closed for aggregate_by='lineage' and succeed for aggregate_by='strain'.
        default_spec = HierarchySpec(1, 1, 1)
        with pytest.raises(ValueError, match="LINEAGE_FRACTION"):
            export_layer3_stool_lineages(paths, default_spec, mode="window")
        by_strain = export_layer3_stool_lineages(
            paths, default_spec, mode="window", aggregate_by="strain"
        )
        assert by_strain["lineage_ids"] == (1, 2)
        np.testing.assert_allclose(by_strain["samples"][0].true_counts, [50.0, 50.0])

        # Conversely, lineage spec must fail closed for aggregate_by='strain'.
        lineage_spec = HierarchySpec(
            1,
            1,
            1,
            matrix=SampleMatrix.FECES,
            sample_kind="fecal_pellet",
            unit=AssayUnit.LINEAGE_FRACTION,
            target_scope=TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE,
        )
        with pytest.raises(ValueError, match="STRAIN_FRACTION"):
            export_layer3_stool_lineages(
                paths, lineage_spec, mode="window", aggregate_by="strain"
            )

        # Mixed unit/target_scope must also fail closed in both aggregation modes.
        mixed_spec = HierarchySpec(
            1,
            1,
            1,
            matrix=SampleMatrix.FECES,
            sample_kind="fecal_pellet",
            unit=AssayUnit.LINEAGE_FRACTION,
            target_scope=TargetScope.STRAIN_WITHIN_E_COLI,
        )
        with pytest.raises(ValueError, match="LINEAGE_WITHIN_ENTEROBACTERIACEAE"):
            export_layer3_stool_lineages(paths, mixed_spec, mode="window", aggregate_by="lineage")

        # Devin #1: partial v3 history fails closed in cumulative mode unless opted in,
        # while window mode remains valid.
        win = export_layer3_stool_lineages(paths, lineage_spec, mode="window")
        assert win["lineage_ids"] == (101, 102, 201)
        with pytest.raises(ValueError, match="pre-v4 unallocated stool exports"):
            export_layer3_stool_lineages(paths, lineage_spec, mode="cumulative")
        cum_opt_in = export_layer3_stool_lineages(
            paths, lineage_spec, mode="cumulative", allow_partial_v3_history=True
        )
        np.testing.assert_allclose(cum_opt_in["samples"][0].true_counts, [40.0, 10.0, 50.0])

    def test_dual_absolute_and_simplex_taylor_law_long07(self) -> None:
        rng = np.random.default_rng(42)
        means = np.array([1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6])
        # Gamma fluctuations with constant CV -> exact theoretical absolute slope beta = 2.0
        shape = 4.0
        mat = np.column_stack([rng.gamma(shape, m / shape, size=200) for m in means])
        res = score_long07_dual_taylor_law(mat, min_positive_timepoints=20)
        assert res["target_ids"] == ["LONG-07"]
        assert res["absolute"]["n_taxa_fitted"] == 5
        assert res["absolute"]["slope_beta"] == pytest.approx(2.0, abs=0.15)
        assert res["absolute"]["r_squared"] > 0.98
        # Simplex projection bends the dominant taxon variance down relative to absolute counts.
        assert res["simplex"]["slope_beta"] < res["absolute"]["slope_beta"]
        assert res["delta_slope_simplex_minus_absolute"] < 0.0

        bad = mat.copy()
        bad[0, :] = 0.0
        with pytest.raises(ValueError, match="positive total abundance"):
            score_long07_dual_taylor_law(bad)


class TestC205DepthResolvedMucus16S:
    """C2-05: non-degenerate MUC-16S-05 depth-resolved superficial/deep ratio."""

    def test_depth_resolved_mucus_16s_non_degenerate_ratio_and_fail_closed(self) -> None:
        res = convert_depth_resolved_mucus_16s(
            inner_cells=1.0e4,
            outer_cells=9.0e4,
            flora_inner=1.0e7,
            flora_outer=2.0e7,
            operon_copy_number=7.0,
            flora_operon_copy_number=4.2,
            label="descending",
        )
        deep_expected = 100.0 * (1.0e4 * 7.0) / (1.0e4 * 7.0 + 1.0e7 * 4.2)
        sup_expected = 100.0 * (9.0e4 * 7.0) / (9.0e4 * 7.0 + 2.0e7 * 4.2)
        ratio_expected = sup_expected / deep_expected

        assert float(res["deep_relative_abundance_percent"].value) == pytest.approx(deep_expected)
        assert float(res["superficial_relative_abundance_percent"].value) == pytest.approx(sup_expected)
        assert float(res["superficial_to_deep_ratio"].value) == pytest.approx(ratio_expected)
        assert float(res["superficial_to_deep_ratio"].value) > 4.0
        assert res["superficial_to_deep_ratio"].unit == AssayUnit.SUPERFICIAL_TO_DEEP_RATIO
        assert res["superficial_to_deep_ratio"].provenance is not None
        assert res["superficial_to_deep_ratio"].provenance.target_ids == ("MUC-16S-05",)

        with pytest.raises(ValueError, match="strictly positive"):
            convert_depth_resolved_mucus_16s(0.0, 1.0e4, 1.0e6, 1.0e6)
        with pytest.raises(ValueError, match="total 16S weighted reads"):
            convert_depth_resolved_mucus_16s(0.0, 1.0e4, 0.0, 1.0e6)
        with pytest.raises(ValueError, match="total 16S weighted reads"):
            convert_depth_resolved_mucus_16s(1.0e3, 0.0, 1.0e6, 0.0)


class TestC206LeanSnapshotCapabilities:
    """C2-06: SPAT-08/09/03 lean snapshot scoring activation."""

    def test_lean_snapshot_scores_spat08_spat09_spat03_end_to_end(self) -> None:
        rng = np.random.default_rng(7)
        n_agents = 36
        agents = np.zeros(n_agents, dtype=AGENT_RECORD_DTYPE)
        agents["patch_id"] = np.arange(n_agents) % 4
        agents["x_um"] = rng.uniform(5.0, 45.0, size=n_agents)
        agents["y_um"] = rng.uniform(5.0, 45.0, size=n_agents)
        # 30 agents in outer mucus (z >= 50 um) and 6 in inner mucus (z < 50 um)
        agents["z_um"] = np.concatenate(
            [rng.uniform(5.0, 45.0, size=6), rng.uniform(85.0, 145.0, size=30)]
        )
        agents["mu_realized_per_s"] = 3.0e-4

        lattice = np.zeros(16, dtype=LATTICE_PATCH_DTYPE)
        for idx in range(16):
            lattice[idx]["patch_id"] = idx
            lattice[idx]["ix"] = idx % 4
            lattice[idx]["iy"] = idx // 4
            lattice[idx]["n_outer_c"] = 8 if (idx % 4) < 2 else 0
            lattice[idx]["n_inner_c"] = 2 if (idx % 4) < 2 else 0

        snap = {
            "agents": agents,
            "lattice_summary": lattice,
            "metadata": {
                "patch_width_um": 50.0,
                "patch_height_um": 50.0,
                "grid_nx": 4,
                "grid_ny": 4,
            },
        }
        out = score_lean_snapshot_spat08_spat09_spat03(snap, rng=np.random.default_rng(11))
        assert out["target_ids"] == ["SPAT-08", "SPAT-09", "SPAT-03"]
        assert out["spat09_sterile_inner_mucus_depth_um"] == pytest.approx(
            float(np.min(agents["z_um"]))
        )
        assert out["spat09_frac_outside_inner_50um"] == pytest.approx(30.0 / 36.0)
        assert out["spat08_gt_outer_inner_ratio"] > 2.0
        assert out["spat03_lattice_occupancy_frac"] == pytest.approx(0.5)
        assert math.isfinite(out["spat03_morans_i"])

    def test_spat09_sterile_inner_mucus_depth_distinguishes_penetration_depths(
        self,
    ) -> None:
        def _make_snap(z_values: list[float]) -> dict[str, object]:
            agents = np.zeros(len(z_values), dtype=AGENT_RECORD_DTYPE)
            if z_values:
                agents["patch_id"] = 0
                agents["x_um"] = 25.0
                agents["y_um"] = 25.0
                agents["z_um"] = np.asarray(z_values, dtype=np.float32)
                agents["mu_realized_per_s"] = 3.0e-4
            return {
                "agents": agents,
                "lattice_summary": np.zeros(4, dtype=LATTICE_PATCH_DTYPE),
                "metadata": {
                    "patch_width_um": 50.0,
                    "patch_height_um": 50.0,
                    "grid_nx": 2,
                    "grid_ny": 2,
                },
            }

        snap_55 = _make_snap([55.0, 90.0, 120.0])
        snap_80 = _make_snap([80.0, 110.0, 130.0])
        snap_empty = _make_snap([])

        out_55 = score_lean_snapshot_spat08_spat09_spat03(
            snap_55, rng=np.random.default_rng(1)
        )
        out_80 = score_lean_snapshot_spat08_spat09_spat03(
            snap_80, rng=np.random.default_rng(1)
        )
        out_empty = score_lean_snapshot_spat08_spat09_spat03(
            snap_empty, rng=np.random.default_rng(1)
        )

        # Both snapshots are 100% outside the 50 um cutoff, but sterile depth separates them.
        assert out_55["spat09_frac_outside_inner_50um"] == pytest.approx(1.0)
        assert out_80["spat09_frac_outside_inner_50um"] == pytest.approx(1.0)
        assert out_55["spat09_sterile_inner_mucus_depth_um"] == pytest.approx(55.0)
        assert out_80["spat09_sterile_inner_mucus_depth_um"] == pytest.approx(80.0)
        assert out_empty["spat09_sterile_inner_mucus_depth_um"] == pytest.approx(150.0)

        entries = {
            e["target_id"]: e
            for e in build_forward_ops_capability_summary()["targets"]
        }
        assert entries["SPAT-09"]["required_unit"] == "sterile_inner_mucus_depth"
        assert entries["SPAT-09"]["operator_function"] == "score_lean_snapshot_spat08_spat09_spat03"


class TestC207Layer3EcologyOperatorsAndCapabilities:
    """C2-07: TR-12, HOST-ECO-01, KIN-COL-09/10/11, COL-04 & 24/32 capability reconciliation."""

    def test_tr12_turnover_gradient(self) -> None:
        res = score_tr12_turnover_gradient(
            host_transit_h=[1.5, 3.0, 5.5, 18.0, 36.0],
            producer_frequencies=[0.05, 0.12, 0.31, 0.42, 0.50],
        )
        assert res["target_ids"] == ["TR-12"]
        assert res["spearman_rho"] == pytest.approx(1.0)
        assert res["monotone_positive_gradient"] is True
        assert res["switch_delta_slow_minus_fast"] > 0.25

        with pytest.raises(ValueError, match="length >= 3"):
            score_tr12_turnover_gradient([1.0, 2.0], [0.1, 0.2])
        with pytest.raises(ValueError, match="in \\[0, 1\\]"):
            score_tr12_turnover_gradient([1.0, 2.0, 3.0], [0.1, 1.2, 0.3])

    def test_host_eco01_porcine_amova(self) -> None:
        # 4 hosts x 3 regions x 3 strains with strong regional differentiation and ColE2 gradient
        counts = np.array([
            [[80, 15, 5], [40, 40, 20], [15, 25, 60]],
            [[75, 20, 5], [45, 35, 20], [20, 20, 60]],
            [[85, 10, 5], [38, 42, 20], [10, 30, 60]],
            [[78, 17, 5], [42, 38, 20], [18, 22, 60]],
        ], dtype=np.float64)
        res = score_host_eco01_porcine_amova(counts, producer_indices=(2,))
        assert res["target_ids"] == ["HOST-ECO-01"]
        assert res["regional_amova_variance_pct"] > 50.0
        assert res["proximal_to_distal_producer_delta"] > 0.50

        with pytest.raises(ValueError, match="positive total strain counts"):
            bad = counts.copy()
            bad[0, 1, :] = 0.0
            score_host_eco01_porcine_amova(bad)

    def test_kin_col09_sos_induction_proxy(self) -> None:
        res = score_kin_col09_sos_induction_fraction(
            sos_lysis_deaths=150.0,
            producer_cell_seconds=1.0e8,
            basal_sos_rate_per_s=1.0e-6,
        )
        assert res["target_ids"] == ["KIN-COL-09"]
        assert res["effective_sos_lysis_rate_per_s"] == pytest.approx(1.5e-6)
        assert res["fold_above_basal"] == pytest.approx(1.5)
        assert "sos_lysis_rate_proxy" in res["proxy_scope"]

        res2 = score_kin_col09_sos_induction_fraction(
            sos_lysis_deaths=[50.0, 100.0],
            producer_cells=[5.0e4, 5.0e4],
            dt_s=1000.0,
        )
        assert res2["effective_sos_lysis_rate_per_s"] == pytest.approx(1.5e-6)

        with pytest.raises(ValueError, match="strictly positive"):
            score_kin_col09_sos_induction_fraction(10.0, 0.0)

    def test_kin_col10_csr_dynamics(self) -> None:
        t_days = np.linspace(0.0, 210.0, 22)
        c = np.full_like(t_days, 300.0)
        s = np.full_like(t_days, 140.0)
        r = np.full_like(t_days, 560.0)
        res = score_kin_col10_csr_dynamics(t_days, c, s, r)
        assert res["target_ids"] == ["KIN-COL-10"]
        assert res["terminal_c_fraction"] == pytest.approx(0.30)
        assert res["terminal_r_over_rs"] == pytest.approx(0.80)
        assert res["c_within_empirical_bounds"] is True
        assert res["r_over_rs_meets_target"] is True
        assert res["producer_collapsed"] is False

        with pytest.raises(ValueError, match="no timepoints fall within"):
            score_kin_col10_csr_dynamics(np.array([0.0, 10.0, 20.0]), [10, 10, 10], [10, 10, 10], [10, 10, 10])

    def test_kin_col11_luminal_toxin_persistence(self) -> None:
        k_decay = 2.5e-4
        t_s = np.arange(0.0, 7200.0, 600.0)
        conc = 1.0e-7 * np.exp(-k_decay * t_s)
        res = score_kin_col11_luminal_toxin_persistence(t_s, conc)
        assert res["target_ids"] == ["KIN-COL-11"]
        assert res["decay_rate_per_s"] == pytest.approx(k_decay, rel=1e-9)
        assert res["half_life_min"] == pytest.approx(math.log(2.0) / k_decay / 60.0, rel=1e-9)
        assert res["meets_persistence_threshold"] is True
        assert res["r_squared"] == pytest.approx(1.0)

        with pytest.raises(ValueError, match="positive first-order decay rate"):
            score_kin_col11_luminal_toxin_persistence(t_s, np.full_like(t_s, 1.0e-7))
        with pytest.raises(ValueError, match="constant"):
            score_kin_col11_luminal_toxin_persistence([0.0, 60.0, 120.0], [1.0e-7, 1.0e-7, 1.0e-7])
        with pytest.raises(ValueError, match="positive first-order decay rate"):
            score_kin_col11_luminal_toxin_persistence([0.0, 60.0, 120.0], [1.0e-7, 2.0e-7, 3.0e-7])

    def test_col04_paired_advantage(self) -> None:
        res = score_col04_paired_advantage(
            producer_abundances=[2.0e7, 1.8e7, 2.2e7],
            kill_null_abundances=[1.0e7, 1.0e7, 1.0e7],
        )
        assert res["target_ids"] == ["COL-04"]
        assert res["median_log10_decades"] == pytest.approx(math.log10(2.0))
        assert res["positive_advantage"] is True

        with pytest.raises(ValueError, match="strictly positive"):
            score_col04_paired_advantage([0.0, 1.0], [1.0, 1.0])

    def test_capabilities_exact_24_of_32_evaluable_and_zero_miswired_czi(self) -> None:
        summary = build_forward_ops_capability_summary()
        assert summary["summary"]["total_held_out_targets"] == 32
        assert summary["summary"]["evaluable_targets"] == 24
        assert summary["summary"]["protocol_capped_targets"] == 8
        assert summary["summary"]["evaluable_fraction"] == pytest.approx(0.75)
        assert summary["summary"]["miswired_czi_operators"] == 0
        assert summary["summary"]["meets_50pct_gate"] is True

        entries = {entry["target_id"]: entry for entry in summary["targets"]}
        expected_capped = {
            "SPAT-04",
            "SPAT-05",
            "SPAT-DS-01",
            "SPAT-DS-02",
            "COL-01",
            "COL-05",
            "COL-06",
            "HOST-ECO-02",
        }
        actual_capped = {tid for tid, e in entries.items() if not e["evaluable"]}
        assert actual_capped == expected_capped

        # Verify SPAT-DS-01/02 are completely unwired from convert_mucus_strata
        for czi_id in ("SPAT-DS-01", "SPAT-DS-02"):
            assert entries[czi_id]["evaluable"] is False
            assert entries[czi_id]["operator_module"] is None
            assert entries[czi_id]["operator_function"] is None

        # Verify newly activated targets point to valid importable callables
        for tid in (
            "SPAT-08",
            "SPAT-09",
            "SPAT-03",
            "MUC-16S-05",
            "TR-12",
            "HOST-ECO-01",
            "COL-04",
            "KIN-COL-09",
            "KIN-COL-10",
            "KIN-COL-11",
        ):
            assert entries[tid]["evaluable"] is True
            mod = importlib.import_module(entries[tid]["operator_module"])
            assert callable(getattr(mod, entries[tid]["operator_function"]))

        # Verify committed capability_summary.json matches runtime builder verbatim
        tracked_json = (
            Path(capabilities.__file__).resolve().parent / "capability_summary.json"
        )
        assert json.loads(tracked_json.read_text(encoding="utf-8")) == summary

        # Verify zero stale PR #529/#530/#543 strings
        raw_cap = Path(capabilities.__file__).read_text(encoding="utf-8")
        for stale in ("PR #529", "PR #530", "PR #543"):
            assert stale not in raw_cap

        # Verify package exports
        assert hierarchy is not None
        assert units is not None
        assert lean_snapshot is not None
        assert layer3_ecology_ops is not None
