"""Synthetic validation of modular assay forward operators (ADV-009/010/014)."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from gut_ibm_tools import GutIBMData, fish_observation, forward_ops
from gut_ibm_tools.forward_ops.detection import (
    DetectionKind,
    SelectivePlatingAssay,
    apply_sequencing_relative_abundance_lod,
    observe_amplicon_sequencing,
    observe_qpcr_copies,
    observe_selective_cfu_plating,
)
from gut_ibm_tools.forward_ops.hierarchy import (
    HierarchySpec,
    apply_amplicon_sequencing_to_hierarchy,
    export_hierarchical_samples,
    export_layer3_luminal_lineages,
    hierarchical_detection_summary,
)
from gut_ibm_tools.forward_ops.microscopy import (
    OpticalSectioningConfig,
    SegmentationConfig,
    object_centroids_m,
    optical_transform_summary,
    render_optical_z_stack,
    segment_optical_slice,
)
from gut_ibm_tools.forward_ops.units import (
    AssayQuantity,
    AssayUnit,
    IncompatibleDenominatorError,
    SampleMatrix,
    TargetScope,
    pool_quantities,
    relative_abundance_fraction,
)


def _pair_positions(separation_um: float, *, fov_um: float) -> np.ndarray:
    center = fov_um / 2.0
    return np.array([
        [center - separation_um / 2.0, center, 0.0],
        [center + separation_um / 2.0, center, 0.0],
    ]) * 1e-6


def _optical_pair_count(
    separation_um: float,
    *,
    sigma_nm: float,
    fov_um: float,
) -> int:
    positions = _pair_positions(separation_um, fov_um=fov_um)
    acquisition = OpticalSectioningConfig(
        xy_bounds_m=((0.0, fov_um * 1e-6), (0.0, fov_um * 1e-6)),
        z_centers_m=(0.0,),
        image_size_px=(256, 256),
        psf_sigma_xy_m=sigma_nm * 1e-9,
        psf_sigma_z_m=500e-9,
        autofluorescence=0.0,
        read_noise_std=0.0,
        add_noise=False,
    )
    stack = render_optical_z_stack(positions, np.ones(2), acquisition)
    segmented = segment_optical_slice(
        stack.slices[0],
        SegmentationConfig(threshold_std=1.0, min_distance_px=3, min_size_px=1),
    )
    return segmented.count


def _crypt_scale_clusters() -> np.ndarray:
    offsets = (np.arange(5) - 2) * 0.8e-6
    points = []
    for center_x in (25e-6, 175e-6):
        for offset_x in offsets:
            for offset_y in offsets:
                points.append([center_x + offset_x, 100e-6 + offset_y, 0.0])
    return np.asarray(points, dtype=np.float64)


class TestMicroscopyForwardModel:
    """ADV-010: optical z-slices, PSF blur, and watershed merging."""

    def test_psf_separation_sweep_merges_subresolution_pairs(self) -> None:
        separations = [0.05, 0.10, 0.15, 0.20, 0.50, 1.00]
        counts = [
            _optical_pair_count(separation, sigma_nm=100.0, fov_um=5.0)
            for separation in separations
        ]

        assert counts == sorted(counts)
        assert counts[0] == 1
        assert counts[-1] == 2
        assert counts[-1] > counts[0]

    def test_super_resolution_recovers_pair_merged_by_widefield(self) -> None:
        widefield = _optical_pair_count(0.10, sigma_nm=100.0, fov_um=5.0)
        superres = _optical_pair_count(0.10, sigma_nm=25.0, fov_um=2.0)

        assert widefield == 1
        assert superres == 2

    def test_axial_psf_attenuates_out_of_focus_emitters(self) -> None:
        positions = np.array([
            [2.5e-6, 2.5e-6, 0.0],
            [2.5e-6, 2.5e-6, 5.0e-6],
        ])
        acquisition = OpticalSectioningConfig(
            xy_bounds_m=((0.0, 5e-6), (0.0, 5e-6)),
            z_centers_m=(0.0, 2.5e-6, 5.0e-6),
            image_size_px=(96, 96),
            psf_sigma_xy_m=100e-9,
            psf_sigma_z_m=500e-9,
            autofluorescence=0.0,
            read_noise_std=0.0,
            add_noise=False,
        )
        stack = render_optical_z_stack(positions, np.ones(2), acquisition)
        maxima = np.max(stack.slices, axis=(1, 2))

        assert maxima[1] < maxima[0] * 0.01
        assert maxima[1] < maxima[2] * 0.01
        assert maxima[0] == pytest.approx(maxima[2], rel=1e-9)

    def test_crypt_scale_clusters_survive_optics_at_150um_spacing(self) -> None:
        positions = _crypt_scale_clusters()
        acquisition = OpticalSectioningConfig(
            xy_bounds_m=((0.0, 200e-6), (0.0, 200e-6)),
            z_centers_m=(0.0,),
            image_size_px=(128, 128),
            autofluorescence=0.0,
            read_noise_std=0.0,
            add_noise=False,
        )
        stack = render_optical_z_stack(positions, np.ones(len(positions)), acquisition)
        segmented = segment_optical_slice(
            stack.slices[0],
            SegmentationConfig(
                threshold_std=1.0,
                min_dynamic_fraction=0.5,
                min_distance_px=10,
                min_size_px=2,
            ),
        )
        centroids = object_centroids_m(segmented, acquisition)

        assert segmented.count == 2
        separation = float(np.linalg.norm(centroids[0] - centroids[1]))
        assert separation == pytest.approx(150e-6, abs=2e-6)

    def test_fish_snr_output_composes_with_optical_sectioning(self) -> None:
        positions = np.array([
            [2.0e-6, 2.0e-6, 0.0],
            [3.0e-6, 3.0e-6, 5.0e-6],
        ])
        lineage = {"num_bi_loci": np.array([2, 2], dtype=np.int32)}
        genome = {"has_conjugative_plasmid": np.ones(2, dtype=np.int32)}
        fish = fish_observation.simulate_fish_observation(
            positions,
            fish_observation.PLASMID_DNA_FISH_PROBE,
            lineage,
            genome,
            fish_observation.MicroscopyConfig.optical(depth_window_m=(0.0, 2e-6)),
            rng=np.random.default_rng(4),
        )
        acquisition = OpticalSectioningConfig(
            xy_bounds_m=((0.0, 5e-6), (0.0, 5e-6)),
            z_centers_m=(0.0, 5e-6),
            image_size_px=(96, 96),
            autofluorescence=0.0,
            read_noise_std=0.0,
            add_noise=False,
        )
        stack = fish_observation.render_fish_result_optical_stack(
            positions,
            fish,
            acquisition,
            rng=np.random.default_rng(4),
        )

        assert int(np.sum(fish.detected)) == 1
        assert stack.slices.shape == (2, 96, 96)
        assert np.max(stack.slices[0]) > 0.0
        assert np.max(stack.slices[1]) < np.max(stack.slices[0]) * 1e-8

    def test_sample_hdf5_snapshot_transform_remains_bounded(self, sample_hdf5: Path) -> None:
        with GutIBMData(sample_hdf5) as data:
            agents = data.get_agents("step_000000")
        positions = np.column_stack([agents["x"], agents["y"], agents["z"]])
        acquisition = OpticalSectioningConfig(
            xy_bounds_m=((0.0, 100e-6), (0.0, 25e-6)),
            z_centers_m=(0.0, 5e-6, 10e-6),
            image_size_px=(96, 64),
            autofluorescence=0.0,
            read_noise_std=0.0,
            add_noise=False,
        )
        summary = optical_transform_summary(
            positions,
            np.ones(len(positions)),
            acquisition,
            SegmentationConfig(min_size_px=1),
        )

        assert summary["n_truth_points"] == len(positions)
        assert summary["n_slices"] == 3
        assert all(count >= 0 for count in summary["objects_per_slice"])
        assert summary["total_detected_objects"] <= len(positions) * 3
        assert np.all(np.isfinite(summary["stack"].slices))


class TestAssayDenominators:
    """ADV-009: typed denominators and focal/community separation."""

    def test_same_denominator_pools_weighted_measurements(self) -> None:
        first = AssayQuantity(
            1.0e7,
            AssayUnit.CFU_PER_G_FECES,
            SampleMatrix.FECES,
            TargetScope.FOCAL_E_COLI,
            label="mouse-a",
        )
        second = AssayQuantity(
            3.0e7,
            AssayUnit.CFU_PER_G_FECES,
            SampleMatrix.FECES,
            TargetScope.FOCAL_E_COLI,
            label="mouse-b",
        )
        pooled = pool_quantities([first, second], weights=[1.0, 3.0])

        assert float(pooled.value) == pytest.approx(2.5e7)
        assert pooled.unit == AssayUnit.CFU_PER_G_FECES

    @pytest.mark.parametrize(
        ("other_unit", "other_matrix", "other_scope"),
        [
            (AssayUnit.QPCR_COPIES_PER_MG, SampleMatrix.FECES, TargetScope.FOCAL_E_COLI),
            (AssayUnit.CFU_PER_G_FECES, SampleMatrix.BIOPSY, TargetScope.FOCAL_E_COLI),
            (AssayUnit.CFU_PER_G_FECES, SampleMatrix.FECES, TargetScope.WHOLE_MICROBIOME),
        ],
    )
    def test_incompatible_denominators_fail_closed(
        self,
        other_unit: AssayUnit,
        other_matrix: SampleMatrix,
        other_scope: TargetScope,
    ) -> None:
        focal = AssayQuantity(
            1.0e7,
            AssayUnit.CFU_PER_G_FECES,
            SampleMatrix.FECES,
            TargetScope.FOCAL_E_COLI,
        )
        other = AssayQuantity(1.0e7, other_unit, other_matrix, other_scope)

        with pytest.raises(IncompatibleDenominatorError, match="cannot pool"):
            pool_quantities([focal, other])

    def test_relative_abundance_percent_is_not_implicitly_strain_fraction(self) -> None:
        community = AssayQuantity(
            4.0,
            AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
            SampleMatrix.FECES,
            TargetScope.FOCAL_E_COLI,
        )
        strain = AssayQuantity(
            0.04,
            AssayUnit.STRAIN_FRACTION,
            SampleMatrix.FECES,
            TargetScope.STRAIN_WITHIN_E_COLI,
        )

        assert float(relative_abundance_fraction(community)) == pytest.approx(0.04)
        with pytest.raises(IncompatibleDenominatorError):
            pool_quantities([community, strain])


class TestDetectionLimits:
    """ADV-014: distinct sequencing, plating, and qPCR censoring rules."""

    def test_relative_abundance_lod_censors_low_fraction_regardless_of_burden(self) -> None:
        low_fraction = np.array([0.005, 0.495, 0.5])
        outcome = apply_sequencing_relative_abundance_lod(low_fraction, lod_fraction=0.01)

        assert outcome.kind == DetectionKind.SEQUENCING_RELATIVE_ABUNDANCE
        assert outcome.censored_mask.tolist() == [True, False, False]
        assert outcome.observed_values[0] == pytest.approx(0.0)
        assert outcome.metadata["unobserved_fractional_mass"] == pytest.approx(0.005)

    def test_selective_plating_detection_probability_increases_with_absolute_cfu(self) -> None:
        assay = SelectivePlatingAssay(
            sample_mass_g=0.1,
            plated_fraction_of_homogenate=0.1,
            recovery_fraction=1.0,
        )
        concentrations = [1e1, 1e2, 1e4]
        frequencies = []
        for index, concentration in enumerate(concentrations):
            rng = np.random.default_rng(100 + index)
            outcomes = [
                observe_selective_cfu_plating(concentration, assay, rng=rng)
                for _ in range(200)
            ]
            frequencies.append(float(np.mean([out.detected_mask.item() for out in outcomes])))

        assert frequencies == sorted(frequencies)
        assert frequencies[-1] > frequencies[0] + 0.5
        assert assay.detection_limit_cfu_g == pytest.approx(100.0)
        assert all(0.0 <= frequency <= 1.0 for frequency in frequencies)

    def test_qpcr_lod_is_copy_mass_recovery_dependent(self) -> None:
        dilute = observe_qpcr_copies(
            1.0,
            assay=forward_ops.detection.QpcrAssay(
                extraction_mass_mg=20.0,
                aliquot_fraction=0.05,
                recovery_fraction=0.5,
                lod_copies=3.0,
            ),
            rng=np.random.default_rng(1),
        )
        concentrated = observe_qpcr_copies(
            1.0e5,
            assay=forward_ops.detection.QpcrAssay(
                extraction_mass_mg=20.0,
                aliquot_fraction=0.05,
                recovery_fraction=0.5,
                lod_copies=3.0,
            ),
            rng=np.random.default_rng(9),
        )

        assert dilute.detection_limit == pytest.approx(6.0)
        assert not bool(dilute.detected_mask)
        assert bool(concentrated.detected_mask)


class TestHierarchicalSampling:
    """ADV-014: cage/mouse/replicate structure is exported, not flattened."""

    def test_layer3_checkpoint_lineages_share_an_id_axis(self, tmp_path: Path) -> None:
        paths = np.empty((1, 2, 2), dtype=object)
        for index, counts in zip(
            np.ndindex(paths.shape), ({7: 2.5, 3: 7.5}, {3: 4}, {}, {7: 3}), strict=True
        ):
            path = tmp_path / f"checkpoint_{index}.h5"
            with h5py.File(path, "w") as checkpoint:
                checkpoint["format_version"] = 3
                lumen = checkpoint.create_group("regions/2/lumen")
                lumen["n_lineages"] = len(counts)
                lumen["lineage_ids"] = np.asarray(list(counts), dtype=np.int64)
                lumen["counts"] = list(counts.values())
            paths[index] = path

        spec = HierarchySpec(
            1, 2, 2, matrix=SampleMatrix.LUMEN, sample_kind="lumen_checkpoint",
            unit=AssayUnit.LINEAGE_FRACTION,
            target_scope=TargetScope.LINEAGE_WITHIN_ENTEROBACTERIACEAE,
        )
        lineage_ids, samples = export_layer3_luminal_lineages(paths, spec, region=2)
        assert lineage_ids == (3, 7)
        assert [sample.ids for sample in samples] == list(np.ndindex(paths.shape))
        np.testing.assert_allclose(
            [sample.true_counts for sample in samples], [[7.5, 2.5], [4, 0], [0, 0], [0, 3]]
        )
        np.testing.assert_allclose(
            [sample.true_fractions for sample in samples], [[0.75, 0.25], [1, 0], [0, 0], [0, 1]]
        )
        with pytest.raises(ValueError, match="lumen lineage-fraction metadata"):
            export_layer3_luminal_lineages(paths, HierarchySpec(1, 2, 2), region=2)

    def test_hierarchy_preserves_nested_identifiers_and_fractions(self) -> None:
        counts = np.zeros((2, 2, 2, 2))
        counts[..., 0] = 950.0
        counts[..., 1] = 50.0
        spec = HierarchySpec(
            n_cages=2,
            mice_per_cage=2,
            replicates_per_mouse=2,
            matrix=SampleMatrix.FECES,
            sample_kind="fecal_pellet",
        )
        samples = export_hierarchical_samples(counts, spec)

        assert len(samples) == 8
        assert samples[0].ids == (0, 0, 0)
        assert samples[-1].ids == (1, 1, 1)
        assert samples[0].true_fractions[1] == pytest.approx(0.05)
        assert samples[0].unit == AssayUnit.STRAIN_FRACTION

    def test_detection_summary_rolls_up_replicate_mouse_and_cage_levels(self) -> None:
        counts = np.zeros((2, 2, 2, 2))
        counts[..., 0] = 950.0
        counts[..., 1] = 50.0
        spec = HierarchySpec(n_cages=2, mice_per_cage=2, replicates_per_mouse=2)
        samples = export_hierarchical_samples(counts, spec)
        observations = apply_amplicon_sequencing_to_hierarchy(
            samples,
            n_reads=1000,
            lod_fraction=0.01,
            rng=np.random.default_rng(11),
        )
        summary = hierarchical_detection_summary(observations)

        replicate = summary["replicate_detection_fraction"]
        mouse = summary["mouse_detection_fraction"]
        cage = summary["cage_detection_fraction"]
        assert replicate.shape == mouse.shape == cage.shape == (2,)
        assert np.all(mouse >= replicate - 1e-12)
        assert np.all(cage >= mouse - 1e-12)
        assert np.all((replicate >= 0.0) & (replicate <= 1.0))

    def test_rows_carry_assay_metadata_for_export(self) -> None:
        counts = np.array([[[[900.0, 100.0]]]])
        spec = HierarchySpec(
            n_cages=1,
            mice_per_cage=1,
            replicates_per_mouse=1,
            matrix=SampleMatrix.BIOPSY,
            sample_kind="biopsy_replicate",
        )
        sample = export_hierarchical_samples(counts, spec)[0]
        observation = apply_amplicon_sequencing_to_hierarchy(
            [sample],
            n_reads=100,
            lod_fraction=0.01,
            rng=np.random.default_rng(3),
        )[0]
        row = observation.row()

        assert row["sample_kind"] == "biopsy_replicate"
        assert row["matrix"] == "biopsy"
        assert row["unit"] == "strain_fraction"
        assert row["target_scope"] == "strain_within_e_coli"
        assert row["detection_kind"] == "sequencing_relative_abundance"


class TestForwardOperatorRegressionFindings:
    """Regression checks for review findings on censoring and object identity."""

    def test_zero_lod_does_not_detect_absent_taxa(self) -> None:
        outcome = apply_sequencing_relative_abundance_lod(
            [0.0, 0.25, 0.75],
            lod_fraction=0.0,
        )

        assert outcome.detected_mask.tolist() == [False, True, True]
        assert outcome.censored_mask.tolist() == [False, False, False]

    def test_unsampled_present_taxon_is_censored_not_absent(self) -> None:
        outcome = observe_amplicon_sequencing(
            [9999.0, 1.0],
            n_reads=5,
            lod_fraction=0.01,
            rng=np.random.default_rng(0),
        )

        assert outcome.metadata["sampled_counts"][1] == 0
        assert not outcome.detected_mask[1]
        assert outcome.censored_mask[1]

    def test_positive_qpcr_draw_below_limit_is_censored(self) -> None:
        outcome = observe_qpcr_copies(
            1.0,
            assay=forward_ops.detection.QpcrAssay(
                extraction_mass_mg=20.0,
                aliquot_fraction=0.05,
                recovery_fraction=0.5,
                lod_copies=3.0,
            ),
            rng=np.random.default_rng(0),
        )

        assert outcome.metadata["observed_copies_in_aliquot"].item() == 1
        assert not bool(outcome.detected_mask)
        assert bool(outcome.censored_mask)
        assert float(outcome.observed_values) == pytest.approx(0.0)

    def test_disconnected_fluorescence_objects_do_not_share_a_label(self) -> None:
        image = np.zeros((30, 40))
        image[9:12, 7:10] = 5.0
        image[10, 8] = 10.0
        image[9:12, 29:32] = 2.0
        image[10, 30] = 3.0

        segmented = segment_optical_slice(
            image,
            SegmentationConfig(
                threshold_std=1.0,
                min_dynamic_fraction=0.1,
                min_distance_px=15,
                min_size_px=1,
            ),
        )

        assert segmented.count == 2
        left_labels = set(np.unique(segmented.labels[9:12, 7:10])) - {0}
        right_labels = set(np.unique(segmented.labels[9:12, 29:32])) - {0}
        assert len(left_labels) == 1
        assert len(right_labels) == 1
        assert left_labels.isdisjoint(right_labels)

    def test_hierarchy_default_seeding_independently_samples_replicates(self) -> None:
        counts = np.zeros((1, 1, 2, 2))
        counts[:] = [70.0, 30.0]
        spec = HierarchySpec(n_cages=1, mice_per_cage=1, replicates_per_mouse=2)
        samples = export_hierarchical_samples(counts, spec)
        observations = apply_amplicon_sequencing_to_hierarchy(
            samples,
            n_reads=10,
            lod_fraction=0.01,
        )
        first = observations[0].outcome.metadata["sampled_counts"]
        second = observations[1].outcome.metadata["sampled_counts"]

        assert not np.array_equal(first, second)

    def test_percent_hierarchy_rows_export_percent_scale(self) -> None:
        counts = np.array([[[[20.0, 80.0]]]])
        spec = HierarchySpec(
            n_cages=1,
            mice_per_cage=1,
            replicates_per_mouse=1,
            unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
        )
        sample = export_hierarchical_samples(counts, spec)[0]
        observation = apply_amplicon_sequencing_to_hierarchy(
            [sample],
            n_reads=1000,
            lod_fraction=0.01,
            rng=np.random.default_rng(5),
        )[0]
        row = observation.row()

        assert row["true_fractions"][0] == pytest.approx(20.0, abs=0.5)
        assert row["detection_limit"] == pytest.approx(1.0)
        assert max(row["observed_values"]) > 1.0

    def test_absolute_units_are_rejected_for_composition_hierarchy_rows(self) -> None:
        with pytest.raises(ValueError, match="composition rows"):
            HierarchySpec(
                n_cages=1,
                mice_per_cage=1,
                replicates_per_mouse=1,
                unit=AssayUnit.CFU_PER_G_FECES,
            )


class TestAdv025ProvenanceConverters:
    """Unit tests for ADV-025 provenance-stamped Pillar 2 unit converters."""

    def test_biopsy_mass_roundtrip_and_cells_per_ml_conversion(self) -> None:
        from gut_ibm_tools.forward_ops.units import convert_biopsy_mass

        per_biopsy = AssayQuantity(
            5.0e4,
            unit=AssayUnit.CFU_PER_BIOPSY,
            matrix=SampleMatrix.BIOPSY,
            target_scope=TargetScope.FOCAL_E_COLI,
            label="mucosa",
        )
        per_mg = convert_biopsy_mass(per_biopsy, biopsy_mass_mg=5.0)
        assert per_mg.unit == AssayUnit.CFU_PER_MG_BIOPSY
        assert float(per_mg.value) == pytest.approx(1.0e4)
        assert per_mg.provenance is not None
        assert per_mg.provenance.converter == "convert_biopsy_mass"
        assert "MUC-QPCR-01" in per_mg.provenance.target_ids

        back = convert_biopsy_mass(
            per_mg,
            biopsy_mass_mg=5.0,
            target_unit=AssayUnit.CFU_PER_BIOPSY,
        )
        assert float(back.value) == pytest.approx(5.0e4)

        cells = AssayQuantity(
            1.0e8,
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
        )
        from_cells = convert_biopsy_mass(cells, mucus_density_g_per_ml=1.0)
        assert float(from_cells.value) == pytest.approx(1.0e5)

        with pytest.raises(IncompatibleDenominatorError):
            convert_biopsy_mass(
                AssayQuantity(
                    10.0,
                    unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
                    matrix=SampleMatrix.MUCUS,
                    target_scope=TargetScope.WHOLE_MICROBIOME,
                )
            )

    def test_16s_operon_copy_number_conversion_and_roundtrip(self) -> None:
        from gut_ibm_tools.forward_ops.units import convert_16s_operon_copies

        cells = AssayQuantity(
            1.0e8,
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
        )
        copies = convert_16s_operon_copies(
            cells,
            copies_per_genome=7.0,
            extraction_efficiency=0.8,
        )
        assert copies.unit == AssayUnit.QPCR_COPIES_PER_MG
        assert float(copies.value) == pytest.approx(1.0e5 * 7.0 * 0.8)
        assert copies.provenance is not None
        assert copies.provenance.parameters["copies_per_genome"] == pytest.approx(7.0)

        recovered = convert_16s_operon_copies(
            copies,
            copies_per_genome=7.0,
            extraction_efficiency=0.8,
            target_unit=AssayUnit.CELLS_PER_ML,
        )
        assert float(recovered.value) == pytest.approx(1.0e8)

    def test_whole_microbiome_relative_abundance_and_mismatch_guard(self) -> None:
        from gut_ibm_tools.forward_ops.units import (
            convert_whole_microbiome_relative_abundance,
        )

        focal = AssayQuantity(
            1.0e7,
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.FOCAL_E_COLI,
        )
        background = AssayQuantity(
            9.9e8,
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.MUCUS,
            target_scope=TargetScope.WHOLE_MICROBIOME,
        )
        rel = convert_whole_microbiome_relative_abundance(
            focal,
            background,
            focal_16s_copies=7.0,
            background_16s_copies=4.2,
        )
        expected = 100.0 * (1.0e7 * 7.0) / (1.0e7 * 7.0 + 9.9e8 * 4.2)
        assert rel.unit == AssayUnit.RELATIVE_ABUNDANCE_PERCENT
        assert rel.target_scope == TargetScope.WHOLE_MICROBIOME
        assert float(rel.value) == pytest.approx(expected, rel=1e-6)
        assert rel.provenance is not None
        assert "MUC-16S-01" in rel.provenance.target_ids

        wrong_matrix = AssayQuantity(
            9.9e8,
            unit=AssayUnit.CELLS_PER_ML,
            matrix=SampleMatrix.FECES,
            target_scope=TargetScope.WHOLE_MICROBIOME,
        )
        with pytest.raises(IncompatibleDenominatorError):
            convert_whole_microbiome_relative_abundance(focal, wrong_matrix)

    def test_superficial_vs_deep_mucus_strata_partition(self) -> None:
        from gut_ibm_tools.forward_ops.units import convert_mucus_strata

        # Concentration units must average per stratum (invariant to unequal sample counts).
        z = np.array([10e-6, 25e-6, 45e-6, 60e-6, 85e-6])
        vals = np.array([100.0, 200.0, 50.0, 40.0, 30.0])
        strata = convert_mucus_strata(z, vals, mucus_thickness_m=100e-6, deep_boundary_m=50e-6)
        assert strata["deep"].matrix == SampleMatrix.DEEP_MUCUS
        assert strata["superficial"].matrix == SampleMatrix.SUPERFICIAL_MUCUS
        assert float(strata["deep"].value) == pytest.approx(350.0 / 3.0)
        assert float(strata["superficial"].value) == pytest.approx(35.0)
        assert float(strata["superficial_to_deep_ratio"].value) == pytest.approx(35.0 / (350.0 / 3.0))

        # Identical concentrations across 3 deep vs 1 superficial sample must yield ratio 1.0.
        uniform = convert_mucus_strata(
            np.array([10e-6, 20e-6, 30e-6, 80e-6]),
            np.array([1.0e6, 1.0e6, 1.0e6, 1.0e6]),
            mucus_thickness_m=100e-6,
            deep_boundary_m=50e-6,
        )
        assert float(uniform["deep"].value) == pytest.approx(1.0e6)
        assert float(uniform["superficial"].value) == pytest.approx(1.0e6)
        assert float(uniform["superficial_to_deep_ratio"].value) == pytest.approx(1.0)

        # Extensive per-biopsy totals sum per stratum.
        counts = convert_mucus_strata(
            z,
            vals,
            unit=AssayUnit.CFU_PER_BIOPSY,
            mucus_thickness_m=100e-6,
            deep_boundary_m=50e-6,
        )
        assert float(counts["deep"].value) == pytest.approx(350.0)
        assert float(counts["superficial"].value) == pytest.approx(70.0)


class TestAdv025MicroscopyAndScopeSplit:
    """Unit tests for 75 um open-FOV crypt lattice, radial z-slices, and scope split."""

    def test_crypt_lattice_fov_enforces_cap_unprobed_flora_and_enrichment(self) -> None:
        from gut_ibm_tools.forward_ops.microscopy import (
            CryptLatticeConfig,
            build_crypt_lattice_fov,
            export_radial_z_slices,
            growth_coupled_rrna_fluorescence,
        )

        cfg = CryptLatticeConfig()
        centers = cfg.crypt_centers_m
        assert len(centers) == 9  # 3x3 lattice in 75 um x 75 um open FOV

        # Place 24 focal cells in crypts and 6 in exposed inter-crypt mucus (no N<=1 washout)
        rng = np.random.default_rng(2026)
        crypt_pts = np.column_stack([
            centers[np.arange(24) % len(centers), 0] + rng.uniform(-2e-6, 2e-6, 24),
            centers[np.arange(24) % len(centers), 1] + rng.uniform(-2e-6, 2e-6, 24),
            rng.uniform(5e-6, 40e-6, 24),
        ])
        exposed_pts = np.column_stack([
            np.full(6, 2.0e-6),
            np.linspace(5e-6, 70e-6, 6),
            rng.uniform(55e-6, 90e-6, 6),
        ])
        positions = np.vstack([crypt_pts, exposed_pts])
        mu_realized = np.concatenate([np.full(24, 4.5e-4), np.full(6, 1.0e-4)])
        mu_max = 5.0e-4

        rrna = growth_coupled_rrna_fluorescence(mu_realized, mu_max)
        assert float(np.mean(rrna[:24])) > float(np.mean(rrna[24:]))

        fov = build_crypt_lattice_fov(positions, mu_realized, mu_max, config=cfg, rng=rng)
        assert fov["fov_width_m"] == pytest.approx(75.0e-6)
        assert fov["focal_ecoli_fraction"] < 0.122
        assert fov["unprobed_flora_fraction"] == pytest.approx(0.17, abs=0.01)
        assert fov["exposed_washout_artifact"] is False
        assert fov["crypt_to_exposed_density_ratio"] > 5.0

        radial = export_radial_z_slices(
            fov["focal_positions_m"],
            fov["focal_intensities"],
            config=cfg,
            rng=rng,
        )
        assert radial["n_slices"] == len(cfg.z_slice_centers_m)
        assert radial["deep_to_superficial_intensity_ratio"] > 1.0
        assert "SPAT-08" in radial["target_ids"]

    def test_explicit_strain_vs_multi_species_scoring_split(self) -> None:
        from gut_ibm_tools.forward_ops.detection import (
            apply_sequencing_relative_abundance_lod,
            score_detection_by_scope,
        )
        from gut_ibm_tools.forward_ops.hierarchy import split_hierarchical_scoring

        strain_counts = np.array([[[[998.0, 1.0, 1.0], [998.0, 1.0, 1.0]]]])
        strain_spec = HierarchySpec(
            n_cages=1,
            mice_per_cage=1,
            replicates_per_mouse=2,
            unit=AssayUnit.STRAIN_FRACTION,
            target_scope=TargetScope.STRAIN_WITHIN_E_COLI,
        )
        strain_obs = apply_amplicon_sequencing_to_hierarchy(
            export_hierarchical_samples(strain_counts, strain_spec),
            n_reads=500,
            lod_fraction=0.01,
            rng=np.random.default_rng(11),
        )

        comm_counts = np.array([[[[25.0, 975.0], [30.0, 970.0]]]])
        comm_spec = HierarchySpec(
            n_cages=1,
            mice_per_cage=1,
            replicates_per_mouse=2,
            unit=AssayUnit.RELATIVE_ABUNDANCE_PERCENT,
            target_scope=TargetScope.MULTI_SPECIES_GUT,
        )
        comm_obs = apply_amplicon_sequencing_to_hierarchy(
            export_hierarchical_samples(comm_counts, comm_spec),
            n_reads=500,
            lod_fraction=0.01,
            rng=np.random.default_rng(12),
        )

        split = split_hierarchical_scoring(strain_obs + comm_obs, focal_indices=(0,))
        assert split["strain_within_e_coli"]["n_observations"] == 2
        assert split["multi_species_gut"]["n_observations"] == 2
        assert split["strain_within_e_coli"]["single_strain_dominant_fraction"] == pytest.approx(1.0)
        assert split["multi_species_gut"]["mean_focal_community_fraction"] < 0.1

        with pytest.raises(IncompatibleDenominatorError):
            score_detection_by_scope(
                strain_obs[0].outcome,
                target_scope=TargetScope.FOCAL_E_COLI,
            )

        # Censored rare background taxa must not inflate focal community fraction.
        censored_outcome = apply_sequencing_relative_abundance_lod(
            np.array([0.50, 0.40, 0.05, 0.05]),
            lod_fraction=0.10,
        )
        scored = score_detection_by_scope(
            censored_outcome,
            target_scope=TargetScope.MULTI_SPECIES_GUT,
            focal_indices=(0,),
        )
        assert scored["focal_community_fraction"] == pytest.approx(0.50)
        assert scored["background_community_fraction"] == pytest.approx(0.40)
        assert scored["censored_community_fraction"] == pytest.approx(0.10)

    def test_capability_summary_json_lifts_evaluability_above_50_percent(self, tmp_path) -> None:
        import json

        from gut_ibm_tools.forward_ops.capabilities import (
            build_forward_ops_capability_summary,
            export_forward_ops_capability_summary,
        )

        summary = build_forward_ops_capability_summary()
        assert summary["summary"]["total_held_out_targets"] == 32
        assert summary["summary"]["evaluable_targets"] >= 16
        assert summary["summary"]["meets_50pct_gate"] is True

        expected_ids = [
            "MUC-QPCR-01", "MUC-QPCR-02", "MUC-QPCR-03",
            "MUC-16S-01", "MUC-16S-03", "MUC-16S-05",
            "SPAT-02", "SPAT-03", "SPAT-04", "SPAT-05", "SPAT-08",
            "LONG-01", "LONG-02", "LONG-04", "LONG-05", "LONG-06", "LONG-07", "LONG-08",
            "COL-01", "COL-04", "COL-05", "COL-06", "COL-07",
            "SPAT-09", "SPAT-DS-01", "SPAT-DS-02",
            "TR-12", "HOST-ECO-01", "HOST-ECO-02",
            "KIN-COL-09", "KIN-COL-10", "KIN-COL-11",
        ]
        entries = {entry["target_id"]: entry for entry in summary["targets"]}
        assert list(entries) == expected_ids
        assert len(entries) == 32
        valid_scopes = {scope.value for scope in TargetScope}
        assert all(scope in valid_scopes for scope in summary["supported_target_scopes"])
        for target_id in ("SPAT-09", "SPAT-DS-01", "SPAT-DS-02"):
            assert entries[target_id]["pillar"] == "pillar1_spatial_organization"
            assert entries[target_id]["target_scope"] == "whole_microbiome"
        assert entries["SPAT-09"]["evaluable"] is True
        assert entries["SPAT-09"]["operator_module"] == "gut_ibm_tools.forward_ops.lean_snapshot"
        assert entries["SPAT-03"]["evaluable"] is True
        assert entries["SPAT-03"]["operator_module"] == "gut_ibm_tools.forward_ops.lean_snapshot"
        assert entries["SPAT-08"]["evaluable"] is True
        assert entries["SPAT-08"]["operator_module"] == "gut_ibm_tools.forward_ops.lean_snapshot"
        assert entries["SPAT-DS-01"]["evaluable"] is False
        assert entries["SPAT-DS-01"]["operator_module"] is None
        assert entries["SPAT-DS-02"]["evaluable"] is False
        assert entries["SPAT-DS-02"]["operator_module"] is None
        assert summary["summary"]["evaluable_targets"] == 24
        assert summary["summary"]["protocol_capped_targets"] == 8
        assert summary["summary"]["miswired_czi_operators"] == 0
        for target_id in ("TR-12", "HOST-ECO-01", "HOST-ECO-02"):
            assert entries[target_id]["target_scope"] == "focal_e_coli"
        assert entries["KIN-COL-09"]["target_scope"] == "colicin_e2_operon"
        assert entries["KIN-COL-10"]["target_scope"] == "focal_e_coli"
        assert entries["KIN-COL-11"]["target_scope"] == "focal_e_coli"
        removed_ids = {
            "COL-02", "COL-03", "LONG-03", "MUC-16S-02", "MUC-16S-04",
            "MUC-QPCR-04", "SPAT-01", "SPAT-06", "SPAT-07",
        }
        assert removed_ids.isdisjoint(entries)
        import importlib

        for entry in entries.values():
            if not entry["evaluable"]:
                assert entry["operator_module"] is None
                assert entry["operator_function"] is None
                assert entry["notes"]
                continue
            module = importlib.import_module(entry["operator_module"])
            assert callable(getattr(module, entry["operator_function"], None))

        out = export_forward_ops_capability_summary(tmp_path / "cap.json")
        loaded = json.loads(out.read_text(encoding="utf-8"))
        assert loaded["summary"]["total_held_out_targets"] == 32
        assert len(loaded["targets"]) == 32
        assert [entry["target_id"] for entry in loaded["targets"]] == expected_ids
