"""Defensive tests for simplified input files, evidence tables and optional models."""

import logging
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from kmersutra import ai_calibration as calibration
from kmersutra import all_candidate_evidence as candidates
from kmersutra import assembly_stats, build_panel, call_validation, fasta, hierarchical
from kmersutra import benchmark_postprocess as post
from kmersutra import call_consolidation as consolidation
from kmersutra import lca_reporting as lca
from kmersutra import ml, mock_community, run_summary, screen_reads, thresholds, zymo_truth
from kmersutra.cli import build_clade_kmer_panel as builder
from kmersutra.config import GenomeConfig
from kmersutra.table_io import write_records_table
from kmersutra.taxonomy import TaxonomyDatabase
from tests import test_mock_community as mock_fixtures
from tests.test_target_evidence import write_test_taxdump

LOG = logging.getLogger(__name__)


class TestDataContracts(unittest.TestCase):
    """Exercise malformed records and consistency between data representations."""

    def setUp(self) -> None:
        """Reserve a private directory for this case."""
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.path = self.root / "input.tsv"

    def test_truth_manifest_types(self) -> None:
        """Do not confuse typed false values with missing defaults."""
        for false in [0, False, "absent", "no", "false"]:
            self.assertFalse(mock_community.parse_bool(value=false))
        self.assertTrue(mock_community.parse_bool(value=None))
        with self.assertRaises(ValueError):
            mock_community.parse_bool(value="perhaps")
        for number in ("nan", "bad", -0.1, 1.1):
            with self.assertRaises(ValueError):
                mock_community.parse_fraction(value=number, field_name="fraction")

    def test_truth_manifest_validation(self) -> None:
        """Reject duplicates, conflicting datasets, malformed hashes and impossible totals."""
        row = {
            "benchmark_id": "a",
            "species_name": "Example one",
            "expected_abundance_fraction": "0.6",
            "abundance_tier": "high",
            "truth_fasta": "local.fna",
        }
        for rows in [
            [{"extra": "x"}],
            [row, row],
            [row, {**row, "species_name": "Example two"}],
            [row, {**row, "benchmark_id": "b", "expected_abundance_fraction": "0.2"}],
            [{**row, "expected": "false"}],
            [{**row, "truth_fasta_sha256": "z" * 64}],
            *[[{**row, key: ""}] for key in ("species_name", "benchmark_id", "abundance_tier")],
        ]:
            with self.subTest(rows=rows):
                write_records_table(records=rows, output_path=self.path)
                with self.assertRaises(ValueError):
                    mock_community.load_truth_manifest(manifest_path=self.path)
        write_records_table(records=[row], output_path=self.path)
        records = mock_community.load_truth_manifest(manifest_path=self.path)
        self.assertEqual(records[0].truth_fasta, self.root.resolve() / "local.fna")
        with self.assertRaises(ValueError):
            mock_community.truth_by_species(
                truth_records=[*records, replace(records[0], organism_id="duplicate")]
            )
        self.path.write_text("benchmark_id\n")
        with self.assertRaises(ValueError):
            mock_community.load_truth_manifest(manifest_path=self.path)

    def test_truth_categories(self) -> None:
        """Distinguish expected, unexpected, below-threshold and absent rows."""
        truth = mock_community.load_truth_manifest(
            manifest_path=mock_fixtures.TestMockCommunityTruth().write_truth(directory=self.root)
        )
        pairs = [
            ("Species alpha", 1, "present", "expected_species_reportable"),
            ("Species alpha", 1, "observed_below_threshold", "expected_species_below_threshold"),
            ("Species alpha", 0, "not_detected", "expected_species_not_detected"),
            ("Other", 1, "present_high_confidence", "unexpected_species_reportable"),
            ("Other", 1, "non_reportable", "unexpected_species_below_threshold"),
            ("Other", 0, "not_present", "not_detected"),
        ]
        rows = [dict(species_name=name, n_hits=count, call=call) for name, count, call, _ in pairs]
        out = mock_community.build_mock_ai_feature_records(
            records=rows, truth_records=truth, logger=LOG
        )
        self.assertEqual([r["mock_truth_category"] for r in out], [p[-1] for p in pairs])

    def test_reference_labels(self) -> None:
        """Preserve the difference between organism names and reference labels."""
        self.assertEqual(zymo_truth.species_from_reference_label(value="X__1"), "")
        self.assertEqual(zymo_truth.normalise_species_name(value="Alpha_beta__A"), "Alpha beta")
        self.assertEqual(zymo_truth.normalise_species_name(value=""), "")
        for missing in (None, self.path):
            with self.assertLogs(LOG, level="WARNING"):
                self.assertEqual(
                    zymo_truth.read_reference_label_map(reference_label_map=missing, logger=LOG)[0],
                    {},
                )
        self.path.write_text(
            "reference_label\trole\nAlpha_beta__X\ttarget_species\nordinary\tother\n"
        )
        roles, labels, names = zymo_truth.read_reference_label_map(
            reference_label_map=self.path, logger=LOG
        )
        self.assertIn("Alpha beta", names)
        self.assertEqual(labels, {"Alpha_beta__X"})
        rows = [
            {"species_name": "Alpha beta", "call": "present", "n_hits": 1},
            {"species_name": "Unknown one", "n_hits": 1, "role": "outgroup"},
            {"species_name": "Unknown two", "n_hits": 1},
        ]
        labels_out = zymo_truth.build_zymo_ai_feature_records(
            records=rows,
            reference_label_roles=roles,
            expected_reference_labels=labels,
            expected_species_names=names,
            logger=LOG,
        )
        self.assertEqual(
            [row["zymo_truth_category"] for row in labels_out],
            [
                "expected_species",
                "non_target_background_evidence",
                "unresolved_non_target_evidence",
            ],
        )

    def test_model_failures(self) -> None:
        """Empty, unlabelled and invalid holdouts should never look like trained models."""
        for method in [calibration.split_records_by_group, call_validation.sample_hash_split]:
            with self.assertRaises(ValueError):
                method(records=[], test_fraction=1.0)
        with self.assertRaises(ValueError):
            ml.PrototypeClassifier.from_dict(data={})
        self.assertEqual(ml._to_float(value=None), 0)
        self.assertEqual(ml._quantile(values=[], quantile=0.5), 0)
        with self.assertRaises(ValueError):
            ml._quantile(values=[1], quantile=2)
        for opts in [
            dict(records=[]),
            dict(records=[{"label": "a"}], distance_quantile=2),
            dict(records=[{"label": "a"}]),
            dict(records=[{"label": "", "value": 1}], feature_columns=["value"]),
        ]:
            with self.assertRaises(ValueError):
                ml.train_prototype_classifier(label_column="label", **opts)
        with self.assertRaises(ValueError):
            calibration.get_call_feature_columns(profile="invalid")
        self.assertEqual(calibration.infer_numeric_feature_columns(records=[]), [])
        self.assertEqual(
            calibration.filter_present_feature_columns(records=[], feature_columns=["x"]), []
        )
        self.assertEqual(
            calibration.infer_report_label(record={"is_background_candidate": True}),
            "background_candidate_signal",
        )
        self.assertEqual(
            calibration.infer_report_label(record={"is_neighbour_lineage": True}),
            "neighbour_lineage_evidence",
        )
        self.path.write_text("x\n")
        opts = {"model_json": self.root / "model.json"}
        for key in ("training_table", "summary_table", "evaluation_table", "unused"):
            with self.assertRaises(ValueError):
                calibration.train_evaluate_call_calibrator(**opts)
            opts[key] = self.path
        with self.assertRaises(ValueError):
            call_validation.validate_call_calibrator_holdouts(
                training_table=self.path, out_dir=self.root
            )

    def test_validation_reasons(self) -> None:
        """A split needs training rows, test rows and labels."""
        rows = [{"ml_report_label": "a"}, {"ml_report_label": "b"}]
        for train, test, reason in [
            ([], rows, "no_training_records"),
            (rows, [], "no_test_records"),
            (rows, [{}], "no_test_labels"),
        ]:
            self.assertEqual(
                call_validation.split_skip_reason(train_records=train, test_records=test), reason
            )
        self.assertFalse(
            call_validation.leave_one_value_splits(
                records=[{}, {"key": "non_target"}],
                column="key",
                prefix="toy",
                only_expected_target_species=True,
            )
        )

    def test_missing_inputs_and_mixed_types(self) -> None:
        """Distinguish missing numeric cells from a known taxon or positive count."""
        for value in [None, "invalid"]:
            self.assertEqual(run_summary._safe_int(value=value), 0)
            self.assertEqual(run_summary._safe_float(value=value), 0)
            self.assertEqual(lca._as_int(value=value, default=-1), -1)
            self.assertEqual(calibration.normalise_float(value=value), 0.0)
        for value in [None, "bad", "NaN"]:
            self.assertEqual(consolidation.numeric_value(row={"x": value}, key="x", default=-1), -1)
        self.assertEqual(consolidation.normalise_taxon_name(value=None), "")
        self.assertEqual(run_summary.find_species_labels(records=[]), [])
        with self.assertRaises(ValueError):
            run_summary.species_from_call_column(column="invalid")
        with self.assertRaises(FileNotFoundError):
            consolidation.read_taxon_list(path=self.path)
        self.path.write_text("# heading\n\nAlpha a\n")
        self.assertEqual(len(consolidation.read_taxon_list(path=self.path)), 1)
        for explicit, search in [(self.root / "missing", None), (None, None), (None, self.root)]:
            with self.assertRaises(post.BenchmarkPostprocessError):
                post.resolve_existing_table(
                    explicit_path=explicit,
                    search_dir=search,
                    candidate_names=["missing"],
                    description="calls",
                )
        with self.assertRaises(ValueError):
            thresholds.get_species_call_preset(preset_name="invalid")
        self.assertFalse(
            thresholds._passes_relative_support(
                target_unique_kmers=10,
                second_best_unique_kmers=9,
                min_unique_kmer_margin=0,
                min_unique_kmer_ratio=2,
            )
        )

    def test_lca_missing_or_ambiguous(self) -> None:
        """Incomplete name maps and broad placements must not imply species resolution."""
        self.assertIsNone(lca._first_existing_column(records=[], candidates=["taxid"]))
        self.assertEqual(lca.build_taxon_name_map(taxon_map_records=[]), {})
        for record in [{"species_name": "name"}, {"taxid": "7"}]:
            with self.assertRaises(ValueError):
                lca.build_taxon_name_map(taxon_map_records=[record])
        self.assertEqual(
            lca.build_taxon_name_map(taxon_map_records=[{"taxid": "", "species_name": "x"}]), {}
        )
        for scope, layer in [
            ("neighbour_lineage", "neighbour_lineage"),
            ("background_candidate", "background_candidate_signal"),
        ]:
            row = {"benchmark_report_layer": layer}
            self.assertEqual(lca._scope_rows(rows=[row], scope=scope), [row])
        for node, status in [
            (None, "no_supported_taxonomic_placement"),
            (SimpleNamespace(rank="no rank"), "very_broad_or_root_only"),
            (SimpleNamespace(rank="subfamily"), "rank_resolved"),
        ]:
            self.assertEqual(lca._interpret_lca_node(node=node), status)

    def test_fastx_invalid_records(self) -> None:
        """Reject invalid headers and truncated records, including an internal blank line."""
        for text in [
            "@a\nAA\n+\n!\n",
            "bad\nAA\n+\n!!\n",
            "@\nAT\n+\n!!\n",
            "@valid\nAG\n+\n!!\n\n@ignored\nAG\n+\n!!\n",
        ]:
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                list(fasta.read_fastq_records(fastq_path=self.path))
        for text in ["\nACGT\n", " >bad\n", ">\nACGT\n"]:
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                list(fasta.read_fasta_records(fasta_path=self.path))
        self.assertEqual(fasta.normalise_sequence(sequence="ACgtU", mask_lowercase=True), "ACNNT")

    def test_panel_build_consistency(self) -> None:
        """Compare serial and concurrent collection and both panel representations."""
        configs = []
        for idx, seq in enumerate(["ACGTTCCAGCA", "TTCTTACCAGT"], start=11):
            source = self.root / f"{idx}.fna"
            source.write_text(f">s{idx}\n{seq}\n")
            configs.append(
                GenomeConfig(genome_fasta=source, species_name=f"Alpha {idx}", clade="group")
            )
        for method in [
            build_panel.collect_kmer_observations,
            build_panel.collect_compact_kmer_groups,
        ]:
            with self.assertRaises(ValueError):
                method(genome_configs=configs, k_values=[3], threads=0)
        with self.assertRaises(ValueError):
            build_panel.thin_diagnostic_kmers(diagnostic_kmers=[], max_per_species_per_k=0)
        write_test_taxdump(root=self.root / "tax")
        tax = TaxonomyDatabase.from_taxdump(taxonomy_dir=self.root / "tax")
        for taxonomy in (None, tax):
            summaries = []
            for compact in (True, False):
                panel, summary, collected = build_panel.build_panel(
                    genome_configs=configs,
                    k_values=[3],
                    threads=2,
                    compact_build=compact,
                    target_clade="group",
                    logger=LOG,
                    taxonomy_db=taxonomy,
                    max_per_species_per_k=1,
                )
                self.assertEqual(len(collected), 2)
                summaries.append(summary)
            self.assertEqual(summaries[0], summaries[1])

    def test_invalid_module_graphs(self) -> None:
        """Missing files, duplicate identifiers and cyclic parents must be visible."""
        with self.assertRaises(FileNotFoundError):
            hierarchical.load_module_manifest(manifest_path=self.path)
        header = "module_id\tparent_module_id\tmodule_panel_path\tmin_gate_best_k\tmin_gate_unique_kmers\n"
        (self.root / "p").touch()
        for body in [
            "",
            "\t\tp\t1\t1\n",
            "a\t\t\t1\t1\n",
            "a\t\tp\t-1\t1\n",
            "a\t\tp\t1\t0\n",
            "a\t\tp\t1\t1\n" * 2,
            "a\tmissing\tp\t1\t1\n",
        ]:
            self.path.write_text(header + body)
            with self.assertRaises(ValueError):
                hierarchical.load_module_manifest(manifest_path=self.path)
        self.path.write_text(header + "a\t\tmissing\t1\t1\n")
        with self.assertRaises(FileNotFoundError):
            hierarchical.load_module_manifest(manifest_path=self.path)
        self.path.write_text(header + "a\tb\tp\t1\t1\nb\ta\tp\t1\t1\n")
        modules = hierarchical.load_module_manifest(manifest_path=self.path)
        with self.assertRaises(ValueError):
            hierarchical.order_modules_by_parentage(modules=modules)
        self.assertEqual(
            hierarchical._module_cache_path(
                panel_path="sample.tsv.gz", panel_cache_path="test.pkl"
            ).name,
            "test.sample.pkl",
        )

    def test_invalid_build_limits(self) -> None:
        """Validate empty selections and numerical boundaries before work starts."""
        self.assertEqual(assembly_stats.calculate_n50(lengths=[]), 0)
        self.assertEqual(assembly_stats.calculate_median_length(lengths=[]), 0.0)
        with self.assertRaises(ValueError):
            assembly_stats.calculate_assembly_stats(
                contig_lengths=[2], assembly_id="a", k_values=[]
            )
        for key in (
            "requested_bin_size",
            "small_assembly_target_bins",
            "fragmented_max_global_bins",
        ):
            with self.assertRaises(ValueError):
                assembly_stats.choose_assembly_aware_bin_plan(
                    **{"requested_bin_size": 2, "stats": None, key: 0}
                )
        for changes in [
            dict(batch_size=0),
            dict(max_per_evidence_per_k=0),
            dict(candidate_roles=["missing"]),
        ]:
            with self.assertRaises(ValueError):
                candidates.build_all_candidate_evidence_sqlite(
                    genome_configs=[],
                    k_values=[3],
                    retained_sqlite_path=self.path,
                    work_sqlite_path=self.root / "work",
                    **changes,
                )
        for profile, order in [("default", "bad"), ("bad", "auto")]:
            with self.assertRaises(ValueError):
                builder.resolve_candidate_k_order(marker_profile=profile, candidate_k_order=order)
        with self.assertRaises(ValueError):
            builder.resolve_min_cross_k_marker_distance(
                marker_profile="default", min_cross_k_marker_distance=-1
            )
        self.assertEqual(
            builder.resolve_min_cross_k_marker_distance(
                marker_profile="default", min_cross_k_marker_distance=9
            ),
            9,
        )

    def test_empty_screen_boundaries(self) -> None:
        """Empty panels, short sequences, invalid formats and worker misuse are distinct cases."""
        self.assertEqual(
            screen_reads.filter_panel_index_by_species(panel_index={}, species_names=set()), {}
        )
        with self.assertRaises(ValueError):
            screen_reads.filter_panel_index_by_species(
                panel_index={}, species_names=set(), min_k=-1
            )
        with self.assertRaises(ValueError):
            screen_reads.build_one_mismatch_seed_index(panel_index={}, fuzzy_min_k=0)
        self.assertFalse(list(screen_reads.iter_unambiguous_windows(sequence="A", k=2)))
        with self.assertRaises(ValueError):
            list(screen_reads.iter_unambiguous_windows(sequence="A", k=0))
        self.assertEqual(len(list(screen_reads.iter_unambiguous_windows(sequence="NNACG", k=3))), 1)
        with (
            patch.object(screen_reads, "_GLOBAL_PANEL_INDEX", None),
            self.assertRaises(RuntimeError),
        ):
            screen_reads._screen_chunk_worker(records=[])
        args = dict(input_path=self.path, sample_id="s", input_format="bad", logger=LOG)
        self.assertEqual(screen_reads.screen_file_for_panel_index(**args, panel_index={}), [])
        with self.assertRaises(ValueError):
            screen_reads.screen_file_for_panel_index(**args, panel_index={3: {}})
