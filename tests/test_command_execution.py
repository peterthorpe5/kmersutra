"""Exercise installed command wiring with local fixtures and isolated external boundaries."""

import gzip
import json
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

from kmersutra.table_io import read_records_table, write_records_table
from tests.test_benchmark_postprocess import CALL_ROWS
from tests import test_benchmark_postprocess as fixtures

ROOT = Path(__file__).resolve().parents[1]


class CommandExecutionTests(unittest.TestCase):
    """Check both file contents and propagation of command-line options."""

    def setUp(self) -> None:
        """Isolate generated tables, logs and models for each test."""
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def invoke(self, *, command: str, options: str) -> int | None:
        """Call one entry point with temporary output paths.

        Args:
            command: CLI module name.
            options: Named arguments with ROOT standing for the temporary directory.

        Returns:
            Exit code, or None for a command that succeeds without an explicit code.
        """
        module = import_module(f"kmersutra.cli.{command}")
        argv = [arg.replace("ROOT", str(self.root)) for arg in options.split()]
        with patch("sys.argv", [command, *argv]):
            return module.main()

    def test_reference_subcommands(self) -> None:
        """Exercise all preparation branches, including the failure exit status."""
        prefix = "kmersutra.cli.prepare_atcc_reference."
        common = " --truth-manifest truth.tsv --taxonomy-dir tax"
        with patch(prefix + "TaxonomyDatabase"), patch(prefix + "create_taxid_plan") as plan:
            self.assertEqual(
                self.invoke(
                    command="prepare_atcc_reference",
                    options="plan --output ROOT/plan.tsv --target-assemblies 4" + common,
                ),
                0,
            )
            self.assertEqual(plan.call_args.kwargs["target_assemblies"], 4)
        with patch(prefix + "TaxonomyDatabase"), patch(prefix + "finalise_reference_config") as fn:
            self.assertEqual(
                self.invoke(
                    command="prepare_atcc_reference",
                    options=(
                        "finalise --downloaded-config downloaded.tsv --background-config base.tsv "
                        "--output-config ROOT/config.tsv --coverage-table ROOT/coverage.tsv"
                        + common
                    ),
                ),
                0,
            )
            self.assertEqual(fn.call_args.kwargs["background_config"], "base.tsv")
        for passed, status in [(False, 3), (True, 0)]:
            with patch(prefix + "evaluate_reference_gate", return_value=passed) as gate:
                self.assertEqual(
                    self.invoke(
                        command="prepare_atcc_reference",
                        options=(
                            "gate --truth-manifest truth.tsv --audit-table audit.tsv "
                            "--summary-table ROOT/out.tsv --coverage-table cover.tsv"
                        ),
                    ),
                    status,
                )
                self.assertEqual(gate.call_args.kwargs["coverage_table"], "cover.tsv")

    def test_depth_manifest(self) -> None:
        """A full-depth subset preserves identifiers and writes the requested manifest."""
        source = self.root / "input.fna"
        source.write_text(">one\nACGT\n>two\nTGCA\n", encoding="utf-8")
        self.assertEqual(
            self.invoke(
                command="subset_reads",
                options=(
                    "--input ROOT/input.fna --input_format fasta --out_dir ROOT/depth "
                    "--fractions 1 --seeds 7 --sample_prefix toy --manifest ROOT/subsets.tsv"
                ),
            ),
            0,
        )
        self.assertIn("toy", (self.root / "subsets.tsv").read_text())
        output = next((self.root / "depth").rglob("*.gz"))
        with gzip.open(output, "rt") as handle:
            self.assertEqual(handle.read(), source.read_text())

    def test_command_options(self) -> None:
        """Check named switches at the boundary between each parser and its worker."""
        tables = "--out_table ROOT/t.tsv --out_category_counts ROOT/c.tsv --out_coarse_label_counts ROOT/l.tsv"
        cases = [
            (
                "audit_reference_panel",
                "write_reference_panel_audit",
                "--genome_config g --truth_manifest t --out_table ROOT/o.tsv --fail_on_leakage",
                "fail_on_leakage",
                True,
                [],
            ),
            (
                "download_taxonomy",
                "download_taxdump",
                "--taxonomy_dir ROOT/tax --overwrite",
                "overwrite",
                True,
                None,
            ),
            (
                "summarise_mock_benchmark",
                "summarise_mock_benchmark",
                "--task_manifest tasks --truth_manifest truth --out_dir ROOT/mock",
                "task_manifest",
                "tasks",
                {},
            ),
            (
                "label_zymo_calls",
                "write_zymo_ai_feature_table",
                "--reference_label_map refs --calls_table c " + tables,
                "reference_label_map",
                "refs",
                [],
            ),
            (
                "label_mock_community_calls",
                "write_mock_ai_feature_table",
                "--truth_manifest manifest --calls_table c " + tables,
                "truth_manifest",
                "manifest",
                [],
            ),
            (
                "validate_call_calibrator",
                "validate_call_calibrator_holdouts",
                "--training_table train --out_dir ROOT/validation --feature_profile safe_raw",
                "feature_profile",
                "safe_raw",
                {"n_completed_splits": 2},
            ),
            (
                "merge_panels",
                "merge_panel_files",
                "--panels a b --out_dir ROOT",
                "panel_paths",
                ["a", "b"],
                None,
            ),
            (
                "validate_panel",
                "validate_panel_file",
                "--panel panel.gz --out_dir ROOT",
                "panel_path",
                "panel.gz",
                None,
            ),
            (
                "summarise_lca",
                "summarise_lca_table",
                "--evidence_table e --out_table ROOT/lca.tsv --taxonomy_dir t --min_best_k 7",
                "min_best_k",
                7,
                [],
            ),
        ]
        for command, function, options, keyword, expected, result in cases:
            with (
                self.subTest(command=command),
                patch(
                    f"kmersutra.cli.{command}.{function}", return_value=result, autospec=True
                ) as worker,
            ):
                self.invoke(command=command, options=options)
                worker.assert_called_once()
                self.assertEqual(worker.call_args.kwargs[keyword], expected)

    def test_prediction_filters(self) -> None:
        """Counts and metrics must cover the same filtered truth records."""
        (self.root / "in.tsv").write_text("ml_report_label\tprediction\na\ta\nb\ta\nc\tc\n")
        self.invoke(
            command="evaluate_call_predictions",
            options=(
                "--predictions_table ROOT/in.tsv --out_metrics ROOT/metrics.tsv "
                "--out_prediction_counts ROOT/p.tsv --out_label_counts ROOT/l.tsv "
                "--include_label a --include_label b --exclude_label b"
            ),
        )
        for name in ["p.tsv", "l.tsv"]:
            self.assertEqual((self.root / name).read_text().splitlines()[1:], ["a\t1"])
        self.assertTrue(read_records_table(input_path=self.root / "metrics.tsv"))

    def test_example_classifier_roundtrip(self) -> None:
        """Train on the distributed example and preserve row count on prediction."""
        features = ROOT / "examples/example_sequence_ml_features.tsv"
        (self.root / "features.tsv").write_bytes(features.read_bytes())
        self.invoke(
            command="train_classifier",
            options=(
                "--features_tsv ROOT/features.tsv --label_column true_species "
                "--out_model_json ROOT/model.json --out_summary_tsv ROOT/stats.tsv"
            ),
        )
        self.assertTrue(json.loads((self.root / "model.json").read_text()))
        self.invoke(
            command="predict_classifier",
            options=(
                "--features_tsv ROOT/features.tsv --model_json ROOT/model.json --out_tsv ROOT/results.tsv"
            ),
        )
        self.assertEqual(
            len(read_records_table(input_path=self.root / "results.tsv")),
            len(read_records_table(input_path=features)),
        )
        (self.root / "hits.tsv").write_text("sample_id\tsequence_id\tkmer\tk\ns1\tr1\tGACT\t4\n")
        self.invoke(
            command="extract_ml_features", options="--hits_tsv ROOT/hits.tsv --out_tsv ROOT/f.tsv"
        )
        self.assertIn("r1", (self.root / "f.tsv").read_text())

    def test_calibration_aliases_and_validation(self) -> None:
        """Validate missing paths and compatibility aliases before fitting a model."""
        for command, options, message in [
            ("build_call_training_table", "", "calls_table"),
            ("build_call_training_table", "--calls_tsv c", "out_table"),
            ("train_call_calibrator", "--out_model_json m", "training_table"),
            ("train_call_calibrator", "--out_model_json m --training_tsv t", "out_summary_table"),
            (
                "train_call_calibrator",
                "--out_model_json m --training_tsv t --out_summary_tsv s",
                "out_evaluation_table",
            ),
        ]:
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, message):
                self.invoke(command=command, options=options)
        write_records_table(records=CALL_ROWS, output_path=self.root / "calls.tsv")
        self.invoke(
            command="build_call_training_table",
            options="--calls_tsv ROOT/calls.tsv --out_tsv ROOT/train.tsv",
        )
        self.assertEqual(len(read_records_table(input_path=self.root / "train.tsv")), 3)
        with patch(
            "kmersutra.cli.train_call_calibrator.train_evaluate_call_calibrator", autospec=True
        ) as train:
            train.return_value = (unittest.mock.Mock(class_counts={"example": 1}), [], [])
            self.invoke(
                command="train_call_calibrator",
                options=(
                    "--training_tsv ROOT/train.tsv --out_model_json ROOT/m.json "
                    "--out_summary_tsv s.tsv --out_evaluation_tsv e.tsv"
                ),
            )
            self.assertEqual(train.call_args.kwargs["evaluation_table"], "e.tsv")
            self.assertEqual(train.call_args.kwargs["summary_table"], "s.tsv")

    def test_postprocess_outputs(self) -> None:
        """Use a local taxonomy to generate both workbook and HTML."""
        fixtures.TestBenchmarkPostprocess()._write_taxonomy(root=self.root)
        write_records_table(records=CALL_ROWS, output_path=self.root / "c.tsv")
        write_records_table(
            records=[
                {"species_name": row["species_name"], "taxid": tid}
                for row, tid in zip(CALL_ROWS, ["101", "102", "201"])
            ],
            output_path=self.root / "map.tsv",
        )
        self.invoke(
            command="benchmark_postprocess",
            options=(
                "--calls_table ROOT/c.tsv --out_dir ROOT/post --taxonomy_dir ROOT/taxonomy "
                "--taxon_map_table ROOT/map.tsv"
            ),
        )
        for extension in ("html", "xlsx"):
            self.assertTrue(list((self.root / "post").glob(f"*.{extension}")))

    def test_legacy_summary(self) -> None:
        """Dispatch legacy summary options to both requested report writers."""
        (self.root / "one.tsv").write_text("sample_id\tspike_n\ns1\t0\n")
        self.invoke(
            command="summarise_spikein_run",
            options=("--summary_tsv ROOT/one.tsv --out_xlsx ROOT/o.xlsx --out_html ROOT/o.html"),
        )
        self.assertIn("s1", (self.root / "o.html").read_text())
        self.assertGreater((self.root / "o.xlsx").stat().st_size, 0)
