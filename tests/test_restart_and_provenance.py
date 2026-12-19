"""Verify benchmark life cycle, staging, configuration and failure handling offline."""

import gzip
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from kmersutra import benchmark_workflow as workflow
from tests import test_benchmark_workflow as fixtures


class TestStageSafety(unittest.TestCase):
    """Exercise stage boundaries without network traffic or cluster software."""

    def setUp(self) -> None:
        """Create a local controller from the frozen example configuration."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.job = fixtures.TestBenchmarkStageState().build_workflow(root=self.root)
        self.stage = self.job.stage_dir(stage="01_acquire_reads")
        self.stage.mkdir(parents=True)
        self.job.prepare_run_root()
        self.source = self.root / "reads"
        self.source.write_text("example\n")
        self.config = self.root / "config.json"
        self.config.write_text(json.dumps(self.job.config))
        self.args = ["--config", str(self.config), "--output-root", str(self.root)]

    def test_new_run_resume_and_dry_run(self) -> None:
        """A log must not create a run prematurely or truncate a previous log."""
        args = self.args + [
            "--run-name",
            "new",
            "--database-root",
            str(self.root),
            "--ai-model",
            str(self.source),
            "--stop-after",
            "00_preflight",
        ]
        with patch.object(
            workflow.BenchmarkWorkflow,
            "stage_preflight",
            return_value=workflow.StageResult(outputs=(self.source,)),
        ) as stage:
            self.assertEqual(workflow.run_benchmark(argv=args + ["--dry-run"]), 0)
            self.assertFalse((self.root / "new").exists())
            self.assertEqual(workflow.run_benchmark(argv=args), 0)
            log = self.root / "new/logs/benchmark_controller.log"
            saved = log.read_text()
            self.assertIn("Completed stage", saved)
            with self.assertRaises(FileExistsError):
                workflow.run_benchmark(argv=args)
            self.assertEqual(log.read_text(), saved)
            self.assertEqual(workflow.run_benchmark(argv=args + ["--resume"]), 0)
            stage.assert_called_once()
            self.assertTrue(log.read_text().startswith(saved))

    def test_invalid_options(self) -> None:
        """Reject empty/unsafe run names, nonpositive threads and unknown stages."""
        for options in [[], ["--threads", "0"], ["--run-name", "../escape"]]:
            with self.subTest(options=options), self.assertRaises(ValueError):
                workflow.run_benchmark(argv=self.args + options)
        with self.assertRaises(ValueError):
            workflow.selected_stages(start_at="bad", stop_after=None)
        self.job.options = replace(self.job.options, force_stages=frozenset({"invalid"}))
        with self.assertRaises(ValueError):
            self.job.run()
        for key, section, value in [
            ("sra_accession", "dataset", "wrong"),
            ("screen_preset", "screen", "bad"),
            ("same_genus_reportable_min_fraction", "screen", 0.1),
            ("max_mismatches", "screen", 1),
            ("novelty_scale", "ai", 0),
        ]:
            config = fixtures.locked_config()
            config[section][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                workflow.validate_locked_atcc_config(config=config)

    def test_invalid_manifests(self) -> None:
        """Malformed or incomplete state cannot support a resume."""
        stage = "00_preflight"
        path = self.job.manifest_path(stage=stage)
        for value in (
            "{",
            "[]",
            "{}",
            *[
                json.dumps(
                    {
                        "status": "success",
                        "configuration_digest": self.job.config_digest,
                        "outputs": items,
                    }
                )
                for items in [[], ["missing.tsv"], "bad"]
            ],
        ):
            path.write_text(value)
            self.assertFalse(self.job.stage_is_complete(stage=stage))

    def test_failed_stage_is_recorded(self) -> None:
        """A missing or empty declared file invalidates the entire stage."""
        stage = "00_preflight"
        output = self.root / "missing.tsv"
        self.job.stage_methods[stage] = lambda directory: workflow.StageResult(outputs=(output,))
        for error in (FileNotFoundError, ValueError):
            with self.assertLogs("test", level="ERROR"), self.assertRaises(error):
                self.job.run()
            state = json.loads(self.job.manifest_path(stage=stage).read_text())
            self.assertEqual(state["status"], "failed")
            output.touch()

    def test_acquisition_failures(self) -> None:
        """Reject missing inputs, missing dependencies and ambiguous output sets."""
        with self.assertRaises(FileNotFoundError):
            self.job.resolve_reads_path()
        for dataset, error in [
            ({}, ValueError),
            ({"input_reads": str(self.root / "no")}, FileNotFoundError),
            ({"sra_accession": "TEST"}, RuntimeError),
        ]:
            self.job.config["dataset"] = dataset
            with (
                patch.object(workflow.shutil, "which", return_value=None),
                self.assertRaises(error),
            ):
                self.job.stage_acquire_reads(stage_dir=self.stage)
        with (
            patch.object(workflow.shutil, "which", return_value="binary"),
            patch.object(workflow, "run_command"),
            self.assertRaisesRegex(ValueError, "one FASTQ"),
        ):
            self.job.stage_acquire_reads(stage_dir=self.stage)

    def test_archived_transfer_paths(self) -> None:
        """Check local and external compression paths with tiny staged files."""
        self.job.config["dataset"] = {"sra_accession": "TEST"}
        (self.stage / "sra").mkdir()
        (self.stage / "sra/TEST.sra").touch()
        (self.stage / "fastq").mkdir()
        for external in (False, True):
            raw = self.stage / "fastq/TEST_1.fastq"
            raw.write_bytes(b"example")
            if external:
                Path(str(raw) + ".gz").write_bytes(gzip.compress(raw.read_bytes()))
            with (
                patch.object(
                    workflow.shutil, "which", side_effect=["a", "b", "pigz" if external else None]
                ),
                patch.object(workflow, "run_command") as run,
            ):
                result = self.job.stage_acquire_reads(stage_dir=self.stage)
                self.assertEqual(run.call_count, 3 if external else 2)
            self.assertFalse(raw.exists())
            self.assertEqual(result.outputs[1], self.job.resolve_reads_path())
            self.assertEqual(gzip.decompress(result.outputs[1].read_bytes()), b"example")
        result.outputs[1].unlink()
        with self.assertRaises(FileNotFoundError):
            self.job.resolve_reads_path()

    def test_task_digest_required(self) -> None:
        """A completed task from a different configuration may not be reused."""
        root = self.root / "task"
        options = dict(task_root=root, reads=self.source, panel=self.source, sample_id="toy")

        def create_calls(*, command, log_path, logger):
            """Write a simulated child output inside the staging directory.

            Args:
                command: Executable and arguments in invocation order.
                log_path: Path to the command log.
                logger: Logger for progress messages and warnings.

            Returns:
                None.
            """
            (log_path.parent / "species_detection_calls.tsv").write_text("sample_id\ntoy\n")

        with patch.object(workflow, "run_command", side_effect=create_calls) as run:
            self.job._run_screen_task(**options)
            self.job._run_screen_task(**options)
            self.assertEqual(run.call_count, 1)
            self.job.config_digest = "d" * 64
            self.job._run_screen_task(**options)
            self.assertEqual(run.call_count, 2)
        with (
            patch.object(workflow, "run_command"),
            self.assertRaisesRegex(RuntimeError, "diagnostics"),
        ):
            self.job._run_screen_task(**{**options, "task_root": self.root / "empty"})

    def test_optional_stages(self) -> None:
        """The secondary task and calibration commands use declared inputs and fixed settings."""
        ref = self.job.config["reference"]
        ref.update(
            flat_panel=str(self.source),
            truth_manifest=str(self.source),
            module_manifest=str(self.root / "absent"),
        )
        self.job.config["dataset"]["input_reads"] = str(self.source)
        with self.assertRaises(FileNotFoundError):
            self.job.stage_screen_hierarchical(stage_dir=self.stage)
        ref["module_manifest"] = str(self.source)
        with patch.object(self.job, "_run_screen_task", return_value=self.source) as run:
            result = self.job.stage_screen_hierarchical(stage_dir=self.stage)
            self.assertTrue(run.call_args.kwargs["hierarchical"])
            self.assertIn("hierarchical_secondary", result.outputs[0].read_text())
        self.job.config["ai"].update(enabled=True, model_json=str(self.source))
        with (
            patch.object(workflow, "write_mock_ai_feature_table") as label,
            patch.object(workflow, "run_command") as child,
        ):
            self.job.stage_ai_validation(stage_dir=self.stage)
            self.assertEqual(label.call_args.kwargs["truth_manifest"], self.source.resolve())
            self.assertEqual(child.call_count, 2)
            self.assertIn("2.9", child.call_args_list[0].kwargs["command"])
