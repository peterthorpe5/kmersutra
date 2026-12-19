"""Test the paired screen benchmark without a scheduler, network or public input files."""

from __future__ import annotations

import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from benchmarks.speed import run as speed


def fake_screen(*, folder: Path) -> None:
    """Stand in for the scientific program in the orchestration tests.

    Args:
        folder: Private attempt directory.

    Returns:
        None. Writes small, consistent result files.
    """
    for name in speed.TABLES:
        (folder / name).write_text("sample\tcount\nexample\t2\n")
    (folder / "profile_timing.tsv").write_text("stage\tseconds\nscreen_records\t1.25\n")
    (folder / "screen_reads.log").write_text("Screened 3 records and retained 2 hits\n")


class TestSpeedRun(unittest.TestCase):
    """Simulate the cluster, including restart state, with four tiny inputs."""

    def setUp(self) -> None:
        """Prepare private data and a minimal tracked source tree."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.source = self.root / "benchmark_results_v7"
        self.repo = self.root / "source"
        self.work = self.root / "benchmark_speed/paired"
        self.prefix = self.root / "ks_environment"
        for p in ["ks", "inputs", "protocol/design"]:
            (self.source / p).mkdir(parents=True)
        (self.prefix / "lib").mkdir(parents=True)
        for name in ["libgcc_s.so.1", "libstdc++.so.6"]:
            (self.prefix / "lib" / name).touch()
        (self.source / "plan.json").write_text("{}")
        panel = self.source / "ks" / speed.PANEL
        panel.write_bytes(b"synthetic panel")
        speed.save(
            path=panel.parent / "complete.json", record={speed.PANEL: speed.digest(path=panel)}
        )
        rows = []
        for sample in speed.SAMPLES:
            path = self.source / "inputs" / f"{sample}.fastq.gz"
            path.write_bytes(b"toy")
            rows.append(
                {
                    "sample": sample,
                    "platform": "mock",
                    "reads": 3,
                    "bases": 25,
                    "bytes": 3,
                    "md5": speed.digest(path=path, kind="md5"),
                }
            )
            folder = self.source / sample / "ks"
            folder.mkdir(parents=True)
            fake_screen(folder=folder)
            names = [
                "species_detection_calls.tsv",
                "sample_species_kmer_evidence.tsv",
                "screen_reads.log",
            ]
            speed.save(
                path=folder / "complete.json",
                record={x: speed.digest(path=folder / x) for x in names},
            )
            speed.save(
                path=folder / "screen.command.json",
                record={
                    "argv": [
                        "kmersutra-screen",
                        *speed.options(source=self.source, sample=sample, folder=folder),
                    ],
                    "exit": 0,
                    "seconds": 9.0,
                },
            )
        for name in [
            speed.DESIGN,
            speed.SCRIPT,
            Path("kmersutra/fast_exact.py"),
            Path("kmersutra/screen_reads.py"),
            Path("kmersutra/cli/screen_reads_for_clade_kmers.py"),
        ]:
            (self.repo / name).parent.mkdir(exist_ok=True, parents=True)
            (self.repo / name).write_text("test")
        speed.table(path=self.repo / speed.DESIGN, rows=rows)
        shutil.copyfile(self.repo / speed.DESIGN, self.source / "protocol/design/runs.tsv")
        for args in [
            ["init", "-q"],
            ["add", "."],
            [
                "-c",
                "user.name=Test",
                "-c",
                "user.email=test@example.org",
                "-c",
                "commit.gpgsign=false",
                "commit",
                "-qm",
                "Test",
            ],
        ]:
            subprocess.run(["git", *args], cwd=self.repo, check=True)
        for p in [
            patch.object(speed, "REPO", self.repo),
            patch.object(speed, "reference", return_value=self.prefix),
            patch.dict(
                os.environ,
                {
                    "SLURM_JOB_ID": "210",
                    "SLURM_CPUS_PER_TASK": "8",
                    "SLURM_NTASKS": "1",
                    "SLURM_JOB_NUM_NODES": "1",
                    "SLURM_CPUS_ON_NODE": "8",
                },
            ),
            patch.object(speed.os, "sched_getaffinity", return_value=set(range(8)), create=True),
        ]:
            p.start()
            self.addCleanup(p.stop)
        self.work.mkdir(parents=True)

    def make_plan(self, *, mode: str = "paired") -> dict:
        """Create a checked snapshot.

        Args:
            mode: Requested remeasurement policy.

        Returns:
            Frozen study plan.
        """
        return speed.snapshot(work=self.work, root=self.root, mode=mode)

    def trial(self, *, plan: dict, index: int, alter: bool = False, exit_code: int = 0) -> None:
        """Exercise worker logic with a repeatable timed result.

        Args:
            plan: Submitted plan.
            index: Slurm task index.
            alter: Alter one output on purpose.
            exit_code: Simulate a failing CLI.

        Returns:
            None. Checks propagate to the caller.
        """

        def measure(*, argv: list[str], env: dict, folder: Path) -> dict:
            """Run a simulated single-process measurement.

            Args:
                argv: Scheduled arguments.
                env: Scheduled environment.
                folder: Result folder.

            Returns:
                Controlled system measurements.
            """
            self.assertIn("--no_read_level_hits", argv)
            self.assertEqual(env["OMP_NUM_THREADS"], "8")
            fake_screen(folder=folder)
            (folder / "console.log").write_text("running")
            if alter and folder.name == "fast":
                (folder / speed.TABLES[0]).write_text("changed\n")
            return {
                "exit": exit_code,
                "wall_s": 2.0 if folder.name == "fast" else 6.0,
                "cpu_s": 1.0,
                "peak_rss_mib": 20,
            }

        with patch.object(speed, "measure", side_effect=measure):
            speed.pair(work=self.work, plan=plan, index=index)

    def test_report_and_verification(self) -> None:
        """Exercise both orders, the archive, integrity checks and status output."""
        plan = self.make_plan()
        self.assertEqual(self.make_plan(), plan)
        for i, sample in enumerate(speed.SAMPLES):
            self.trial(plan=plan, index=i)
            saved = speed.load(path=self.work / sample / "pass.json")
            self.assertEqual(saved["results"][0]["method"], "fast" if i % 2 else "original")
        with self.assertRaisesRegex(ValueError, "committed"):
            self.trial(plan=plan, index=0)
        summary, resources, checks, _ = speed.summarise(work=self.work, plan=plan)
        self.assertEqual([r["wall_speedup"] for r in summary], [3.0] * 4)
        self.assertEqual((len(resources), len(checks)), (12, 40))
        self.assertEqual(resources[2]["cpu_s"], "")
        speed.report(work=self.work, plan=plan)
        archive = self.work / "results/speed_evidence.zip"
        with zipfile.ZipFile(archive) as z:
            self.assertIsNone(z.testzip())
            self.assertIn(b"3.00", z.read("index.html"))
            self.assertFalse(any(p.endswith(".fastq.gz") for p in z.namelist()))
        speed.save(path=self.work / "logs/jobs_1.json", record={"KS_match": "7"})
        with (
            patch.object(subprocess, "check_output", return_value="SAVED"),
            redirect_stdout(io.StringIO()) as stream,
        ):
            speed.main(argv=["--check", "--root", str(self.root)])
            self.assertIn("wall_speedup", stream.getvalue())
            archive.write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError, "checksum"):
                speed.status(work=self.work)
        (self.work / speed.SAMPLES[0] / "pass.json").write_text("{}")
        with self.assertRaises(KeyError):
            speed.summarise(work=self.work, plan=plan)

    def test_reuse(self) -> None:
        """Exclude historical CPU and memory fields when only wall time is known."""
        plan = self.make_plan(mode="reuse")
        for i in range(4):
            self.trial(plan=plan, index=i)
        comparisons, *_ = speed.summarise(work=self.work, plan=plan)
        self.assertEqual(comparisons[0]["wall_speedup"], 4.5)
        self.assertEqual(comparisons[0]["original_peak_mib"], "")
        self.assertIn("Historical", speed.render(plan=plan, rows=comparisons))
        old = self.source / speed.SAMPLES[0] / "ks"
        (old / "screen.command.json").write_text('{"exit": 1}')
        with self.assertRaisesRegex(ValueError, "archived command"):
            speed.historical(source=self.source, sample=speed.SAMPLES[0], reads=3)
        (old / speed.TABLES[0]).write_text("altered")
        with self.assertRaisesRegex(ValueError, "Changed v7"):
            speed.historical(source=self.source, sample=speed.SAMPLES[0], reads=3)

    def test_errors_and_restart(self) -> None:
        """Reject changed outputs and corrupted inputs. Preserve unsuccessful attempts."""
        plan = self.make_plan()
        first = self.work / speed.SAMPLES[0]
        with self.assertRaisesRegex(ValueError, "array index 99"):
            self.trial(plan=plan, index=99)
        with self.assertRaisesRegex(RuntimeError, "Exit 1"):
            self.trial(plan=plan, index=0, exit_code=1)
        with self.assertRaisesRegex(ValueError, "discrepancy"):
            self.trial(plan=plan, index=0, alter=True)
        self.assertFalse((first / "pass.json").exists())
        speed.save(path=self.work / "logs/jobs_2.json", record={"KS_match": "12"})
        (self.work / "logs/KS_match_12_0.err").write_text("ValueError: wrong")
        with (
            patch.object(subprocess, "check_output", side_effect=OSError("offline")),
            self.assertLogs("speed", level="INFO") as messages,
        ):
            speed.status(work=self.work)
            self.assertTrue(any("wrong" in m for m in messages.output))
        self.trial(plan=plan, index=0)
        self.assertEqual(len(list(first.glob("job_*"))), 3)
        saved = speed.load(path=first / "pass.json")
        (first / saved["attempt"] / "fast" / speed.TABLES[0]).write_text("altered")
        with self.assertRaisesRegex(ValueError, "Changed output"):
            speed.summarise(work=self.work, plan=plan)
        (self.source / "ks" / speed.PANEL).write_text("altered")
        with self.assertRaisesRegex(ValueError, "changed"):
            self.trial(plan=plan, index=1)

    def test_integrity_controls(self) -> None:
        """Reject wrong read totals, missing outputs, bad snapshots and invalid records."""
        pairdir = self.source / speed.SAMPLES[0] / "ks"
        with self.assertRaisesRegex(ValueError, "Read count"):
            speed.outputs(folder=pairdir, reads=4)
        (pairdir / speed.TABLES[-1]).unlink()
        with self.assertRaisesRegex(ValueError, "schema"):
            speed.outputs(folder=pairdir, reads=3)
        (pairdir / "profile_timing.tsv").write_text("stage\tseconds\nscreen_records\t0\n")
        with self.assertRaisesRegex(ValueError, "screen time"):
            speed.outputs(folder=pairdir, reads=3)
        with self.assertRaises(ValueError):
            speed.compare(records=[])
        with self.assertRaises(FileNotFoundError):
            speed.status(work=self.work)
        plan = self.make_plan()
        key = speed.digest(path=self.work / "plan.json")
        with self.assertRaises(ValueError):
            speed.verify(work=self.work, key="different")
        with self.assertRaisesRegex(ValueError, "snapshot"):
            speed.verify(work=self.work, key=key)
        script = self.work / "source" / speed.SCRIPT
        with patch.object(speed, "HERE", script):
            self.assertEqual(speed.verify(work=self.work, key=key), plan)
            script.write_text("edited")
            with self.assertRaisesRegex(ValueError, "Changed snapshot"):
                speed.verify(work=self.work, key=key)
        with self.assertRaisesRegex(ValueError, "location changed"):
            self.make_plan(mode="reuse")
        (self.repo / speed.SCRIPT).write_text("uncommitted")
        with self.assertRaisesRegex(ValueError, "clean checkout"):
            self.make_plan()
        path = self.work / "invalid.json"
        path.write_text("[]")
        with self.assertRaises(ValueError):
            speed.load(path=path)

    def test_queue_and_resume(self) -> None:
        """Match active jobs by working directory and resume only missing samples."""
        with patch.object(
            subprocess, "check_output", return_value=f"123_[0-1]|KS_analyse|{self.root}\n"
        ):
            self.assertEqual(speed.active(root=self.root, work=self.work), ["123"])
        with patch.object(subprocess, "check_output", return_value=f"123|KS_metrics|{self.work}\n"):
            with self.assertRaisesRegex(RuntimeError, "already queued"):
                speed.active(root=self.root, work=self.work)
        with patch.object(subprocess, "check_output", return_value=f"x|KS_analyse|{self.root}\n"):
            with self.assertRaisesRegex(ValueError, "Unexpected"):
                speed.active(root=self.root, work=self.work)
        plan = self.make_plan()
        self.trial(plan=plan, index=1)
        with (
            patch.object(speed, "snapshot", return_value=plan),
            patch.object(
                subprocess,
                "check_output",
                side_effect=[f"723748_0|KS_analyse|{self.root}\n", "78;cluster\n", "79\n"],
            ) as commands,
        ):
            speed.submit(root=self.root, work=self.work, mode="paired", parallel=4, now=False)
            array = commands.call_args_list[1].args[0]
            self.assertIn("--ntasks=1", array)
            self.assertIn("--nodes=1", array)
            self.assertIn("--cpus-per-task=8", array)
            self.assertIn("--array=0,2,3%4", array)
            self.assertIn("--dependency=afterany:723748", array)
            self.assertIn("--dependency=afterok:78", commands.call_args_list[2].args[0])
        with (
            patch.object(speed, "snapshot", return_value=plan),
            patch.object(subprocess, "check_output", side_effect=["", "not-an-ID"]),
        ):
            with self.assertRaises(RuntimeError):
                speed.submit(root=self.root, work=self.work, mode="paired", parallel=4, now=True)
        with patch.object(speed, "active", return_value=[]):
            (self.source / speed.SAMPLES[0] / "ks/complete.json").unlink()
            with self.assertRaisesRegex(ValueError, "comparator"):
                speed.submit(root=self.root, work=self.work, mode="reuse", parallel=4, now=False)
            (self.work / "results").mkdir()
            with self.assertRaisesRegex(ValueError, "already exists"):
                speed.submit(root=self.root, work=self.work, mode="paired", parallel=4, now=False)
        with (
            patch.object(speed, "submit") as call,
            patch.object(sys, "prefix", str(self.prefix)),
            patch.object(sys, "platform", "linux"),
        ):
            speed.main(argv=["--root", str(self.root), "--submit", "--now"])
            self.assertTrue(call.call_args.kwargs["now"])
        with redirect_stderr(io.StringIO()):
            for extra in (["--name", "../outside"], ["--mode", "reuse", "--now"], []):
                with self.assertRaises(SystemExit):
                    speed.main(argv=["--root", str(self.root), "--submit", *extra])

    @unittest.skipUnless(sys.platform.startswith("linux"), "Linux wait4 units")
    def test_measure(self) -> None:
        """Run an actual child and capture that process's resource use and exit code."""
        for command, exit_code in (("true", 0), ("false", 1)):
            stats = speed.measure(
                argv=[shutil.which(command)], env=os.environ.copy(), folder=self.root
            )
            self.assertEqual(stats["exit"], exit_code)
            self.assertGreater(stats["wall_s"], 0)
            self.assertGreaterEqual(stats["peak_rss_mib"], 0)
        (self.prefix / "lib/libgcc_s.so.1").unlink()
        with self.assertRaises(FileNotFoundError):
            speed.environment(root=self.root)

    def test_preflight(self) -> None:
        """Reject unmanaged or mismatched inputs before any queue operation."""
        with patch.object(subprocess, "check_output", side_effect=["", "id", ""]):
            with self.assertRaisesRegex(ValueError, "missing committed"):
                self.make_plan()
        marker = self.work / "important"
        marker.write_text("keep")
        with self.assertRaisesRegex(ValueError, "non-empty"):
            self.make_plan()
        self.assertEqual(marker.read_text(), "keep")
        marker.unlink()
        with patch.object(shutil, "copyfile", side_effect=lambda a, b: b.write_text("interrupted")):
            with self.assertRaisesRegex(ValueError, "changed during"):
                self.make_plan()
        (self.source / "inputs" / f"{speed.SAMPLES[1]}.fastq.gz").write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "Wrong input size"):
            self.make_plan()
        (self.source / "protocol/design/runs.tsv").write_text("wrong")
        with self.assertRaisesRegex(ValueError, "Design differs"):
            self.make_plan()
        (self.source / "ks" / speed.PANEL).unlink()
        with self.assertRaisesRegex(ValueError, "v7 panel"):
            self.make_plan()
        linked = self.work.parent / "alias"
        linked.symlink_to(self.work, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "non-symlink"):
            speed.submit(root=self.root, work=linked, mode="paired", parallel=2, now=False)

    def test_allocation_above_worker_count(self) -> None:
        """Measure the scheduler grant separately from the fixed eight workers."""
        plan = self.make_plan(mode="reuse")
        with patch.dict(os.environ, {"SLURM_CPUS_PER_TASK": "25", "SLURM_CPUS_ON_NODE": "26"}):
            self.trial(plan=plan, index=0)
        saved = speed.load(path=self.work / speed.SAMPLES[0] / "pass.json")
        fast, old = saved["results"]
        self.assertEqual(old["method"], "v7")
        self.assertEqual(fast["slurm_cpus_per_task"], 25)
        self.assertEqual(fast["budget_cpus"], 26)
        self.assertAlmostEqual(fast["allocated_core_hours"], 26 * 2 / 3600)
        self.assertAlmostEqual(fast["cpu_efficiency_pct"], 100 / 52)
        self.assertEqual(
            fast["screen_arguments"][fast["screen_arguments"].index("--threads") + 1], "8"
        )

    def test_grant_boundaries(self) -> None:
        """Reject ambiguous and undersized jobs while supporting both Slurm count fields."""
        for bad in (
            {},
            {"SLURM_CPUS_PER_TASK": "4"},
            {"SLURM_CPUS_ON_NODE": "NaN"},
            {"SLURM_CPUS_ON_NODE": "8", "SLURM_NTASKS": "2"},
            {"SLURM_CPUS_ON_NODE": "8", "SLURM_JOB_NUM_NODES": "2"},
            {"SLURM_CPUS_ON_NODE": "4", "SLURM_CPUS_PER_TASK": "8"},
        ):
            with (
                self.subTest(bad=bad),
                patch.dict(os.environ, bad, clear=True),
                self.assertRaisesRegex(ValueError, "SLURM_CPUS"),
            ):
                speed.allocation(index=2, count=4)
        with (
            patch.object(speed.os, "sched_getaffinity", return_value={0}),
            self.assertRaisesRegex(ValueError, "affinity"),
        ):
            speed.allocation(index=0, count=4)
        for field in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"):
            with patch.dict(os.environ, {field: "9"}, clear=True):
                grant = speed.allocation(index=3, count=4)
                self.assertEqual(grant["budget_cpus"], 9)
                self.assertEqual(grant["budget_source"], field)

    def test_external_launcher(self) -> None:
        """Use the external script in the snapshot without modifying the checkout."""
        plan = speed.snapshot(work=self.work, root=self.root, mode="reuse", checkout=self.repo)
        runner = self.work / "source" / speed.SCRIPT
        self.assertEqual(runner.read_bytes(), speed.HERE.read_bytes())
        self.assertTrue(plan["external_launcher"])
        self.assertEqual(speed.digest(path=runner), plan["code"][str(speed.SCRIPT)])
        self.assertEqual((self.repo / speed.SCRIPT).read_text(), "test")
        source = self.source / speed.SAMPLES[0] / "ks"
        (source / "screen.command.json").write_text('{"exit":1}')
        with (
            patch.object(speed, "measure") as timed,
            self.assertRaisesRegex(ValueError, "archived command"),
        ):
            speed.pair(work=self.work, plan=plan, index=0)
        timed.assert_not_called()

    def test_dispatch(self) -> None:
        """Dispatch isolated workers and collectors with the submitted plan."""
        with (
            patch.object(speed, "verify", return_value={"plan": 1}),
            patch.object(speed, "pair") as pair,
            patch.object(speed, "report") as report,
            patch.dict(os.environ, {"SLURM_ARRAY_TASK_ID": "2"}),
        ):
            speed.main(argv=["--worker", "--key", "abc"])
            speed.main(argv=["--collect", "--key", "abc"])
            self.assertEqual(pair.call_args.kwargs["index"], 2)
            self.assertEqual(report.call_args.kwargs["plan"], {"plan": 1})
        with patch.object(sys, "platform", "darwin"), redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                speed.main(argv=["--submit"])
        plan = self.make_plan()
        folder = self.source / speed.SAMPLES[0] / "ks"
        (folder / "complete.json").unlink()
        self.trial(plan=plan, index=0)
        saved = self.work / speed.SAMPLES[0] / "pass.json"
        data = speed.load(path=saved)
        self.assertEqual(len(data["results"]), 2)
        data["results"].pop()
        speed.save(path=saved, record=data)
        with self.assertRaisesRegex(ValueError, "Missing screen"):
            speed.summarise(work=self.work, plan=plan)
        data["plan"] = "stale"
        speed.save(path=saved, record=data)
        with self.assertRaisesRegex(ValueError, "Stale"):
            speed.summarise(work=self.work, plan=plan)


class TestImports(unittest.TestCase):
    """Check exact source selection for the two distinct child processes."""

    def test_reference_hash(self) -> None:
        """Detect the installed reference independently of checkout imports."""
        import kmersutra

        root = Path(kmersutra.__file__).resolve().parent
        with patch.object(speed.importlib.util, "find_spec", return_value=None):
            with self.assertRaisesRegex(RuntimeError, "interpreter"):
                speed.reference()
        with patch.object(speed, "ORIGINAL", {"__init__.py": "not-a-checksum"}):
            with self.assertRaisesRegex(ValueError, "unmodified"):
                speed.reference()
        with patch.object(
            speed, "ORIGINAL", {"__init__.py": speed.digest(path=root / "__init__.py")}
        ):
            self.assertEqual(speed.reference(), root)

    def test_cli_origin_and_switch(self) -> None:
        """Check both CLI argument lists and reject an unintended installation."""
        from kmersutra.cli import screen_reads_for_clade_kmers as cli

        with patch.object(speed, "reference", return_value=Path("/other")):
            with self.assertRaisesRegex(RuntimeError, "import location"):
                speed.screen(fast=False)
        for fast in [True, False]:
            with (
                patch.object(sys, "path", list(sys.path)),
                patch.object(sys, "argv", ["script", "mode", "--help"]),
                patch.object(cli, "main") as call,
                patch.object(speed, "reference", return_value=speed.REPO / "kmersutra"),
                redirect_stderr(io.StringIO()),
            ):
                speed.screen(fast=fast)
                call.assert_called_once()
                self.assertEqual(
                    sys.argv, ["script", "--help"] + (["--fast_exact"] if fast else [])
                )
