"""Tests for provenance, safe restart, read reconciliation and the real tools."""

import contextlib
import gzip
import io
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import features
import panel
import report
import run
import screen
import support


class Workflow(unittest.TestCase):
    """Use a separate output directory and a fixed, non-biological fixture per test."""

    def setUp(self):
        """Isolate each filesystem test and register automatic cleanup."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.refs, self.runs, self.truth = panel.inputs(smoke=True)
        self.params = {"root": self.root, "smoke": True, "refs": self.refs}
        self.path = self.root / "data.tsv"

    def test_tsv(self):
        """Check missing headers, row width and atomic consistency."""
        support.table(path=self.path, rows=[{"id": "one"}])
        self.assertEqual(list(support.records(path=self.path)), [{"id": "one"}])
        for bad in ["id\tid\na\tb\n", "id\na\tb", "id\tk\na\n", ""]:
            self.path.write_text(bad)
            with self.assertRaises(ValueError):
                list(support.records(path=self.path))
        with self.assertRaises(ValueError):
            support.table(path=self.path, rows=[{"wrong": "x"}], fields=["id"])

    def test_download(self):
        """Verify resume, fresh checksum failure, unknown hosts and pre-existing corruption."""
        row = {
            "url": "https://ftp.sra.ebi.ac.uk/test",
            "md5": "900150983cd24fb0d6963f7d28e17f72",
            "bytes": "3",
        }
        tmp = self.root / "data.tsv.part"
        with self.assertRaises(ValueError):
            support.download(entry=dict(row, url="https://test.invalid"), dest=self.path)
        self.path.write_bytes(b"abc")
        support.download(entry=row, dest=self.path)
        with self.assertRaises(ValueError):
            support.download(entry=dict(row, bytes="1"), dest=self.path)
        self.path.unlink()
        tmp.write_bytes(b"ab")
        with patch(
            "support.subprocess.run",
            side_effect=[subprocess.CompletedProcess([], 33), subprocess.CompletedProcess([], 0)],
        ) as fetch:
            with self.assertRaises(FileNotFoundError):
                support.download(entry=row, dest=self.path)
            self.assertEqual(fetch.call_count, 2)
        tmp.write_bytes(b"abc")
        with patch("support.subprocess.run", return_value=subprocess.CompletedProcess([], 0)):
            support.download(entry=row, dest=self.path)
        self.assertEqual(self.path.read_bytes(), b"abc")
        self.path.unlink()
        tmp.write_bytes(b"bad")
        with (
            patch("support.subprocess.run", return_value=subprocess.CompletedProcess([], 0)),
            self.assertRaises(FileNotFoundError),
        ):
            support.download(entry=row, dest=self.path)

    def test_stage(self):
        """Never publish an empty stage or reuse a changed output."""
        folder = self.root / "stage"
        path = folder / "file"
        args = {"folder": folder, "outputs": ["file"]}
        with self.assertRaises(FileNotFoundError):
            support.stage(**args, action=None)
        folder.mkdir()
        path.touch()
        with self.assertRaises(FileExistsError):
            support.stage(**args, action=path.touch)
        (folder / ".incomplete").touch()
        with self.assertRaises(ValueError):
            support.stage(**args, action=path.touch)
        with self.assertLogs("independent", level="WARNING"):
            support.stage(**args, action=lambda: path.write_text("expected"))
        support.stage(**args, action=None)
        path.write_text("changed")
        with self.assertRaises(ValueError):
            support.stage(**args, action=None)
        with self.assertRaises(RuntimeError):
            support.execute(argv=["false"], folder=self.root, name="broken")
        self.assertEqual(json.loads((self.root / "broken.command.json").read_text())["exit"], 1)

    def test_version_guards(self):
        """Prevent accidental tool substitution or reuse under another plan."""
        with patch("support.shutil.which", return_value=None), self.assertRaises(FileNotFoundError):
            support.environments()
        with (
            patch("support.shutil.which", return_value="tool"),
            patch("importlib.metadata.version", return_value="0"),
            self.assertRaises(ValueError),
        ):
            support.environments()
        with patch("support.environments", return_value={"test": "1"}):
            key = support.freeze(root=self.root, smoke=True)
            self.assertEqual(len(key), 64)
            self.assertEqual(support.freeze(root=self.root, smoke=True), key)
            with self.assertRaises(ValueError):
                support.freeze(root=self.root, smoke=False)
        (self.root / "release.json").write_text("{}")
        (self.root / "extra.py").touch()
        with (
            patch("support.HERE", self.root),
            patch("support.DESIGN", self.root),
            self.assertRaisesRegex(ValueError, "Code or design"),
        ):
            support.freeze(root=self.root, smoke=False)
        with (
            run.exclusive(path=self.path),
            self.assertRaises(RuntimeError),
            run.exclusive(path=self.path),
        ):
            self.fail("Unexpected second lock")

    def test_inputs(self):
        """Verify every species receives identical sequence records across methods."""
        panel.acquire(**self.params, runs=self.runs)
        shared = self.root / "shared"
        shared.mkdir()
        panel.prepare(**self.params)
        self.assertEqual(
            (shared / "common.fna").read_bytes(),
            b"".join((shared / (r["accession"] + ".fna")).read_bytes() for r in self.refs),
        )
        self.assertEqual(len((shared / "seq.map").read_text().splitlines()), 3)
        with patch("panel.download") as mock:
            panel.acquire(root=self.root, smoke=False, refs=self.refs, runs=self.runs)
            self.assertEqual(mock.call_count, 4)
        with self.assertRaises(ValueError):
            panel.prepare(root=self.root, smoke=False, refs=[dict(self.refs[0], md5="bad")])
        with self.assertRaises(ValueError):
            panel.prepare(root=self.root, smoke=True, refs=[dict(self.refs[0], bp="4")])
        with gzip.open(
            self.root / "inputs" / (self.refs[0]["accession"] + ".fna.gz"), "wt"
        ) as handle:
            handle.write("missing header\n")
        with self.assertRaises(ValueError):
            panel.prepare(**self.params)
        (self.root / "unknown").mkdir()
        with self.assertRaises(ValueError):
            panel.database(root=self.root, kind="unknown", threads=1)
        (self.root / "inputs" / "bad.fastq.gz").touch()
        with self.assertRaises(ValueError):
            screen.analyse(
                root=self.root,
                refs=self.refs,
                run=dict(self.runs[0], sample="bad", bytes="3"),
                threads=1,
            )

    def test_resume_parent(self):
        """Reject duplicate records, changed parent blocks and inconsistent counters."""
        folder = self.root / "k2_0.00"
        folder.mkdir()
        raw = folder / "parent.kraken.gz"
        line = "C\ta\t3\t10\t3:1\n"
        opts = {
            "root": self.root,
            "work": self.root,
            "ids": {"3"},
            "run": {"reads": "1", "bases": "10"},
            "threads": 1,
            "parent": {"3": 1},
        }
        raw.write_bytes(gzip.compress((line + line).encode()))
        with self.assertRaises(ValueError):
            screen.perseus(**opts)
        raw.write_bytes(gzip.compress(line.encode()))
        sub = self.root / "perseus" / "part_00000"
        sub.mkdir(parents=True)
        (sub / "decisions.tsv.gz").write_bytes(b"dummy")
        (sub / "counts.json").write_text('{"sha256":"wrong"}')
        with patch("screen.stage"), self.assertRaises(ValueError):
            screen.perseus(**opts)
        raw.write_bytes(gzip.compress(b""))
        with self.assertRaises(ValueError):
            screen.perseus(**opts)

    def test_cli(self):
        """Reject invalid requests and dispatch named, single-step work."""
        root = ["--root", str(self.root)]
        with contextlib.redirect_stderr(io.StringIO()):
            for extra in (["--sample", "none"], ["--threads", "0"], ["--root", "with space"]):
                with self.assertRaises(SystemExit):
                    run.main(argv=root + ["--stage", "check"] + extra)
            with self.assertRaises(SystemExit):
                run.main(argv=root + ["--stage", "analyse", "--sample", "x"])
        with patch("run.freeze"), patch("run.build") as build, patch("run.analyse") as analyse:
            run.main(argv=root + ["--stage", "analyse", "--sample", "ERR3152366"])
            self.assertTrue(build.call_args.kwargs["verify"])
            self.assertEqual(analyse.call_count, 1)
        with patch("run.freeze"), patch("run.acquire") as fetch:
            run.main(argv=root + ["--stage", "fetch"])
            fetch.assert_called_once()
        with patch("run.freeze"), patch("run.report") as render:
            run.main(argv=root + ["--stage", "report"])
            render.assert_called_once()
        with patch("run.freeze"), patch("run.build") as build:
            run.main(argv=root + ["--stage", "build"])
            build.assert_called_once()
        with patch("run.freeze"):
            run.main(argv=root + ["--stage", "check"])

    def test_refuse_incomplete(self):
        """Detect an incomplete comparison before scoring."""
        (self.root / "plan.json").write_text("{}")
        with self.assertRaises(FileNotFoundError):
            report.report(root=self.root, refs=self.refs, runs=self.runs, truth=self.truth)
        place = self.root / panel.DUMMY / "checked"
        place.mkdir(parents=True)
        (place / "data.json").write_text('{"plan":"outdated"}')
        with patch("report.stage"), self.assertRaises(ValueError):
            report.collate(
                root=self.root, folder=self.root, refs=self.refs, runs=self.runs, truth=self.truth
            )

    @unittest.skipUnless(os.getenv("KS_TOOL_TEST") == "1", "Set KS_TOOL_TEST=1 for native tools")
    def test_real_end_to_end(self):
        """Exercise real builders, model, screening, reporting and verified restart."""
        options = ["--root", str(self.root), "--stage", "smoke", "--threads", "2"]
        run.main(argv=options)
        root = self.root / "smoke"
        results = root / "results"
        initial = support.digest(path=results / "evidence.zip")
        run.main(argv=options)
        self.assertEqual(initial, support.digest(path=results / "evidence.zip"))
        self.assertIn("Synthetic software check", (results / "summary.html").read_text())
        rows = list(support.records(path=results / "primary.tsv"))
        self.assertEqual(len(rows), 4)
        self.assertEqual({r["expected"] for r in rows}, {"2"})
        self.assertEqual({r["recovered"] for r in rows}, {"2"})
        self.assertEqual({r["additional"] for r in rows}, {"0"})
        self.assertEqual(len(list(support.records(path=results / "settings.tsv"))), 39)
        raw = root / "example.kraken"
        raw.write_bytes(
            gzip.decompress((root / panel.DUMMY / "k2_0.00" / "parent.kraken.gz").read_bytes())
        )
        features.extract(raw=raw, out=root / "features", db=root / "ete", threads=1)
        self.assertTrue((root / "features" / "manifest.json").is_file())
        with (
            patch("perseus.commands.extract.fetch_feature_maps", return_value=(1, [], {}, 0)),
            self.assertRaises(ValueError),
        ):
            features.extract(raw=raw, out=root / "invalid", db=root / "ete", threads=1)
        with patch("features.Pool"), self.assertRaises(ValueError):
            features.extract(raw=raw, out=root / "empty", db=root / "ete", threads=1)
