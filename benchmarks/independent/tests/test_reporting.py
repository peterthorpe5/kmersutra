"""Test the corrected full parser and report on inert data without native tools."""

import gzip
import hashlib
import json
import sys
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import features
import panel
import report
import screen
import support


class Replay(TestCase):
    """Use a non-biological block with 11 no-calls and a positive parent for every row."""

    def setUp(self):
        """Set up labels, a synthetic block and inert command output locations."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.refs, runs, self.truth = panel.inputs(smoke=True)
        self.taxon = self.refs[0]["taxid"]
        self.sample = "PARSER_FIXTURE"
        self.n = 100_000
        (self.root / "inputs").mkdir()
        reads = self.root / "inputs" / (self.sample + ".fastq.gz")
        reads.write_bytes(b"stub")
        self.runinfo = dict(
            runs[0],
            sample=self.sample,
            reads=str(self.n),
            bases=str(10 * self.n),
            bytes="4",
            md5=hashlib.md5(b"stub", usedforsecurity=False).hexdigest(),
        )
        for name in ("plan.json", "original_plan.json", "amendment.json", "resume.py"):
            (self.root / name).write_text("{}")
        (self.root / "shared").mkdir()
        for name in ("inventory.tsv", "seq.map"):
            (self.root / "shared" / name).write_text("test")
        self.calls = []
        self.actions = dict(root=self.root, refs=self.refs, run=self.runinfo, threads=8)

    def fake(self, *, folder: Path, name: str, argv: list) -> None:
        """Record an external invocation and supply its minimal inert outputs.

        Args:
            folder: Working directory of the simulated command.
            name: Name of the original tool.
            argv: Original separate arguments.

        Returns:
            None. Records contain no sequences.
        """
        self.calls.append(name)
        t = self.taxon
        n = self.n
        if name == "krakenuniq":
            (folder / "report.tsv").write_text(
                "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n"
                f"100\t{n}\t0\t1\t0\t1\t1\tno rank\troot\n"
                f"100\t{n}\t{n}\t1\t0\t1\t{t}\tspecies\tdummy\n"
            )
        elif name == "kraken2":
            (folder / "report.tsv").write_text(
                f"100\t{n}\t0\tR\t1\troot\n100\t{n}\t{n}\tS\t{t}\tdummy\n"
            )
            if folder.name == "k2_0.00":
                with (folder / "parent.kraken").open("w") as raw:
                    for i in range(n):
                        raw.write(f"C\tread{i}\t{t}\t10\t{t}:1\n")
        elif name == "extract":
            (folder / "shards").mkdir()
        elif name == "filter":
            self.assertEqual(argv[-1], 667)
            with (folder / "filtered.tsv").open("w") as out:
                out.write("sequence_id\tkraken_taxid\tlength\tchosen_rank\tperseus_taxid\n")
                for i in range(n):
                    out.write(f"read{i}\t{t}\t10\tspecies\t{0 if i < 11 else t}\n")
        elif name == "screen":
            for file in (
                "species_detection_calls.tsv",
                "sample_species_kmer_evidence.tsv",
                "screen_reads.log",
            ):
                (folder / file).write_text("test")
        else:
            self.fail(name)

    def test_reconcile(self):
        """Verify read totals, no parent fallback, reuse and the archived audit."""
        evidence = {
            r["taxid"]: dict(
                n_exact_hits=0, n_unique_kmers=0, n_positive_sequences=0, n_k_values_positive=0
            )
            for r in self.refs
        }
        assignments = {k: dict(call="not_detected", report_layer="not_detected") for k in evidence}
        calls = {p: assignments for p in ("lineage_aware", "conservative", "strict")}
        with (
            patch.object(screen, "execute", self.fake),
            patch.object(screen, "kmer_calls", return_value=(evidence, calls)),
        ):
            screen.analyse(**self.actions)
            self.assertEqual(len(self.calls), 7)
            self.calls.clear()
            screen.analyse(**self.actions)
            self.assertEqual(self.calls, [])
        packed = report.report(
            root=self.root, refs=self.refs, runs=[self.runinfo], truth=self.truth
        )
        rows = list(support.records(path=packed.parent / "perseus_resolution.tsv"))
        self.assertEqual(
            rows,
            [
                dict(
                    sample=self.sample,
                    total_reads="100000",
                    chosen_species_rank="100000",
                    resolved_species_reads="99989",
                    species_taxid_zero="11",
                    other_ranks_or_withheld="0",
                )
            ],
        )
        audit = list(support.records(path=packed.parent / "read_audit.tsv"))
        self.assertEqual(sum(int(row["perseus_reads"]) for row in audit), self.n)
        self.assertEqual(len(list(support.records(path=packed.parent / "settings.tsv"))), 39)
        self.assertEqual(len(list(support.records(path=packed.parent / "primary.tsv"))), 4)
        with zipfile.ZipFile(packed) as zipped:
            self.assertIsNone(zipped.testzip())
            self.assertIn("species_taxid_zero", zipped.read("perseus_resolution.tsv").decode())
            self.assertIn("Perseus identification checks", zipped.read("summary.html").decode())
            for member in ("amendment.json", "original_plan.json", "plan.json", "resume.py"):
                self.assertIn(member, zipped.namelist())
            data = json.loads(zipped.read(f"{self.sample}/checked/data.json"))
            self.assertEqual(data["refined"], {self.taxon: 99_989})
        path = self.root / self.sample / "perseus/part_00000/decisions.tsv.gz"
        with gzip.open(path, "rt") as stream:
            self.assertEqual(sum(1 for _ in stream), 100_001)

    def test_invalid_totals(self):
        """Prevent report creation if unresolved IDs leak into species counts."""
        place = self.root / self.sample / "checked"
        place.mkdir(parents=True)
        data = dict(
            plan=support.digest(path=self.root / "plan.json"),
            reads=self.n,
            ranks={"species": self.n},
            refined={"0": self.n},
        )
        path = place / "data.json"
        path.write_text(json.dumps(data))
        (place / "complete.json").write_text(json.dumps({"data.json": support.digest(path=path)}))
        with self.assertRaisesRegex(ValueError, "Invalid provenance"):
            report.report(root=self.root, refs=self.refs, runs=[self.runinfo], truth=self.truth)

    def test_database_stubs(self):
        """Exercise the release's database output contracts using empty command recorders."""
        (self.root / "shared/common.fna").write_text("placeholder")
        with patch.object(panel, "execute") as call:
            for kind in ("k2", "ku", "ete", "ks"):
                (self.root / kind).mkdir()
                panel.database(root=self.root, kind=kind, threads=8)
            self.assertEqual(call.call_count, 4)
        with patch.object(panel, "stage") as stage:
            panel.build(root=self.root, refs=self.refs, smoke=True, threads=8)
            self.assertEqual(stage.call_count, 5)

    def test_extraction_stubs(self):
        """Check the worker file inventory using dummy empty chunks and fake modules."""
        pe = MagicMock()
        pe.N_CHANNELS = 1
        pe.collect_unique_taxids.return_value = [9]
        pe.fetch_feature_maps.return_value = (9, [9], "a", "b")
        pd = MagicMock()
        pool = MagicMock()
        pool.return_value.__enter__.return_value.imap_unordered.return_value = [None]
        stubs = {"perseus.commands": SimpleNamespace(extract=pe), "pandas": pd}
        with patch.dict(sys.modules, stubs), patch.object(features, "Pool", pool):
            for i in range(3):
                out = self.root / f"shards{i}"
                opts = dict(raw=self.root / "mock", out=out, db=self.root, threads=1)
                if i == 0:
                    pd.read_csv.side_effect = lambda *args, out=out, **kwargs: (
                        (out / "part-000.pt").touch() or MagicMock()
                    )
                    features.extract(**opts)
                    self.assertTrue((out / "manifest.json").exists())
                elif i == 1:
                    pd.read_csv.side_effect = None
                    with self.assertRaisesRegex(ValueError, "No model inputs"):
                        features.extract(**opts)
                else:
                    pe.fetch_feature_maps.return_value = (9, [], "a", "b")
                    with self.assertRaisesRegex(ValueError, "Unrecognised"):
                        features.extract(**opts)
