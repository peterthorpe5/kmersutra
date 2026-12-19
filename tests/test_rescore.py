"""Exercise evidence replay, native preset parity, reporting and failure handling."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import tempfile
import unittest
import warnings
import zipfile
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from kmersutra import rescore as rs
from kmersutra.cli import rescore as cli


HEADER = "sample_id\tspecies_name\tclade\t" + "\t".join(rs.COUNTS) + "\n"
BODY = (
    "A\tGroup top\tG\t100\t100\t20\t3\t101\t100\t0\n"
    "A\tOther small\tG\t22\t22\t10\t2\t101\t22\t0\n"
    "A\tGroup sibling\tG\t40\t40\t10\t2\t101\t40\t0\n"
    "A\tNovel none\tG\t0\t0\t0\t0\t0\t0\t0\n"
)


class ReplayTests(unittest.TestCase):
    """Use a generated four-species fixture with a same-genus competitor."""

    def setUp(self):
        """Create a fresh evidence cache and test directory for each run."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.input = self.root / rs.EVIDENCE
        self.input.write_text(HEADER + BODY, encoding="utf-8")
        self.grid = self.root / "params.tsv"
        self.output = self.root / "out"

    def archive(
        self, *, truth: str = "1", bad_sample: bool = False, drop: bool = False
    ) -> dict[str, bytes]:
        """Create a small independent archive for both success and corruption tests.

        Args:
            truth: First truth taxid, normally 1.
            bad_sample: Use a disallowed run identifier.
            drop: Deliberately omit a reference row.

        Returns:
            Archive members, including control sets defined independently of replay.
        """
        run = "../A" if bad_sample else "A"
        design = {
            "design/runs.tsv": f"sample\tcommunity\tplatform\n{run}\tD\tTest\n",
            "design/references.tsv": "taxid\tspecies\n1\tGroup top\n2\tOther small\n3\tGroup sibling\n"
            + ("" if drop else "4\tNovel none\n"),
            "design/truth.tsv": f"community\ttaxid\nD\t{truth}\nD\t2\nD\t4\n",
        }
        payload = {"protocol/" + n: v.encode() for n, v in design.items()}
        payload["plan.json"] = json.dumps(
            {"files": {k: hashlib.sha256(v.encode()).hexdigest() for k, v in design.items()}}
        ).encode()
        sample = rs.load_source(source=self.input)[0][0]
        _, calls = rs.evaluate(sample=sample, profile=rs.scenarios()[0])
        path = self.root / "control.tsv"
        rs._write(dest=path, rows=calls)
        payload["A/ks/" + rs.EVIDENCE] = self.input.read_bytes()
        payload["A/ks/" + rs.CALLS] = path.read_bytes()
        payload["A/ks/complete.json"] = json.dumps(
            {n: hashlib.sha256(payload["A/ks/" + n]).hexdigest() for n in [rs.EVIDENCE, rs.CALLS]}
        ).encode()
        payload["settings.tsv"] = (
            "sample\tmethod\tsetting\trecovered_taxids\tadditional_taxids\tmissed_taxids\n"
            "A\tKmerSutra\tlineage_aware\t1\t\t2|4\n"
            "A\tKmerSutra\tconservative\t1|2\t\t4\n"
            "A\tKmerSutra\tstrict\t1\t\t2|4\n"
        ).encode()
        return payload

    def pack(self, *, members: dict[str, bytes], repeat: bool = False) -> Path:
        """Store a test archive using the protocol layout.

        Args:
            members: Archived files.
            repeat: Deliberately include a duplicate archive entry.

        Returns:
            Path to the archive.
        """
        path = self.root / "evidence.zip"
        with zipfile.ZipFile(path, "w") as output:
            for name, body in members.items():
                output.writestr(name, body)
            if repeat:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)
                    output.writestr("settings.tsv", b"invalid")
        return path

    def test_reconstruct_archive_and_grid(self):
        """Verify all controls and show a gain without bypassing consolidation."""
        source = self.pack(members=self.archive())
        before = source.read_bytes()
        audit = rs.run(source=source, output=self.output)
        self.assertEqual(audit["settings"], 27)
        self.assertEqual(audit["verified_control_sets"], 3)
        self.assertEqual(audit["verified_baseline_rows"], 4)
        self.assertEqual(source.read_bytes(), before)
        self.assertEqual(audit["raw_reads_processed"], 0)
        self.assertEqual(json.loads((self.output / "audit.json").read_text()), audit)
        for name, sha in audit["sha256"].items():
            self.assertEqual(hashlib.sha256((self.output / name).read_bytes()).hexdigest(), sha)
        with (self.output / "summary.tsv").open() as stream:
            stats = {r["scenario"]: r for r in csv.DictReader(stream, delimiter="\t")}
        self.assertEqual(stats["lineage_aware"]["effective_min_markers"], "25")
        self.assertEqual(stats["mixed_22"]["effective_min_markers"], "22")
        self.assertEqual(stats["mixed_08"]["effective_min_markers"], "20")
        self.assertEqual(stats["mixed_22"]["recovered"], "2")
        self.assertEqual(stats["mixed_23"]["recovered"], "1")
        self.assertEqual(stats["mixed_22"]["added"], "1")
        self.assertEqual(stats["mixed_22"]["additional"], "0")
        self.assertEqual(stats["mixed_22"]["f1"], "0.8")
        with (self.output / "calls.tsv").open() as stream:
            data = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(data), 27 * 4)
        self.assertTrue(
            all(
                row["call"] == "not_detected" for row in data if row["species_name"] == "Novel none"
            )
        )
        changed = {r["species_name"]: r for r in data if r["scenario"] == "mixed_08"}
        self.assertEqual(changed["Other small"]["change"], "added")
        self.assertEqual(
            changed["Group sibling"]["consolidation_reason"], "dominated_same_genus_neighbour"
        )
        self.assertEqual(changed["Group sibling"]["change"], "unchanged")
        html = (self.output / "index.html").read_text()
        self.assertNotIn("__PAYLOAD__", html)
        self.assertIn('"verified_baseline_rows":4', html)
        self.assertIn('type="range"', html)
        with self.assertRaises(FileExistsError):
            rs.run(source=source, output=self.output)

    def test_native_table_multiple_samples_and_fuzzy_support(self):
        """Keep samples independent and never infer truth from unlabelled evidence."""
        text = (
            HEADER
            + BODY
            + "B\tOther small\tG\t22\t22\t8\t2\t101\t22\t0\nC\tOther small\tG\t22\t22\t8\t2\t101\t19\t3\n"
        )
        path = self.root / "many.tsv.gz"
        path.write_bytes(gzip.compress(text.encode()))
        self.grid.write_text(
            "name\tpreset\tmin_mixed_species_fraction\tmin_exact_hits\n"
            "allow\tlineage_aware\t0.2\t19\nblank\tstrict\t\t\n"
        )
        cli.main(
            argv=["--evidence", str(path), "--out-dir", str(self.output), "--grid", str(self.grid)]
        )
        with (self.output / "summary.tsv").open() as stream:
            stats = {
                (r["sample_id"], r["scenario"]): r for r in csv.DictReader(stream, delimiter="\t")
            }
        self.assertEqual(stats["B", "lineage_aware"]["reported"], "1")
        self.assertEqual(stats["C", "lineage_aware"]["reported"], "0")
        self.assertEqual(stats["C", "allow"]["reported"], "1")
        self.assertEqual(stats["A", "allow"]["reported"], "2")
        self.assertEqual(stats["C", "allow"]["recall"], "")
        self.assertEqual(stats["B", "blank"]["removed"], "1")
        self.assertEqual(len(stats), 15)

    def test_prevent_unsafe_or_malformed_settings(self):
        """Reject matching changes, non-finite fractions, duplicate names and bad floors."""
        for line in [
            "max_mismatches\nx\tstrict\t1",
            "same_genus_reportable_min_fraction\nx\tstrict\t-1",
            "min_mixed_species_fraction\nx\tstrict\tnan",
            "min_exact_hits\nx\tstrict\t2.2",
            "min_unique_kmers\tx\tstrict\t0",
            "min_unique_kmers\nx\tstrict\t0",
            "min_positive_sequences\tx",
            "min_total_hits\tmin_total_hits\nx\tstrict\t1\t2",
            "min_total_hits\n../a\tstrict\t1",
            "min_total_hits\nstrict\tlegacy\t3",
            "min_best_k\nx\tunknown\t20",
            "min_total_hits\nx\tlegacy\t1\nx\tlegacy\t1",
            "min_confidence_score\nx\tlegacy\t1.2",
        ]:
            self.grid.write_text("name\tpreset\t" + line + "\n")
            with self.subTest(line=line), self.assertRaises(ValueError):
                rs.scenarios(grid=self.grid)
        with patch.object(rs, "MAX_SCENARIOS", 3), self.assertRaises(ValueError):
            rs.scenarios()
        self.grid.write_bytes(b"0" * 1_048_577)
        with self.assertRaisesRegex(ValueError, "1 MiB"):
            rs.scenarios(grid=self.grid)

    def test_bad_data(self):
        """Fail on truncated or duplicate rows and invalid counts before scoring."""
        for body in [
            "",
            BODY + BODY,
            BODY.replace("100\t100", "99\t100"),
            BODY.replace("40", "-1"),
            BODY.replace("20", "0"),
            BODY.replace("Group top", ""),
            BODY.replace("20", "20\t20"),
            BODY.replace("20", "\x00"),
            BODY.replace("A\t", "\t"),
        ]:
            with self.subTest(body=body), self.assertRaises(ValueError):
                rs._evidence(data=(HEADER + body).encode())
        with self.assertRaisesRegex(ValueError, "full species"):
            rs._evidence(
                data=(HEADER.rstrip() + "\tcall\n" + BODY.splitlines()[0] + "\tdummy\n").encode()
            )
        with patch.object(rs, "LIMIT", 1), self.assertRaises(ValueError):
            rs.load_source(source=self.input)
        with patch.object(rs, "MAX_ROWS", 3), self.assertRaises(ValueError):
            rs.run(source=self.input, output=self.output)
        with (
            patch.object(rs, "_hash", side_effect=["a", "b"]),
            self.assertRaisesRegex(ValueError, "changed"),
        ):
            rs.run(source=self.input, output=self.output)
        self.assertFalse(self.output.exists())

    def test_nul_in_header_or_field_stops_publication(self) -> None:
        """Reject NUL in optional headers and quoted fields on all supported Pythons."""
        source = self.root / f"{rs.EVIDENCE}.gz"
        for header, value in (("no\x00te", "valid"), ("note", '"bad\x00value"')):
            body = HEADER.rstrip("\n") + "\t" + header + "\n"
            body += "".join(f"{line}\t{value}\n" for line in BODY.splitlines())
            data = body.encode("utf-8")
            source.write_bytes(gzip.compress(data))
            with self.subTest(header=header, value=value):
                with self.assertRaises(ValueError) as caught:
                    rs.run(source=source, output=self.output)
                self.assertEqual(
                    str(caught.exception),
                    f"{rs.EVIDENCE} contains a NUL byte at offset {data.index(0)}",
                )
                self.assertFalse(self.output.exists())

    def test_do_not_replace_results(self):
        """Leave a competing report untouched if it appears during generation."""

        def competing_export(**kwargs) -> str:
            """Simulate another exporter creating the target before publication.

            Args:
                **kwargs: Unused arguments to the page renderer.

            Returns:
                Temporary page contents.
            """
            self.output.mkdir()
            (self.output / "keep").write_text("original")
            return "test"

        with (
            patch.object(rs, "_html", side_effect=competing_export),
            self.assertRaises(FileExistsError),
        ):
            rs.run(source=self.input, output=self.output)
        self.assertEqual((self.output / "keep").read_text(), "original")
        self.assertFalse((self.output / "audit.json").exists())

    def test_zip_checks(self):
        """Reject corrupted sources, wrong truth, lost taxa and conflicting controls."""
        payload = self.archive()
        for key in ("A/ks/" + rs.EVIDENCE, "protocol/design/runs.tsv", "A/ks/" + rs.CALLS):
            source = self.pack(members={**payload, key: b"bad"})
            with self.assertRaisesRegex(ValueError, "Checksum"):
                rs.load_source(source=source)
        for args in ({"truth": "9"}, {"bad_sample": True}, {"drop": True}):
            with self.subTest(args=args), self.assertRaises(ValueError):
                rs.load_source(source=self.pack(members=self.archive(**args)))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            rs.load_source(source=self.pack(members=payload, repeat=True))
        with self.assertRaisesRegex(ValueError, "Missing"):
            rs.load_source(source=self.pack(members={}))
        with patch.object(rs, "LIMIT", 1), self.assertRaisesRegex(ValueError, "limit"):
            rs.load_source(source=self.pack(members=payload))
        with self.assertRaisesRegex(ValueError, "distinct numeric"):
            rs._labels(value="1|1")
        broken = payload.copy()
        damaged = "protocol/design/references.tsv"
        broken[damaged] = broken[damaged].replace(b"1\tGroup", b"x\tGroup")
        plan = json.loads(broken["plan.json"])
        plan["files"]["design/references.tsv"] = hashlib.sha256(broken[damaged]).hexdigest()
        broken["plan.json"] = json.dumps(plan).encode()
        with self.assertRaisesRegex(ValueError, "numeric taxids"):
            rs.load_source(source=self.pack(members=broken))
        for word in (b"1\t\t2", b"1|2\t\t2", b"1\t3\t2"):
            table = (
                payload["settings.tsv"].replace(b"1\t\t2", word)
                if word != b"1\t\t2"
                else payload["settings.tsv"].replace(b"strict", b"other")
            )
            with self.assertRaises(ValueError):
                rs.run(
                    source=self.pack(members={**payload, "settings.tsv": table}), output=self.output
                )
        sample = rs.load_source(source=self.pack(members=payload))[0][0]
        sample.original["Group top"]["call"] = "changed"
        with self.assertRaisesRegex(ValueError, "Baseline"):
            rs.evaluate(sample=sample, profile=rs.scenarios()[0])
        self.assertFalse(self.output.exists())

    def test_empty_report_and_html_safety(self):
        """Represent undefined precision explicitly and escape embedded JSON content."""
        source = self.pack(members=self.archive())
        sample = rs.load_source(source=source)[0][0]
        profile = dict(rs.scenarios()[0], name="none", min_unique_kmers=500)
        result, _ = rs.evaluate(sample=sample, profile=profile)
        self.assertEqual(result["precision"], "NA")
        self.assertEqual(result["recall"], 0)
        self.input.write_text(
            HEADER + BODY.replace("Novel none", "</script><script>bad()</script>")
        )
        rs.run(source=self.input, output=self.output)
        self.assertNotIn("<script>bad()", (self.output / "index.html").read_text())
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(argv=["--evidence", str(self.root / "missing"), "--out-dir", str(self.output)])
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(
                argv=[
                    "--evidence",
                    str(self.input),
                    "--out-dir",
                    str(self.output),
                    "--max-mismatches",
                    "1",
                ]
            )
