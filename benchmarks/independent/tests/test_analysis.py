"""Unit tests for taxon counting, ties, missing calls and manuscript tables."""

import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare
import panel
import report
import support


class Analysis(TestCase):
    """Exercise every scoring rule with independently specified expectations."""

    def setUp(self):
        """Create a temporary results directory for each test."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.path = self.root / "input.tsv"

    def test_public_metadata(self):
        """Verify full membership, assembly and run counts and species-rank taxids."""
        refs, runs, truth = panel.inputs(smoke=False)
        self.assertEqual(len(refs), 99)
        self.assertEqual(sum(int(r["bp"]) for r in refs), 479253228)
        self.assertEqual(len({r["accession"] for r in refs}), 99)
        self.assertEqual(len({r["taxid"] for r in refs}), 99)
        self.assertEqual(sum(int(r["bytes"]) for r in runs), 62598656215)
        self.assertEqual(
            [r["sample"] for r in runs], ["SRR13128014", "ERR3152366", "SRR13128013", "SRR13128012"]
        )
        self.assertEqual([r["sample"] for r in runs if r["role"] == "primary"], ["SRR13128014"])
        for r in refs + runs:
            self.assertRegex(r["md5"], r"^[0-9a-f]{32}$")
        by_id = {r["taxid"]: r["species"] for r in refs}
        nodes = {
            n.split("\t")[0]: n.split("\t")[4]
            for n in (support.DESIGN / "nodes.dmp").read_text().splitlines()
        }
        for key in by_id:
            self.assertEqual(nodes[key], "species")
        for group, count in (("D6331", 17), ("D6310", 10)):
            rows = [r for r in truth if r["community"] == group]
            self.assertEqual(len(rows), count)
            self.assertEqual(len({r["taxid"] for r in rows}), count)
            for r in rows:
                self.assertEqual(by_id[r["taxid"]], r["species"])
        self.assertEqual(sum(int(r["strains"]) for r in truth if r["community"] == "D6331"), 21)

    def test_classifier(self):
        """Reject malformed reports, taxonomy mismatches and incomplete reads."""
        native = "50\t3\t1\tR\t1\troot\n40\t2\t2\tS\t3\tmock\n50\t3\t3\tU\t0\tunclassified\n"
        self.path.write_text(native)
        options = {"path": self.path, "unique": False, "ids": {"3"}, "total": 6}
        self.assertEqual(compare.classifier_report(**options), ({"3": 2}, {}))
        for text in (
            native + native,
            "bad\n",
            native.replace("S\t3", "S\t4"),
            native.replace("S\t3", "G\t3"),
            native.replace("2\t2\tS", "3\t2\tS"),
            native.replace("3\t1", "3\t0"),
            "",
        ):
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                compare.classifier_report(**options)
        options["unique"] = True
        header = "# KU\n%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n"
        native = (
            "100\t6\t0\t560\t1\tNA\t1\tno rank\troot\n100\t6\t6\t117\t1\t0.1\t3\tspecies\tmock\n"
        )
        self.path.write_text(header + native)
        self.assertEqual(compare.classifier_report(**options), ({"3": 6}, {"3": 117}))
        for text in (native, header + native.replace("117", "-1")):
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                compare.classifier_report(**options)

    def test_parent_and_refinement(self):
        """Count only final species and require a one-to-one parent match."""
        self.assertEqual(
            compare.raw_record(line="C\ta\tMock (taxid 3)\t120\t3:100"), ("a", "3", 120)
        )
        self.assertEqual(compare.raw_record(line="U\tb\t0\t50\t0:20"), ("b", "0", 50))
        for bad in ("bad", "C\ta\t0\t10\t0:1", "U\ta\tmock\t-1\t1:3"):
            with self.assertRaises(ValueError):
                compare.raw_record(line=bad)
        header = "sequence_id\tlength\tkraken_taxid\tperseus_taxid\tchosen_rank\n"
        rows = "a\t120\t3\t3.000000\tspecies\nb\t120\t3\t3\tgenus\nc\t20\t0\t\t\n"
        args = {
            "path": self.path,
            "ids": {"3"},
            "expected": {"a": ("3", 120), "b": ("3", 120), "c": ("0", 20)},
        }
        self.path.write_text(header + rows)
        counts, ranks = compare.refinement(**args)
        self.assertEqual(counts, {"3": 1})
        self.assertEqual(ranks, {"genus": 1, "withheld": 1, "species": 1})
        for bad in [
            rows + rows,
            rows.split("c\t")[0],
            rows.replace("3.000000", "3.5"),
            rows.replace("a\t120", "a\t100"),
        ]:
            self.path.write_text(header + bad)
            with self.assertRaises(ValueError):
                compare.refinement(**args)

    def test_scores(self):
        """Check denominators, no-call handling and empty truth rejection."""
        m = compare.metrics(expected={"A", "B"}, reported={"A", "C", "D"})
        self.assertEqual((m["recovered"], m["missed"], m["additional"], m["f1"]), (1, 1, 2, 0.4))
        self.assertEqual(compare.metrics(expected={"B"}, reported=set())["precision"], "NA")
        with self.assertRaises(ValueError):
            compare.metrics(expected=set(), reported=set())

    def test_rules_and_ties(self):
        """Test threshold boundaries and all equal-recovery comparisons."""
        refs, runs, truth = panel.inputs(smoke=True)
        a, b = truth[0]["taxid"], truth[1]["taxid"]
        evidence = {
            r["taxid"]: {
                "n_exact_hits": 1,
                "n_unique_kmers": 1,
                "n_positive_sequences": 1,
                "n_k_values_positive": 1,
            }
            for r in refs
        }
        calls = {
            p: {
                k: {
                    "call": "test",
                    "report_layer": "reportable_species"
                    if (k == a or (p == "conservative" and k == b))
                    else "lineage_context",
                }
                for k in evidence
            }
            for p in compare.PRESETS
        }
        kwargs = {
            "run": runs[0],
            "refs": refs,
            "truth": truth,
            "evidence": evidence,
            "calls": calls,
            "k2": {c: Counter({b: 10, "27291": 11}) for c in compare.CONFIDENCES},
            "ku": Counter({a: 10, b: 50, "27291": 9}),
            "distinct": Counter({a: 100, b: 99, "27291": 300}),
            "refined": Counter({a: 10, b: 9}),
        }
        summary, species, pairs = compare.compare(**kwargs)
        primary = {r["method"]: r for r in summary if r["main_rule"]}
        self.assertEqual(len(summary), 39)
        self.assertEqual(len(primary), 4)
        self.assertEqual(primary["KrakenUniq"]["recovered_taxids"], a)
        self.assertEqual(primary["Perseus"]["recovered_taxids"], a)
        self.assertEqual(primary["Kraken2"]["additional"], 1)
        self.assertEqual(len(species), 3)
        self.assertTrue(any(r["setting"] == "NO_MATCH" for r in pairs))
        self.assertTrue(any(r["same_species"] == 0 and r["difference"] == 1 for r in pairs))
        with self.assertRaises(ValueError):
            compare.compare(**dict(kwargs, refined=Counter({"unknown": 1})))
        html = report.render(
            summary=[dict(r, sample="public") for r in summary],
            species=[dict(r, sample="public") for r in species],
            fingerprint="abc",
        )
        self.assertIn("SRR13128014", html)
        self.assertIn("Additional", html)
        self.assertIn("&lt;x&gt;", report.html_table(rows=[{"k": "<x>"}], columns={"k": "<key>"}))

    def test_preset_replay(self):
        """Require the preset replay to reproduce the real consolidated calls."""
        refs, runs, _ = panel.inputs(smoke=True)
        row = {
            "sample_id": panel.DUMMY,
            "species_name": refs[0]["species"],
            "clade": refs[0]["species"],
            "n_exact_hits": "0",
            "n_hits": "0",
            "n_unique_kmers": "0",
            "n_fuzzy_hits": "0",
            "n_positive_sequences": "0",
            "n_k_values_positive": "0",
            "best_k": "0",
        }
        calls = dict(row, call="not_detected", report_layer="not_detected")
        args = {"folder": self.root, "refs": refs[:1], "sample": runs[0]["sample"], "total": 52}
        log = self.root / "screen_reads.log"
        log.write_text("Screened 4 records and retained 0 hits")
        with self.assertRaises(ValueError):
            compare.kmer_calls(**args)
        log.write_text("Screened 52 records and retained 0 hits")
        raw = self.root / "sample_species_kmer_evidence.tsv"
        final = self.root / "species_detection_calls.tsv"
        support.table(path=raw, rows=[row])
        support.table(path=final, rows=[calls])
        self.assertEqual(len(compare.kmer_calls(**args)[1]), 3)
        for change in ({"n_hits": 1}, {"sample_id": "wrong"}):
            support.table(path=raw, rows=[dict(row, **change)])
            with self.assertRaises(ValueError):
                compare.kmer_calls(**args)
        support.table(path=raw, rows=[row])
        support.table(path=final, rows=[dict(calls, call="present")])
        with self.assertRaises(ValueError):
            compare.kmer_calls(**args)
