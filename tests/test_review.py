"""Check retrospective review on non-biological fixtures and tied competitor counts."""

import csv
import gzip
import hashlib
import io
import json
import random
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from kmersutra import rescore, review
from kmersutra.cli import review as cli
from kmersutra.thresholds import call_species_presence

HEADER = "sample_id\tspecies_name\tclade\t" + "\t".join(rescore.COUNTS) + "\n"
BODY = (
    "A\tFirst top\tG\t400\t400\t20\t3\t101\t400\t0\n"
    "A\tSecond one\tG\t40\t40\t6\t3\t101\t40\t0\n"
    "A\tSecond two\tG\t44\t44\t6\t3\t101\t44\t0\n"
    "A\tThird none\tG\t0\t0\t0\t0\t0\t0\t0\n"
    "A\tFourth small\tG\t32\t32\t9\t1\t77\t32\t0\n"
    "A\tFirst lesser\tG\t120\t120\t6\t3\t101\t120\t0\n"
)
KEY = "sample_id\tspecies_name\n"


class ReviewTests(unittest.TestCase):
    """Protect flag-only review, matched panels and non-destructive publication."""

    def setUp(self) -> None:
        """Create a six-member complete input with one genuinely mixed genus."""
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.source = self.root / "evidence.tsv"
        self.source.write_text(HEADER + BODY, encoding="utf-8")
        self.key = self.root / "key.tsv"
        self.key.write_text(KEY + "A\tSecond one\nA\tSecond two\n", encoding="utf-8")
        self.output = self.root / "results"
        self.sample = rescore.load_source(source=self.source)[0][0]

    def test_explanations_and_loss(self) -> None:
        """Show unrelated losses separately from same-genus cases and missing markers."""
        rows, details = review.compare(sample=self.sample, expected={"Second one", "Second two"})
        current = {r["rule"]: r for r in rows}
        self.assertEqual(list(current), list(review.RULES))
        self.assertEqual(current["conservative"]["recovered"], 2)
        self.assertEqual(current["genus_review"]["lost_expected_vs_conservative"], 2)
        self.assertEqual(current["lineage_aware"]["other_genera_gained"], 2)
        self.assertEqual(current["conservative"]["other_genera_gained"], 0)
        self.assertEqual(current["length_control"]["reported"], 4)
        records = {r["species_name"]: r for r in details}
        self.assertEqual(records["Third none"]["primary_stage"], "no_marker")
        self.assertEqual(records["First lesser"]["primary_stage"], "same_genus")
        self.assertEqual(records["Second one"]["primary_stage"], "sample_fraction")
        self.assertEqual(records["Second two"]["primary_marker_floor"], 100)
        self.assertEqual(records["Fourth small"]["primary_stage"], "initial_criteria")
        self.assertIn("best_k<101", records["Fourth small"]["failed_checks"])
        self.assertIn("multiple_survivors", records["Second two"]["review_flags"])
        self.assertEqual(records["Second one"]["conservative"], 1)

    def test_order_and_truth_independence(self) -> None:
        """Changing labels or row order must not alter predictions."""
        truth = review.truth_sets(path=self.key, samples=[self.sample])
        a = review.compare(sample=self.sample, expected=truth["A"])[1]
        self.sample.evidence.reverse()
        b = review.compare(sample=self.sample, expected=None)[1]
        for x, y in zip(a, b, strict=True):
            self.assertEqual(y.pop("expected"), "")
            x.pop("expected")
            self.assertEqual(x, y)

    def test_explicit_negatives_and_missing_values(self) -> None:
        """Never turn a missing truth file into a negative control."""
        self.key.write_text(KEY + "A\t-\n", encoding="utf-8")
        self.assertEqual(review.truth_sets(path=self.key, samples=[self.sample]), {"A": set()})
        for key in [
            "A\t-\nA\tFirst top",
            "A\tFirst top\nA\tFirst top",
            "B\t-",
            "A\t",
            "A\tMissing one",
        ]:
            self.key.write_text(KEY + key + "\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                review.truth_sets(path=self.key, samples=[self.sample])
        with patch.object(rescore, "LIMIT", 1), self.assertRaises(ValueError):
            review.truth_sets(path=self.key, samples=[self.sample])

    def test_no_competitors_and_mixed_input(self) -> None:
        """Skip an impossible omission and reject fuzzy inputs."""
        fallback = rescore.Sample(name="A", evidence=[self.sample.evidence[3]])
        empty, items = review.compare(sample=fallback, expected=set())
        self.assertEqual(items[0]["sample_leader"], "")
        self.assertTrue(all(r["reported"] == 0 and r["other_genera_lost"] == "" for r in empty))
        self.sample.evidence[0]["n_fuzzy_hits"] = "1"
        with self.assertRaisesRegex(ValueError, "exact-only"):
            review.decisions(sample=self.sample)

    def test_native_zip_labels_and_previous_results(self) -> None:
        """Accept only one source of truth and protect previously published data."""
        sample = self.sample
        sample = rescore.Sample(
            name=sample.name,
            evidence=sample.evidence,
            taxids={r["species_name"]: str(i) for i, r in enumerate(sample.evidence)},
            expected=frozenset({"1"}),
        )
        with patch.object(rescore, "load_source", return_value=([sample], "test-plan")):
            with self.assertRaisesRegex(ValueError, "fixed truth"):
                review.run(source=self.source, truth=self.key, output=self.output)
            with patch.object(rescore, "MAX_ROWS", 1), self.assertRaises(ValueError):
                review.run(source=self.source, output=self.output)
            audit = review.run(source=self.source, output=self.output)
        self.assertEqual(audit["plan_sha256"], "test-plan")
        with self.assertRaises(FileExistsError):
            review.run(source=self.source, output=self.output)
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(argv=["--evidence", str(self.source), "--out-dir", str(self.output)])

    def test_escaped_report_and_hashes(self) -> None:
        """Embed user text as data and check all declared output digests."""
        zipped = self.root / "input.tsv.gz"
        zipped.write_bytes(
            gzip.compress((HEADER + BODY.replace("Third none", "</script> none")).encode())
        )
        cli.main(
            argv=[
                "--evidence",
                str(zipped),
                "--truth",
                str(self.key),
                "--out-dir",
                str(self.output),
            ]
        )
        html = (self.output / "index.html").read_text()
        self.assertNotIn("</script> none", html)
        self.assertNotIn("__DATA__", html)
        self.assertIn("multiple_survivors", html)
        audit = json.loads((self.output / "audit.json").read_text())
        self.assertEqual(audit["species_rows"], 6)
        for file, digest in audit["sha256"].items():
            self.assertEqual(hashlib.sha256((self.output / file).read_bytes()).hexdigest(), digest)
        with (self.output / "summary.tsv").open() as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 8)

    def test_input_change_and_race(self) -> None:
        """Do not publish over another writer or from modified inputs."""
        with patch.object(rescore, "_hash", side_effect=["a", "b"]), self.assertRaises(ValueError):
            review.run(source=self.source, output=self.output)
        self.assertFalse(self.output.exists())
        with (
            patch.object(review, "render", side_effect=self.competing_write),
            self.assertRaises(FileExistsError),
        ):
            review.run(source=self.source, output=self.output)
        self.assertEqual(list(self.output.iterdir()), [])

    def competing_write(self, **kwargs) -> str:
        """Create a competing directory during HTML rendering.

        Args:
            **kwargs: Unused renderer arguments.

        Returns:
            A placeholder string for the temporary file.
        """
        self.output.mkdir()
        return "partial"

    def test_competitor_sums_against_brute_force(self) -> None:
        """Check tied leaders, arbitrary order, singletons, mixed and unmixed modes."""
        rng = random.Random(26)
        for size in [1, 2, 4, 80]:
            for mixed in [True, False]:
                for margin in [0, 1, 10]:
                    counts = [rng.choice([4, 10, 25, 30, 40, 100, 100]) for _ in range(size)]
                    rows = [
                        {**self.sample.evidence[0], "species_name": str(i), "n_unique_kmers": n}
                        for i, n in enumerate(counts)
                    ]
                    calls = call_species_presence(
                        evidence_records=rows,
                        min_unique_kmers=20,
                        min_unique_kmer_margin=margin,
                        min_mixed_species_fraction=0.25,
                        allow_mixed_species=mixed,
                    )
                    passing = {
                        i
                        for i, n in enumerate(counts)
                        if n >= 20
                        and (
                            not margin or n >= margin + max(counts[:i] + counts[i + 1 :], default=0)
                        )
                    }
                    if mixed and passing:
                        floor = max(counts[i] for i in passing) / 4
                        passing = {i for i in passing if counts[i] >= floor}
                    for i, row in enumerate(calls):
                        self.assertEqual(
                            row["conflicting_unique_kmers"],
                            sum(n for j, n in enumerate(counts) if i != j),
                        )
                        self.assertEqual(
                            row["reportable_conflicting_unique_kmers"],
                            sum(counts[j] for j in passing if i != j),
                        )
