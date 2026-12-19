"""Check v1.0.1 against mixed and unresolved decisions without classifier execution."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare


class Decisions(TestCase):
    """Retain one audit entry per read while counting only resolved species."""

    def setUp(self):
        """Make a private TSV with the five required native fields."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "decisions.tsv"
        self.header = "sequence_id\tlength\tkraken_taxid\tperseus_taxid\tchosen_rank\n"

    def test_mixed_records(self):
        """Keep withheld reads distinct from unresolved and resolved calls."""
        self.path.write_text(
            self.header + "a\t4\t3\t0\tspecies\n"
            "b\t4\t3\t3.000000\tspecies\n"
            "c\t5\t3\t0.000000\tspecies\n"
            "d\t6\t0\t\t\n"
            "e\t7\t3\t2\tgenus\n"
        )
        expected = {"a": ("3", 4), "b": ("3", 4), "c": ("3", 5), "d": ("0", 6), "e": ("3", 7)}
        counts, ranks = compare.refinement(path=self.path, expected=expected, ids={"3"})
        self.assertEqual(counts, {"3": 1})
        self.assertEqual(ranks, {"species_taxid_zero": 2, "species": 1, "withheld": 1, "genus": 1})
        self.assertEqual(sum(ranks.values()), len(expected))
        self.assertEqual(len(expected), 5)

    def test_explicit_zero(self):
        """A positive Kraken2 parent must never fill in an unresolved final assignment."""
        for raw in ("0", "0.0", "0.000000"):
            self.path.write_text(self.header + f"a\t10\t3\t{raw}\tspecies\n")
            self.assertEqual(
                compare.refinement(path=self.path, expected={"a": ("3", 10)}, ids={"3"}),
                ({}, {"species_taxid_zero": 1}),
            )

    def test_reject_invalid_species(self):
        """Reject ambiguous, malformed, fractional and unfamiliar species identifiers."""
        for raw in (
            "",
            " ",
            "nan",
            "inf",
            "-1",
            "9",
            "3.1",
            "0.001",
            "-0",
            "1e12",
            "0x0",
            "0000000000000",
        ):
            with self.subTest(value=raw), self.assertRaises(ValueError):
                self.path.write_text(self.header + f"a\t1\t3\t{raw}\tspecies\n")
                compare.refinement(path=self.path, expected={"a": ("3", 1)}, ids={"3"})

    def test_preserve_read_checks(self):
        """Refuse missing, duplicated or altered parents even for a literal zero."""
        valid = "a\t10\t3\t0\tspecies\n"
        for text in (
            "",
            valid + valid,
            "b\t10\t3\t0\tspecies\n",
            "a\t10\t0\t0\tspecies\n",
            "a\t9\t3\t0\tspecies\n",
            "a\t10\t3\t0\tspecies_taxid_zero\n",
        ):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.path.write_text(self.header + text)
                compare.refinement(path=self.path, expected={"a": ("3", 10)}, ids={"3"})
