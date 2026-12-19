"""Regression checks for exact filtering with the released matcher as the oracle."""

from __future__ import annotations

import logging
import random
from dataclasses import replace
from unittest import TestCase

from kmersutra.fast_exact import ExactFilter, _BLOCK, _words
from kmersutra.build_panel import DiagnosticKmer
from kmersutra.fasta import SequenceRecord
from kmersutra.kmers import reverse_complement
from kmersutra.screen_reads import (
    _screen_chunk,
    build_orientation_aware_exact_index,
    hit_sort_key,
)


class TestFilter(TestCase):
    """Exercise all branches using artificial data only."""

    def compare_hits(self, *, keys: list[str], sequences: list[str]) -> list:
        """Check all hit fields, multiplicities and positions.

        Args:
            keys: Stored keys, possibly repeated for different evidence rows.
            sequences: Input sequences in record order.

        Returns:
            Sorted reference hits for additional assertions.
        """
        panel = {}
        for i, key in enumerate(keys):
            diag = DiagnosticKmer(
                kmer=key,
                k=len(key),
                panel_type="species_unique",
                species_name=f"Test {i}",
                clade="G",
                source_genomes="A",
                source_contigs="c",
                example_position=i,
                evidence_taxid=str(i),
                evidence_name=f"Taxon {i}",
                evidence_rank="species",
            )
            panel.setdefault(len(key), {}).setdefault(key, []).append(diag)
        oriented = build_orientation_aware_exact_index(panel_index=panel)
        records = [
            SequenceRecord(identifier=f"r{i % 5}", description="", sequence=seq)
            for i, seq in enumerate(sequences)
        ]
        common = dict(records=records, sample_id="S", sequence_type="contig")
        expected = _screen_chunk(
            panel_index=oriented,
            max_mismatches=0,
            fuzzy_min_k=71,
            exact_orientation_index=True,
            **common,
        )
        matcher = ExactFilter(oriented=oriented)
        self.assertFalse(matcher.flags.flags.writeable)
        result = matcher.scan(**common)
        expected.sort(key=hit_sort_key)
        self.assertEqual(sorted(result, key=hit_sort_key), expected)
        return expected

    def test_encoding_extremes(self) -> None:
        """Check adjacent words, high bits and ambiguous symbol collisions."""
        self.assertEqual(_words(text="A" * 12 + "T").tolist(), [0, 3])
        self.assertEqual(_words(text="T" * 12).tolist(), [(1 << 24) - 1])
        self.assertEqual(_words(text="NX!€ñ" + "A" * 7).tolist(), [0])

    def test_lengths_and_duplicates(self) -> None:
        """Include overlaps, nested lengths and multiple labels on one marker."""
        seq = "A" * 52
        hits = self.compare_hits(keys=[seq[:48], seq[:51], seq[:51]], sequences=[seq, "T" * 52])
        self.assertEqual(len(hits), 18)
        self.assertEqual({h.query_position for h in hits}, set(range(5)))

    def test_palindromes(self) -> None:
        """Allow one diagnostic per palindromic hit."""
        seq = "AT" * 24
        self.assertEqual(len(self.compare_hits(keys=[seq], sequences=[seq])), 1)

    def test_boundaries(self) -> None:
        """Prevent joins across reads and preserve hits at array block boundaries."""
        key = "CG" * 25 + "T"
        fragments = [key[:25], "", key[25:], "", key[:-1]]
        self.assertEqual(self.compare_hits(keys=[key], sequences=fragments), [])
        records = ["N" * (_BLOCK - 1) + key, "N" * _BLOCK + key, key]
        self.assertEqual(
            [h.query_position for h in self.compare_hits(keys=[key], sequences=records)],
            [_BLOCK - 1, _BLOCK, 0],
        )

    def test_ambiguity(self) -> None:
        """Reject invalid windows, unknown characters and prefix-only identities."""
        key = "A" * 51
        sequences = [key[:-1] + "C", "A" * 48 + "NAA", "a" * 51, "Z" + key, "Å" + key, "N" * 51]
        self.assertEqual(len(self.compare_hits(keys=[key, "N" * 51], sequences=sequences)), 2)

    def test_every_offset_required(self) -> None:
        """Keys can satisfy the four tests jointly without any actual hit."""
        key = "A" * 48
        keys = ["C" * (12 * i) + "A" * 12 + "C" * (36 - 12 * i) for i in range(4)]
        self.assertEqual(self.compare_hits(keys=keys, sequences=[key]), [])

    def test_many_keys(self) -> None:
        """Cross the index-construction batch boundary."""
        rng = random.Random(9773)
        keys = ["".join(rng.choices("ACGT", k=51)) for _ in range(4100)]
        self.assertEqual(len(self.compare_hits(keys=keys, sequences=keys[-5:])), 5)

    def test_randomised(self) -> None:
        """Check forward and reverse markers, mutations, empty reads and no hits."""
        rng = random.Random(134)
        keys = [
            "".join(rng.choices("ACGT", k=k))
            for k in (48, 49, 51, 77, 101, 151, 255)
            for _ in range(12)
        ]
        seqs = ["", "N", "T" * 12]
        for _ in range(500):
            key = rng.choice(keys)
            if rng.random() < 0.5:
                key = reverse_complement(key)
            if rng.random() < 0.4:
                i = rng.randrange(len(key))
                key = key[:i] + "N" + key[i + 1 :]
            seqs.append("A" * rng.randrange(20) + key + "G" * rng.randrange(20))
        self.assertGreater(len(self.compare_hits(keys=keys, sequences=seqs)), 200)

    def test_malformed(self) -> None:
        """Reject unsuitable lengths before processing any reads."""
        with self.assertRaisesRegex(ValueError, "at least 48"):
            ExactFilter(oriented={31: {}})
        with self.assertRaisesRegex(ValueError, "disagrees"):
            ExactFilter(oriented={51: {"A" * 50: []}})
        self.assertEqual(self.compare_hits(keys=[], sequences=[]), [])


class TestIntegratedScreen(TestCase):
    """Exercise automatic selection and the two explicit overrides."""

    def test_exact_modes(self) -> None:
        """Return the same hits for the release, single-thread and threaded fast path."""
        from kmersutra.screen_reads import screen_records_for_species_kmers

        key = "ACG" * 17
        diag = DiagnosticKmer(
            kmer=key,
            k=51,
            panel_type="species_unique",
            species_name="A",
            clade="C",
            source_genomes="",
            source_contigs="",
            example_position=0,
        )
        options = dict(
            records=[
                SequenceRecord(identifier=str(i), description="", sequence=key) for i in range(7)
            ],
            panel_index={51: {key: [diag]}},
            sample_id="S",
            sequence_type="read",
            chunk_size=2,
            max_pending_chunks=1,
        )
        logger = logging.getLogger("test.matcher")
        expected = screen_records_for_species_kmers(**options, fast_exact=False)
        self.assertEqual(len(expected), 7)
        for threads in (1, 3):
            with self.assertLogs(logger, level="INFO") as logs:
                auto = screen_records_for_species_kmers(**options, threads=threads, logger=logger)
            self.assertIn("Using exact prefix filter", " ".join(logs.output))
            self.assertEqual(auto, expected)
            self.assertEqual(
                screen_records_for_species_kmers(**options, threads=threads, fast_exact=True),
                expected,
            )
        with self.assertRaisesRegex(ValueError, "zero mismatches"):
            screen_records_for_species_kmers(**options, fast_exact=True, max_mismatches=1)

        options["panel_index"][47] = {key[:47]: [replace(diag, k=47, kmer=key[:47])]}
        with self.assertLogs(logger, level="INFO") as logs:
            auto = screen_records_for_species_kmers(**options, logger=logger)
        self.assertIn("standard exact matcher", " ".join(logs.output))
        self.assertEqual(auto, screen_records_for_species_kmers(**options, fast_exact=False))
        self.assertEqual({hit.k for hit in auto}, {47, 51})
        with self.assertRaisesRegex(ValueError, "at least 48"):
            screen_records_for_species_kmers(**options, fast_exact=True)

    def test_cli_restrictions(self) -> None:
        """Auto-select on single panels and protect incompatible workflows."""
        import sys
        from contextlib import redirect_stderr
        from io import StringIO
        from unittest.mock import patch
        from kmersutra.cli.screen_reads_for_clade_kmers import parse_args

        base = [
            "ks",
            "--input",
            "x",
            "--input_format",
            "fastq",
            "--sample_id",
            "S",
            "--out_dir",
            "o",
            "--screen_mode",
            "flat",
            "--panel",
            "p",
        ]
        with patch.object(sys, "argv", base):
            self.assertIsNone(parse_args().fast_exact)
        with patch.object(sys, "argv", base[:-4] + ["--panel", "p"]):
            self.assertIsNone(parse_args().fast_exact)
        with patch.object(sys, "argv", base + ["--no-fast-exact"]):
            self.assertIs(parse_args().fast_exact, False)
        with patch.object(sys, "argv", base + ["--fast_exact"]):
            self.assertTrue(parse_args().fast_exact)
        for option in (
            ["--screen_mode", "hierarchical", "--module_manifest", "modules.tsv"],
            ["--screen_preset", "raw_ont_sensitive"],
            ["--max_mismatches", "1"],
            ["--module_manifest", "other"],
        ):
            with patch.object(sys, "argv", base + option):
                self.assertIs(parse_args().fast_exact, False)
            with (
                patch.object(sys, "argv", base + ["--fast_exact", *option]),
                redirect_stderr(StringIO()),
            ):
                with self.assertRaises(SystemExit):
                    parse_args()
        with patch.object(sys, "argv", base + ["--fast_exact", "--no_fast_exact"]):
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                parse_args()
