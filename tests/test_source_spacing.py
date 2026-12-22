"""Exercise physical spacing without depending on a real reference collection."""

import csv
import gzip
import json
import random
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from kmersutra import rescore, spacing
from kmersutra.cli import build_clade_kmer_panel as builder
from kmersutra.config import GenomeConfig


class SourceSpacingTests(unittest.TestCase):
    """Check interval arithmetic, placement, rejection and CLI integration."""

    def setUp(self):
        """Start with an independent temporary assembly and candidates."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.infile = self.root / "input.tsv.gz"
        self.outfile = self.root / "output.tsv.gz"
        self.fasta = self.root / "A.fna"
        self.fasta.write_text(">one\nAAACCGGT\n>two\nGGTTT\n")
        self.a = GenomeConfig(genome_fasta=self.fasta, species_name="A", assembly_accession="A")

    def candidates(self, *, pairs, configs=None, stale=False):
        """Run the selector on supplied words and source lists.

        Args:
            pairs: Candidate/source pairs.
            configs: Optional genome records.
            stale: Simulate changed input.
        """
        with gzip.open(self.infile, "wt") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["kmer", "source_genomes", *spacing.KEYS])
            for word, ids in pairs:
                writer.writerow(
                    [word, ids, "species_unique", "A", "clade", "", "species", len(word)]
                )
        records = configs or [self.a]
        return spacing.select(
            panel=self.infile,
            output=self.outfile,
            configs=records,
            mask_lowercase=False,
            before={
                c.genome_fasta: "old" if stale else rescore._hash(path=c.genome_fasta)
                for c in records
            },
        )

    def test_prune_against_all_pairs(self):
        """Check random intervals, including containment and equal endpoints."""
        rng = random.Random(115)
        for _ in range(150):
            spans = sorted((rng.randrange(50), rng.randrange(1, 13), i) for i in range(23))
            bad = {
                i for a, k, i in spans for b, n, j in spans if i != j and a < b + n and b < a + k
            }
            flags = bytearray(len(spans))
            self.assertEqual(spacing.prune(spans=spans, removed=flags), len(bad))
            kept = [(a, a + k) for a, k, i in spans if not flags[i]]
            self.assertTrue(all(x[1] <= y[0] for x, y in zip(kept, kept[1:])))
        flags = bytearray(4)
        spacing.prune(spans=[(0, 4, 0), (1, 4, 1), (4, 6, 2), (9, 2, 3)], removed=flags)
        self.assertEqual(list(flags), [0, 1, 0, 1])
        with self.assertRaises(ValueError):
            spacing.prune(spans=[(3, 1, 0), (2, 1, 1)], removed=flags)

    def test_secondary_source_and_reverse(self):
        """A conflict in the second genome removes the word globally."""
        b = self.root / "B.fna"
        b.write_text(">one\nACGTTT\n")
        genome = GenomeConfig(genome_fasta=b, species_name="A", assembly_accession="B")
        rows = self.candidates(pairs=[("AAA", "A;B"), ("ACGT", "B")], configs=[self.a, genome])
        self.assertEqual([r["k"] for r in rows], ["4"])
        with gzip.open(self.outfile, "rt") as stream:
            self.assertNotIn("AAA", stream.read())
        with self.assertRaises(FileExistsError):
            self.candidates(pairs=[("AAA", "A")])

    def test_declared_source_validation(self):
        """Missing sources, words, stale digests and duplicated markers must halt."""
        cases = [
            dict(pairs=[("TTCA", "A")]),
            dict(pairs=[("AAA", "B")]),
            dict(pairs=[("AAA", "A")], stale=True),
            dict(pairs=[("AAA", "A")] * 2),
            dict(pairs=[], configs=[self.a, self.a]),
            dict(pairs=[]),
        ]
        for i, case in enumerate(cases):
            with self.subTest(i=i), self.assertRaises(ValueError):
                self.outfile = self.root / str(i) / "out.tsv.gz"
                self.outfile.parent.mkdir()
                self.candidates(**case)
            self.assertFalse(self.outfile.exists())

    def test_self_intersection(self):
        """A word repeated at overlapping offsets also fails."""
        self.fasta.write_text(">one\nAAAAA\n")
        with self.assertRaisesRegex(ValueError, "No markers"):
            self.candidates(pairs=[("AAA", "A")])

    def test_compact_build(self):
        """Confirm the final panel and metadata agree on the compact CLI path."""
        cfg = self.root / "genomes.tsv"
        cfg.write_text(
            "genome_fasta\tspecies_name\trole\tassembly_accession\tclade\n"
            f"{self.fasta}\tExample one\ttarget_species\tA\tExample\n"
        )
        self.fasta.write_text(">one\n" + "".join(random.Random(21).choices("ACGT", k=2000)) + "\n")
        target = self.root / "new"
        argv = [
            "ks",
            "--genome_config",
            str(cfg),
            "--out_dir",
            str(target),
            "--k_values",
            "31",
            "51",
            "--non-overlapping",
            "--compact_build",
            "--no_write_module_manifest",
            "--panel_storage_format",
            "tsv",
            "--require-marker-loci",
        ]
        with patch.object(sys, "argv", argv):
            builder.main()
            with self.assertRaises(ValueError):
                builder.main()
        self.assertTrue(
            json.loads((target / "species_kmer_panel_metadata.json").read_text())["non_overlapping"]
        )
        with gzip.open(target / "species_kmer_panel.tsv.gz", "rt") as stream:
            retained = list(csv.DictReader(stream, delimiter="\t"))
        self.assertGreater(len(retained), 2)
        self.assertLessEqual(sum(int(r["k"]) for r in retained), 2000)
        self.assertTrue((target / "species_kmer_panel.loci.zip").is_file())

    def test_zero_rows_across_clades(self):
        """The evidence layer must retain both labels even if one clade has no hits."""
        from kmersutra.summarise_hits import (
            complete_sample_species_evidence,
            load_panel_species_metadata,
        )

        with gzip.open(self.infile, "wt") as stream:
            stream.write("panel_type\tspecies_name\tclade\n")
            stream.write("species_unique\tExample\tA\nspecies_unique\tExample\tB\n" * 2)
        labels = load_panel_species_metadata(panel_path=self.infile)
        self.assertEqual(len(labels), 2)
        rows = complete_sample_species_evidence(
            evidence_records=[dict(species_name="Example", clade="B", n_hits=4, sample_id="one")],
            expected_species=labels + labels,
            sample_id="one",
        )
        self.assertEqual([(r["clade"], r["n_hits"]) for r in rows], [("B", 4), ("A", 0)])
