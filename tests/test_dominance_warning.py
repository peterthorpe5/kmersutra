"""Regression checks for dominance warnings, native screening and read-ID accounting."""

from __future__ import annotations

import random
import sys
import unittest
from contextlib import redirect_stderr
from dataclasses import replace
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from kmersutra import explorer, rescore
from kmersutra.call_consolidation import consolidate_species_calls
from kmersutra.cli import screen_reads_for_clade_kmers as screen
from kmersutra.io import read_tsv
from kmersutra.kmers import canonical_kmer
from kmersutra.screen_reads import KmerHit
from kmersutra.summarise_hits import audit_read_support
from tests.test_explorer import payload
from tests.test_rescore import BODY, HEADER


class WarningTests(unittest.TestCase):
    """Keep every original rule except the explicit warning choice."""

    def setUp(self) -> None:
        """Make a private, disposable folder for each test."""
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_grid(self) -> None:
        """Keep the two fraction checks and preserve all starting controls."""
        source = self.root / "facts.tsv"
        source.write_text(HEADER + BODY)
        grid = self.root / "grid.tsv"
        header = f"name\tpreset\t{rescore.FLAG}\t{rescore.GENUS}\t{rescore.GLOBAL}\n"
        grid.write_text(
            header + "a\tlineage_aware\t1\t0.40\t\n"
            "b\tlineage_aware\t1\t0.41\t\n"
            "c\tlineage_aware\t1\t\t0.41\n"
            "d\tlineage_aware\t0\t\t\n"
        )
        dest = self.root / "rescore"
        rescore.run(source=source, output=dest, grid=grid)
        flags = {r["name"]: r[rescore.FLAG] for r in read_tsv(input_path=dest / "parameters.tsv")}
        self.assertEqual(flags["lineage_aware"], "0")
        self.assertEqual(flags["a"], "1")
        rows = {
            r["scenario"]: r
            for r in read_tsv(input_path=dest / "calls.tsv")
            if r["species_name"] == "Group sibling"
        }
        for name in ("lineage_aware", "d"):
            self.assertEqual(rows[name]["consolidation_reason"], "dominated_same_genus_neighbour")
        self.assertEqual(rows["a"]["report_layer"], "reportable_species")
        self.assertEqual(rows["a"]["consolidation_reason"], "same_genus_dominance_flagged")
        self.assertEqual(rows["b"]["consolidation_reason"], "below_same_genus_reportable_fraction")
        self.assertEqual(rows["c"]["report_layer"], "lineage_context")
        for bad in ("-1", "2", "0.5", "True"):
            grid.write_text(header + f"a\tlineage_aware\t{bad}\t\t\n")
            with self.assertRaisesRegex(ValueError, "flag_dominance"):
                rescore.scenarios(grid=grid)

    def test_priority(self) -> None:
        """Test exact dominance boundaries, background priority and invalid switches."""
        calls = [
            dict(sample_id="s", species_name="Group " + name, call="present", n_unique_kmers=n)
            for name, n in (("high", 50), ("low", 25), ("other", 26))
        ]
        rows = consolidate_species_calls(species_calls=calls, flag_dominance=True)
        self.assertEqual(rows[1]["consolidation_reason"], "same_genus_dominance_flagged")
        self.assertEqual(rows[1]["call"], "present")
        self.assertEqual(
            rows[2]["consolidation_reason"], "co_dominant_or_insufficiently_dominated_species"
        )
        rows = consolidate_species_calls(
            species_calls=calls, flag_dominance=True, background_candidate_taxa={"Group low"}
        )
        self.assertEqual(rows[1]["report_layer"], "background_candidate")
        for extras in (
            {"flag_dominance": "0"},
            {"flag_dominance": True, "demote_same_genus_neighbours": False},
        ):
            with self.assertRaises(ValueError):
                consolidate_species_calls(species_calls=calls, **extras)
        self.assertNotIn("report_layer", calls[1])

    def test_union(self) -> None:
        """Count a shared ID once and retain the clade and sample boundaries."""
        hit = KmerHit(
            sample_id="A",
            sequence_id="x",
            sequence_type="read",
            k=5,
            query_position=0,
            matched_kmer="ATGCG",
            query_kmer="ATGCG",
            mismatches=0,
            panel_type="species_unique",
            species_name="Group top",
            clade="G",
        )
        hits = [
            hit,
            hit,
            replace(hit, sequence_id="y"),
            replace(hit, k=7),
            replace(hit, k=7, sequence_id="z"),
            replace(hit, panel_type="clade_core"),
        ]
        evidence = dict(
            sample_id="A",
            species_name="Group top",
            clade="G",
            n_hits=5,
            n_positive_sequences=2,
            n_k_values_positive=2,
            best_k=7,
        )
        zero = dict(
            evidence, clade="H", n_hits=0, n_positive_sequences=0, n_k_values_positive=0, best_k=0
        )
        rows = audit_read_support(hits=iter(hits), evidence=[evidence, zero])
        self.assertEqual([r["distinct_ids_across_k"] for r in rows], [3, 0])
        self.assertEqual([r["additional_ids"] for r in rows], [1, 0])
        self.assertNotIn("sequence_id", rows[0])
        for wrong in (
            [],
            [evidence, evidence],
            [dict(evidence, n_hits=6)],
            [dict(evidence, n_positive_sequences=3)],
            [dict(evidence, sample_id="B")],
        ):
            with self.assertRaises(ValueError):
                audit_read_support(hits=hits, evidence=wrong)
        with self.assertRaises(ValueError):
            audit_read_support(hits=[replace(hit, sequence_id="")], evidence=[evidence])

    def test_native(self) -> None:
        """Fresh artificial screens must match replay and differ only in the chosen rule."""
        panel = self.root / "test.tsv"
        reads = self.root / "artificial.fa"
        rng = random.Random(100)
        with panel.open("w") as markers, reads.open("w") as seq:
            markers.write(
                "kmer\tk\tpanel_type\tspecies_name\tclade\tsource_genomes\tsource_contigs\texample_position\n"
            )
            for name, count in (("alpha", 100), ("beta", 40), ("gamma", 22)):
                for n in range(count):
                    k = 101 if n % 2 else 51
                    word = canonical_kmer(kmer="".join(rng.choices("ACGT", k=k)))
                    markers.write(f"{word}\t{k}\tspecies_unique\tGroup {name}\tG\tx\ty\t0\n")
                    seq.write(f">{name}_{n}\n{word}\n")
        args = [
            "kmersutra-screen",
            "--input",
            str(reads),
            "--sample_id",
            "S",
            "--input_format",
            "fasta",
            "--panel",
            str(panel),
            "--screen_mode",
            "flat",
            "--screen_preset",
            "exact",
            "--call_preset",
            "lineage_aware",
            "--same_genus_reportable_min_fraction",
            "0.05",
            "--no_read_level_hits",
            "--explorer",
            "summary",
        ]
        for extra in (
            [],
            ["--consolidate_species_calls", "--disable_same_genus_neighbour_demotion"],
            ["--consolidate_species_calls", "--disallow_mixed_species"],
        ):
            with (
                patch.object(
                    sys, "argv", args + ["--out_dir", "unused", "--flag-dominance", *extra]
                ),
                redirect_stderr(StringIO()),
                self.assertRaises(SystemExit),
            ):
                screen.parse_args()
        for flag in (False, True):
            directory = self.root / str(flag)
            extra = ["--flag-dominance", "--audit-read-support"] if flag else []
            with patch.object(
                sys,
                "argv",
                args + ["--out_dir", str(directory), "--consolidate_species_calls", *extra],
            ):
                screen.main()
            audit = directory / "sample_species_read_support.tsv"
            self.assertEqual(audit.exists(), flag)
            if flag:
                counts = read_tsv(input_path=audit)
                self.assertEqual([int(r["max_ids_at_one_k"]) for r in counts], [50, 20, 11])
                self.assertEqual([int(r["distinct_ids_across_k"]) for r in counts], [100, 40, 22])
            page = payload(path=directory / "evidence_explorer.html")
            self.assertEqual(page["reference"]["flag_dominance"], flag)
            block = explorer._source(path=directory / rescore.EVIDENCE)[0][0]
            profile = dict(rescore.scenarios()[0], flag_dominance=flag)
            replay = rescore.evaluate(sample=block, profile=profile)[1]
            saved = read_tsv(input_path=directory / rescore.CALLS)
            self.assertEqual([{k: str(row[k]) for k in saved[0]} for row in replay], saved)
            self.assertEqual(
                {r["species_name"] for r in saved if r["report_layer"] == "reportable_species"},
                {"Group alpha", "Group beta"} if flag else {"Group alpha"},
            )
        self.assertEqual(
            (self.root / "False" / rescore.EVIDENCE).read_bytes(),
            (self.root / "True" / rescore.EVIDENCE).read_bytes(),
        )
