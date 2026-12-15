"""Tests for the scalable global all-candidate evidence builder."""

from __future__ import annotations

import sqlite3
import unittest
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from kmersutra.config import GenomeConfig
from kmersutra.global_candidate_evidence import (
    build_global_candidate_evidence_sqlite,
    collect_global_kmer_sources_sqlite,
    iter_retained_global_candidate_diagnostics,
)
from kmersutra.taxonomy import TaxonomyDatabase
from tests.test_target_evidence import write_test_taxdump


class TestGlobalCandidateEvidenceBuild(unittest.TestCase):
    """Tests for global query-agnostic evidence building."""

    def test_global_builder_indexes_each_genome_once(self) -> None:
        """Global collection should make one collection record per genome."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            alpha = root / "alpha.fna"
            beta = root / "beta.fna"
            alpha.write_text(">alpha\nAAAAACCCCC\n", encoding="utf-8")
            beta.write_text(">beta\nTTTTTGGGGG\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=alpha,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=beta,
                    species_name="Beta outgroup",
                    taxid="21",
                    role="outgroup",
                    clade="BetaGenus",
                ),
            ]
            sqlite_path = root / "global.sqlite"
            collect_global_kmer_sources_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=sqlite_path,
                batch_size=2,
            )
            connection = sqlite3.connect(sqlite_path)
            try:
                n_events = connection.execute(
                    "SELECT COUNT(*) FROM build_events WHERE stage='collect_global_sources'"
                ).fetchone()[0]
                n_keys = connection.execute("SELECT COUNT(*) FROM global_kmers").fetchone()[0]
            finally:
                connection.close()
        self.assertEqual(n_events, 2)
        self.assertGreater(n_keys, 0)

    def test_global_builder_retains_species_genus_and_outgroup_evidence(self) -> None:
        """Global mode should retain evidence for all reportable taxa."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)

            target = root / "target.fna"
            neighbour = root / "neighbour.fna"
            outgroup = root / "outgroup.fna"
            target.write_text(">target\nAAAAACCCCCGGGGG\n", encoding="utf-8")
            neighbour.write_text(">neighbour\nAAAAATTTTTCCCCC\n", encoding="utf-8")
            outgroup.write_text(">outgroup\nACGTACGTACGT\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=target,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=neighbour,
                    species_name="Alpha neighbour",
                    taxid="12",
                    role="near_neighbour",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=outgroup,
                    species_name="Beta outgroup",
                    taxid="21",
                    role="outgroup",
                    clade="BetaGenus",
                ),
            ]
            result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "global.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus", "superkingdom"],
                batch_size=3,
                max_per_evidence_per_k=20,
            )
            diagnostics = list(
                iter_retained_global_candidate_diagnostics(sqlite_path=result.sqlite_path)
            )
            species_names = {item.species_name for item in diagnostics if item.species_name}
            evidence_names = {item.evidence_name for item in diagnostics}

        self.assertIn("Alpha target", species_names)
        self.assertIn("Alpha neighbour", species_names)
        self.assertIn("Beta outgroup", species_names)
        self.assertIn("AlphaGenus", evidence_names)
        self.assertGreater(len(result.panel_summary), 0)
        self.assertTrue(
            any(row["summary_name"] == "global_distinct_kmer_keys" for row in result.build_summary)
        )

    def test_global_builder_applies_evidence_limit(self) -> None:
        """Per-evidence caps should be enforced during global assignment."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            target = root / "target.fna"
            target.write_text(">target\nAAAAACCCCCGGGGGTTTTT\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=target,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
            ]
            result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "global.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=2,
                max_per_evidence_per_k=2,
            )
            connection = sqlite3.connect(result.sqlite_path)
            try:
                max_count = connection.execute(
                    """
                    SELECT MAX(n_records) FROM (
                        SELECT evidence_taxid, evidence_rank, k, COUNT(*) AS n_records
                        FROM retained_kmers
                        GROUP BY evidence_taxid, evidence_rank, k
                    )
                    """
                ).fetchone()[0]
            finally:
                connection.close()
        self.assertLessEqual(max_count, 2)


if __name__ == "__main__":
    unittest.main()


class TestGlobalCandidateEvidenceSourceRows(unittest.TestCase):
    """Tests for the faster source-row global index mode."""

    def test_source_row_mode_materialises_global_kmers(self) -> None:
        """Source-row mode should build source rows and aggregated keys."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            genome = root / "alpha.fna"
            genome.write_text(">alpha\nAAAAACCCCCAAAAA\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            sqlite_path = root / "global.sqlite"
            summary = collect_global_kmer_sources_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=sqlite_path,
                batch_size=2,
                source_index_mode="source_rows",
                progress_interval=3,
            )
            connection = sqlite3.connect(sqlite_path)
            try:
                n_source_rows = connection.execute(
                    "SELECT COUNT(*) FROM global_kmer_sources"
                ).fetchone()[0]
                n_global_rows = connection.execute("SELECT COUNT(*) FROM global_kmers").fetchone()[
                    0
                ]
                materialise_events = connection.execute(
                    """
                    SELECT COUNT(*) FROM build_events
                    WHERE stage='materialise_global_sources'
                    """
                ).fetchone()[0]
            finally:
                connection.close()

        self.assertGreater(n_source_rows, 0)
        self.assertGreater(n_global_rows, 0)
        self.assertGreaterEqual(n_source_rows, n_global_rows)
        self.assertEqual(materialise_events, 1)
        self.assertTrue(any(row["stage"] == "materialise_global_sources" for row in summary))

    def test_source_row_and_aggregated_modes_retain_same_evidence(self) -> None:
        """The faster source-row mode should preserve retained evidence calls."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            target = root / "target.fna"
            neighbour = root / "neighbour.fna"
            target.write_text(">target\nAAAAACCCCCGGGGG\n", encoding="utf-8")
            neighbour.write_text(">neighbour\nAAAAATTTTTCCCCC\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=target,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=neighbour,
                    species_name="Alpha neighbour",
                    taxid="12",
                    role="near_neighbour",
                    clade="AlphaGenus",
                ),
            ]
            source_result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "source.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=3,
                max_per_evidence_per_k=50,
                source_index_mode="source_rows",
            )
            aggregated_result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "aggregated.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=3,
                max_per_evidence_per_k=50,
                source_index_mode="aggregated",
            )
            source_evidence = {
                (item.kmer, item.k, item.evidence_name, item.evidence_rank)
                for item in iter_retained_global_candidate_diagnostics(
                    sqlite_path=source_result.sqlite_path
                )
            }
            aggregated_evidence = {
                (item.kmer, item.k, item.evidence_name, item.evidence_rank)
                for item in iter_retained_global_candidate_diagnostics(
                    sqlite_path=aggregated_result.sqlite_path
                )
            }

        self.assertEqual(source_evidence, aggregated_evidence)

    def test_global_builder_rejects_bad_source_index_mode(self) -> None:
        """Invalid source-index mode values should fail clearly."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            genome = root / "target.fna"
            genome.write_text(">target\nAAAAACCCCC\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            with self.assertRaisesRegex(ValueError, "source_index_mode"):
                build_global_candidate_evidence_sqlite(
                    genome_configs=configs,
                    k_values=[5],
                    sqlite_path=root / "bad.sqlite",
                    taxonomy_db=taxonomy,
                    source_index_mode="not_a_mode",
                )


class TestGlobalCandidateEvidenceAssignmentOptimisation(unittest.TestCase):
    """Tests for cached, batched global evidence assignment."""

    def test_assignment_reuses_taxonomy_result_for_repeated_taxid_sets(self) -> None:
        """Repeated taxid sets should use the cached evidence assignment."""
        from kmersutra.global_candidate_evidence import (
            assign_global_candidate_evidence_sqlite,
            initialise_global_candidate_database,
        )

        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            sqlite_path = root / "global.sqlite"
            initialise_global_candidate_database(sqlite_path=sqlite_path)
            connection = sqlite3.connect(sqlite_path)
            try:
                connection.executemany(
                    """
                    INSERT INTO global_kmers(
                        k, kmer, species_names, genome_ids, contig_ids,
                        taxids, clades, roles, example_position
                    )
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    [
                        (
                            5,
                            "AAAAA",
                            "Alpha target",
                            "G1",
                            "c1",
                            "11",
                            "AlphaGenus",
                            "target_species",
                            1,
                        ),
                        (
                            5,
                            "AAAAC",
                            "Alpha target",
                            "G1",
                            "c1",
                            "11",
                            "AlphaGenus",
                            "target_species",
                            2,
                        ),
                        (
                            5,
                            "AAACC",
                            "Alpha target",
                            "G1",
                            "c1",
                            "11",
                            "AlphaGenus",
                            "target_species",
                            3,
                        ),
                    ],
                )
                connection.commit()
            finally:
                connection.close()

            original = taxonomy.best_named_ancestor
            call_count = {"n": 0}

            def counted_best_named_ancestor(*, taxids, preferred_ranks=None):
                """Count calls to the underlying taxonomy lookup.

                Args:
                    taxids: Taxids to compare.
                    preferred_ranks: Evidence ranks to retain.

                Returns:
                    Result of the underlying taxonomy lookup.
                """
                call_count["n"] += 1
                return original(taxids=taxids, preferred_ranks=preferred_ranks)

            taxonomy.best_named_ancestor = counted_best_named_ancestor  # type: ignore[method-assign]
            summary = assign_global_candidate_evidence_sqlite(
                sqlite_path=sqlite_path,
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=2,
                max_per_evidence_per_k=10,
            )
            retained = {
                row["metric"]: row["value"]
                for row in summary
                if row["stage"] == "assign_global_evidence"
            }

        self.assertEqual(call_count["n"], 1)
        self.assertEqual(retained["diagnostics_retained"], 3)


class TestGlobalCandidateEvidenceCandidateUniverse(unittest.TestCase):
    """Tests for early genome-spread candidate-universe building."""

    def test_candidate_universe_samples_bounded_candidates(self) -> None:
        """Candidate mode should sample far fewer rows than exhaustive source mode."""
        from kmersutra.global_candidate_evidence import (
            collect_candidate_universe_sqlite,
        )

        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            genome = root / "alpha.fna"
            genome.write_text(">alpha\n" + "ACGT" * 100 + "\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            sqlite_path = root / "candidate.sqlite"
            summary = collect_candidate_universe_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=sqlite_path,
                batch_size=3,
                genome_bin_size=100,
                max_per_genome_bin=2,
                progress_interval=10,
            )
            connection = sqlite3.connect(sqlite_path)
            try:
                n_candidates = connection.execute(
                    "SELECT COUNT(*) FROM candidate_kmers"
                ).fetchone()[0]
                n_sources = connection.execute(
                    "SELECT COUNT(*) FROM global_kmer_sources"
                ).fetchone()[0]
            finally:
                connection.close()

        attempted = int(summary[0]["attempted_kmers"])
        sampled = int(summary[0]["sampled_candidate_kmers"])
        self.assertGreater(attempted, sampled)
        self.assertGreater(n_candidates, 0)
        self.assertEqual(n_candidates, n_sources)
        self.assertLessEqual(sampled, 8)

    def test_candidate_universe_retains_species_and_genus_evidence(self) -> None:
        """Candidate mode should globally validate sampled k-mers."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            target = root / "target.fna"
            neighbour = root / "neighbour.fna"
            target.write_text(">target\nAAAAACCCCCGGGGG\n", encoding="utf-8")
            neighbour.write_text(">neighbour\nAAAAATTTTTCCCCC\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=target,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=neighbour,
                    species_name="Alpha neighbour",
                    taxid="12",
                    role="near_neighbour",
                    clade="AlphaGenus",
                ),
            ]
            result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "candidate.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=2,
                source_index_mode="candidate_universe",
                genome_bin_size=5,
                max_per_genome_bin=2,
                max_per_evidence_per_k=50,
            )
            diagnostics = list(
                iter_retained_global_candidate_diagnostics(sqlite_path=result.sqlite_path)
            )
            evidence = {(item.evidence_name, item.evidence_rank) for item in diagnostics}
            connection = sqlite3.connect(result.sqlite_path)
            try:
                n_candidates = connection.execute(
                    "SELECT COUNT(*) FROM candidate_kmers"
                ).fetchone()[0]
                n_sources = connection.execute(
                    "SELECT COUNT(*) FROM global_kmer_sources"
                ).fetchone()[0]
            finally:
                connection.close()

        self.assertGreater(n_candidates, 0)
        self.assertGreaterEqual(n_sources, n_candidates)
        self.assertIn(("Alpha target", "species"), evidence)
        self.assertIn(("Alpha neighbour", "species"), evidence)
        self.assertIn(("AlphaGenus", "genus"), evidence)
        self.assertTrue(
            any(row["stage"] == "sample_candidate_universe" for row in result.collection_summary)
        )
        self.assertTrue(
            any(row["stage"] == "annotate_candidate_universe" for row in result.collection_summary)
        )

    def test_candidate_universe_rejects_bad_bin_settings(self) -> None:
        """Candidate mode should reject invalid genome-spread parameters."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            genome = root / "target.fna"
            genome.write_text(">target\nAAAAACCCCC\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            with self.assertRaisesRegex(ValueError, "genome_bin_size"):
                build_global_candidate_evidence_sqlite(
                    genome_configs=configs,
                    k_values=[5],
                    sqlite_path=root / "bad.sqlite",
                    taxonomy_db=taxonomy,
                    source_index_mode="candidate_universe",
                    genome_bin_size=0,
                )
            with self.assertRaisesRegex(ValueError, "max_per_genome_bin"):
                build_global_candidate_evidence_sqlite(
                    genome_configs=configs,
                    k_values=[5],
                    sqlite_path=root / "bad2.sqlite",
                    taxonomy_db=taxonomy,
                    source_index_mode="candidate_universe",
                    max_per_genome_bin=0,
                )


class TestCandidateUniverseAudit(unittest.TestCase):
    """Tests for candidate-universe validation audit outputs."""

    def test_candidate_audit_reports_species_and_genus_downgrade(self) -> None:
        """Audit should report globally validated and shared candidates."""
        from kmersutra.global_candidate_evidence import (
            build_global_candidate_evidence_sqlite,
            summarise_candidate_universe_audit_sqlite,
        )

        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            target = root / "target.fna"
            neighbour = root / "neighbour.fna"
            target.write_text(">target\nAAAAACCCCCGGGGG\n", encoding="utf-8")
            neighbour.write_text(">neighbour\nAAAAATTTTTCCCCC\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=target,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                ),
                GenomeConfig(
                    genome_fasta=neighbour,
                    species_name="Alpha neighbour",
                    taxid="12",
                    role="near_neighbour",
                    clade="AlphaGenus",
                ),
            ]
            result = build_global_candidate_evidence_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=root / "candidate.sqlite",
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=2,
                source_index_mode="candidate_universe",
                genome_bin_size=5,
                max_per_genome_bin=3,
                max_per_evidence_per_k=50,
            )
            audit = summarise_candidate_universe_audit_sqlite(
                sqlite_path=result.sqlite_path,
                taxonomy_db=taxonomy,
                preferred_ranks=["species", "genus"],
                batch_size=2,
            )

        self.assertTrue(audit)
        total_candidates = sum(int(row["candidate_kmers"]) for row in audit)
        total_validated = sum(int(row["globally_validated_candidates"]) for row in audit)
        total_species = sum(int(row["species_level_candidates"]) for row in audit)
        total_genus = sum(int(row["genus_level_candidates"]) for row in audit)
        total_shared = sum(int(row["shared_with_other_taxa_candidates"]) for row in audit)
        self.assertGreater(total_candidates, 0)
        self.assertEqual(total_candidates, total_validated)
        self.assertGreater(total_species, 0)
        self.assertGreater(total_genus, 0)
        self.assertGreater(total_shared, 0)

    def test_candidate_audit_rejects_bad_batch_size(self) -> None:
        """Audit should reject non-positive batch sizes defensively."""
        from kmersutra.global_candidate_evidence import (
            summarise_candidate_universe_audit_sqlite,
        )

        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            taxdump = root / "taxdump"
            write_test_taxdump(taxdump)
            taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
            sqlite_path = root / "missing.sqlite"
            with self.assertRaisesRegex(ValueError, "batch_size"):
                summarise_candidate_universe_audit_sqlite(
                    sqlite_path=sqlite_path,
                    taxonomy_db=taxonomy,
                    batch_size=0,
                )


class TestCandidateUniverseIndependentSampling(unittest.TestCase):
    """Tests for shifted cross-k candidate-universe sampling."""

    def test_candidate_universe_rejects_bad_cross_k_distance(self) -> None:
        """Negative cross-k marker distances should fail defensively."""
        from kmersutra.global_candidate_evidence import collect_candidate_universe_sqlite

        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            genome = root / "alpha.fna"
            genome.write_text(">alpha\n" + "ACGT" * 20 + "\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            with self.assertRaisesRegex(ValueError, "min_cross_k_marker_distance"):
                collect_candidate_universe_sqlite(
                    genome_configs=configs,
                    k_values=[5, 7],
                    sqlite_path=root / "candidate.sqlite",
                    min_cross_k_marker_distance=-1,
                )

    def test_candidate_universe_uses_shifted_cross_k_sampling(self) -> None:
        """Candidate mode should avoid selecting every k from the same local region."""
        from kmersutra.global_candidate_evidence import collect_candidate_universe_sqlite

        sequence = "A" * 80 + "C" * 80 + "G" * 80 + "T" * 80
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            genome = root / "alpha.fna"
            genome.write_text(f">alpha\n{sequence}\n", encoding="utf-8")
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Alpha target",
                    taxid="11",
                    role="target_species",
                    clade="AlphaGenus",
                )
            ]
            sqlite_path = root / "candidate.sqlite"
            summary = collect_candidate_universe_sqlite(
                genome_configs=configs,
                k_values=[5, 7, 9],
                sqlite_path=sqlite_path,
                batch_size=10,
                genome_bin_size=50,
                max_per_genome_bin=10,
                min_cross_k_marker_distance=40,
                assembly_aware_binning=False,
                progress_interval=1000,
            )
            connection = sqlite3.connect(sqlite_path)
            try:
                rows = connection.execute(
                    "SELECT k, first_contig_id, first_position FROM candidate_kmers"
                ).fetchall()
            finally:
                connection.close()
        sampled = int(summary[0]["sampled_candidate_kmers"])
        self.assertGreater(sampled, 0)
        self.assertTrue(rows)
        self.assertEqual(summary[0]["sampling_bin_phase"], "shifted_by_k")
        self.assertEqual(int(summary[0]["min_cross_k_marker_distance"]), 40)
        positions_by_k = defaultdict(list)
        for k, _, position in rows:
            positions_by_k[int(k)].append(int(position))
        for k_a, positions_a in positions_by_k.items():
            for k_b, positions_b in positions_by_k.items():
                if k_a >= k_b:
                    continue
                self.assertTrue(all(abs(a - b) >= 40 for a in positions_a for b in positions_b))


class TestGlobalCandidateAssemblyAwareSampling(unittest.TestCase):
    """Tests for assembly-aware candidate-universe sampling."""

    def test_candidate_universe_uses_global_bins_for_fragmented_small_assembly(self) -> None:
        """Fragmented viral-like assemblies should not get one full bin set per contig."""
        with TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            genome = root / "fragmented_viral.fna"
            genome.write_text(
                "\n".join(f">contig_{index}\n" + ("ACGT" * 250) for index in range(20)) + "\n",
                encoding="utf-8",
            )
            configs = [
                GenomeConfig(
                    genome_fasta=genome,
                    species_name="Fragmented viral example",
                    taxid="11",
                    role="target_species",
                    clade="ExampleVirus",
                )
            ]
            sqlite_path = root / "global.sqlite"
            summary = collect_global_kmer_sources_sqlite(
                genome_configs=configs,
                k_values=[5],
                sqlite_path=sqlite_path,
                batch_size=50,
                source_index_mode="candidate_universe",
                genome_bin_size=100,
                max_per_genome_bin=1,
                min_cross_k_marker_distance=0,
                assembly_aware_binning=True,
                assembly_small_min_bin_size=10000,
                assembly_small_target_bins=25,
                progress_interval=100000,
            )
        sampling = [row for row in summary if row.get("stage") == "sample_candidate_universe"][0]
        self.assertTrue(sampling["assembly_aware_binning"])
        self.assertEqual(sampling["effective_genome_bin_size"], 10000)
        self.assertLessEqual(int(sampling["sampled_candidate_kmers"]), 2)
        self.assertEqual(sampling["sampling_bin_phase"], "shifted_by_k_global_assembly")


class TestFastCrossKPositionIndex(unittest.TestCase):
    """Test the fast cross-k marker distance index."""

    def test_position_index_blocks_nearby_different_k(self) -> None:
        """Nearby markers at different k values should be rejected quickly."""
        from kmersutra.global_candidate_evidence import _CrossKPositionIndex

        index = _CrossKPositionIndex(min_distance=5000)
        index.add(contig_id="ctg1", position=10000, k=151)
        self.assertFalse(index.is_available(contig_id="ctg1", position=12000, k=101))
        self.assertTrue(index.is_available(contig_id="ctg1", position=12000, k=151))
        self.assertTrue(index.is_available(contig_id="ctg2", position=12000, k=101))
        self.assertTrue(index.is_available(contig_id="ctg1", position=20000, k=101))

    def test_position_index_allows_zero_distance_mode(self) -> None:
        """Zero minimum distance should disable cross-k filtering."""
        from kmersutra.global_candidate_evidence import _CrossKPositionIndex

        index = _CrossKPositionIndex(min_distance=0)
        index.add(contig_id="ctg1", position=10000, k=151)
        self.assertTrue(index.is_available(contig_id="ctg1", position=10001, k=101))


class TestCrossKIntervalSeparation(unittest.TestCase):
    """Test interval-aware cross-k locus separation."""

    def test_interval_gap_rejects_nested_cross_k_candidate(self) -> None:
        """A shorter k-mer nested inside a longer k-mer should be rejected."""
        from kmersutra.global_candidate_evidence import _cross_k_candidate_available

        self.assertFalse(
            _cross_k_candidate_available(
                selected_positions=[("contig1", 1000, 77)],
                contig_id="contig1",
                position=1010,
                k=51,
                min_cross_k_marker_distance=1,
            )
        )

    def test_interval_gap_allows_distant_cross_k_candidate(self) -> None:
        """Different k values should be allowed when they are different loci."""
        from kmersutra.global_candidate_evidence import _cross_k_candidate_available

        self.assertTrue(
            _cross_k_candidate_available(
                selected_positions=[("contig1", 1000, 77)],
                contig_id="contig1",
                position=1200,
                k=51,
                min_cross_k_marker_distance=50,
            )
        )
