"""Check evidence accounting and incomplete input handling with small local fixtures."""

import gzip
import hashlib
import logging
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from kmersutra import atcc_reference as atcc
from kmersutra import benchmark_postprocess as post
from kmersutra import global_candidate_evidence as evidence
from kmersutra import panel_merge as merge
from kmersutra import reference_audit as audit
from kmersutra import spikein_summary as summary
from kmersutra import target_evidence as target
from kmersutra.taxonomy import TaxonomyDatabase
from tests.test_target_evidence import write_test_taxdump


class EvidenceBoundaries(unittest.TestCase):
    """Test invalid, incomplete and conflicting rows without using external data."""

    def setUp(self) -> None:
        """Prepare a throwaway directory and a two-genus taxonomy."""
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        taxdump = self.root / "taxdump"
        write_test_taxdump(root=taxdump)
        self.taxonomy = TaxonomyDatabase.from_taxdump(taxonomy_dir=taxdump)
        self.path = self.root / "data.sqlite"
        self.logger = logging.getLogger(__name__)

    def test_audit_and_assignment_agree(self) -> None:
        """All five possible outcomes should be traceable to the same source rows."""
        evidence.initialise_global_candidate_database(sqlite_path=self.path)
        values = [
            ("AAAAA", "", "use"),
            ("AAAAC", "11", "skip"),
            ("AAAAG", "11;21", "use"),
            ("AAAAT", "21", "use"),
            ("AAACA", "11", "use"),
        ]
        with closing(sqlite3.connect(self.path)) as connection:
            connection.executemany(
                "INSERT INTO candidate_kmers (k,kmer) VALUES (5,?)", [(v[0],) for v in values]
            )
            connection.executemany(
                "INSERT INTO global_kmers (k,kmer,species_names,genome_ids,contig_ids,taxids,"
                "clades,roles,example_position) VALUES (5,?,'Alpha','test','one',?,'Example',?,1)",
                values,
            )
            connection.commit()
        args = dict(
            sqlite_path=self.path,
            taxonomy_db=self.taxonomy,
            target_taxid="10",
            candidate_roles=["use"],
            preferred_ranks=["species", "genus"],
            batch_size=2,
            logger=self.logger,
        )
        rows = evidence.summarise_candidate_universe_audit_sqlite(**args)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["unranked_candidates"], 2)
        self.assertEqual(rows[0]["non_reportable_candidates"], 1)
        self.assertEqual(rows[0]["outside_target_candidates"], 1)
        result = evidence.assign_global_candidate_evidence_sqlite(**args)
        self.assertEqual(
            {
                row["metric"]: row["value"]
                for row in result
                if row["metric"]
                in {
                    "diagnostics_retained",
                    "skipped_no_taxid",
                    "skipped_unranked",
                    "skipped_outside_target",
                }
            },
            {
                "diagnostics_retained": 1,
                "skipped_no_taxid": 1,
                "skipped_unranked": 1,
                "skipped_outside_target": 1,
            },
        )
        retained = list(evidence.iter_retained_global_candidate_diagnostics(sqlite_path=self.path))
        self.assertEqual([r.kmer for r in retained], ["AAACA"])
        higher = evidence.summarise_candidate_universe_audit_sqlite(
            **{**args, "target_taxid": "", "preferred_ranks": ["species", "genus", "superkingdom"]}
        )
        self.assertEqual(higher[0]["higher_rank_candidates"], 1)

    def test_duplicate_diagnostics(self) -> None:
        """Duplicate insertions should leave a single retained diagnostic."""
        evidence.initialise_global_candidate_database(sqlite_path=self.path)
        row = dict(
            species_names="Alpha",
            clades="Example",
            k=5,
            kmer="AAAAA",
            genome_ids="a",
            contig_ids="c",
            example_position=1,
            taxids="11",
        )
        record = evidence._diagnostic_from_global_row(
            row=row,
            evidence_taxid="11",
            evidence_name="Alpha",
            evidence_rank="species",
            lineage_taxids="1;2;10;11",
        )
        self.assertEqual(record.species_name, "Alpha")
        with closing(sqlite3.connect(self.path)) as connection:
            self.assertTrue(
                evidence._insert_retained_diagnostic(connection=connection, diagnostic=record)
            )
            self.assertFalse(
                evidence._insert_retained_diagnostic(connection=connection, diagnostic=record)
            )
            self.assertEqual(evidence._flush_retained_rows(connection=connection, rows=[]), 0)
            with self.assertRaises(ValueError):
                evidence._flush_global_rows(
                    connection=connection, rows=[("x",)], source_index_mode="invalid"
                )

    def test_candidate_identity_and_distances(self) -> None:
        """Check reproducible ordering and isolation across independent contigs."""
        digest = hashlib.sha256(b"5\tAAAAA\tg\tc\t3").hexdigest()
        self.assertEqual(
            evidence._candidate_sampling_score(
                k=5, kmer="AAAAA", genome_id="g", contig_id="c", position=3
            ),
            int(digest[:16], 16),
        )
        options = dict(
            selected_positions=[("a", 1, 5), ("b", 1, 7)], contig_id="a", position=1, k=5
        )
        for distance in (0, 1):
            self.assertTrue(
                evidence._cross_k_candidate_available(
                    **options, min_cross_k_marker_distance=distance
                )
            )
        with self.assertRaises(ValueError):
            evidence._cross_k_candidate_available(**options, min_cross_k_marker_distance=-1)
        with self.assertRaises(ValueError):
            evidence._CrossKPositionIndex(min_distance=-1)
        self.assertEqual(evidence._join_semicolon_from_csv(value=None), "")
        self.assertFalse(evidence._normalise_semicolon_set(value=None))
        self.assertEqual(target._merge_semicolon_value(value="z;a", new_value="a"), "a;z")

    def test_bad_batch_sizes_do_not_create_files(self) -> None:
        """Reject invalid bounds before writing to the output directory."""
        for operation in (
            target.collect_target_candidates_sqlite,
            target.scan_non_target_matches_sqlite,
        ):
            with self.assertRaises(ValueError):
                operation(genome_configs=[], k_values=[5], sqlite_path=self.path, batch_size=0)
        for operation in (
            target.iter_target_evidence_diagnostics,
            evidence.iter_retained_global_candidate_diagnostics,
        ):
            with self.assertRaises(ValueError):
                list(operation(sqlite_path=self.path, chunk_size=0))
        with self.assertRaises(ValueError):
            target.summarise_diagnostics_stream(diagnostics=[], max_per_evidence_per_k=0)
        with self.assertRaises(ValueError):
            target.build_target_evidence_sqlite(
                genome_configs=[], k_values=[5], sqlite_path=self.path
            )
        self.assertFalse(self.path.exists())

    def test_unassignable_rows(self) -> None:
        """Skip unresolved keys, conflicts and assignments outside the selected subtree."""
        for source, other, tree, root in [
            ("", "", self.taxonomy, None),
            ("11", "21", self.taxonomy, None),
            ("11", "", self.taxonomy, "20"),
            ("11", "21", None, None),
        ]:
            row = dict(
                target_species="Alpha",
                target_taxids=source,
                non_target_taxids=other,
                target_clades="",
                non_target_clades="",
            )
            self.assertIsNone(
                target._row_to_diagnostic(
                    row=row,
                    taxonomy_db=tree,
                    target_taxid=root,
                    preferred_ranks=["species", "genus"],
                )
            )

    def test_merge_and_validation(self) -> None:
        """Distinguish malformed records from legitimate, unresolvable conflicts."""
        self.assertFalse(merge._split_semicolon(value=None))
        self.assertFalse(merge._split_semicolon(value=" "))
        self.assertEqual(merge._record_source_taxids(record={"evidence_taxid": "11"}), {"11"})
        group = [
            dict(kmer="AAAAA", k=5, species_name=name, clade=name) for name in ("Alpha", "Beta")
        ]
        self.assertEqual(
            merge._choose_without_taxonomy(group=group)[1], "removed_cross_clade_without_taxonomy"
        )
        for ids, reason in [
            (("", ""), "removed_no_source_taxids"),
            (("11", "21"), "removed_unsupported_taxonomic_rank"),
        ]:
            for row, taxid in zip(group, ids):
                row["source_taxids"] = taxid
            self.assertEqual(
                merge._choose_with_taxonomy(
                    group=group, taxonomy_db=self.taxonomy, preferred_ranks=["genus", "species"]
                )[1],
                reason,
            )
        for tree in (None, self.taxonomy):
            with self.assertLogs(self.logger, level="INFO"):
                merge.merge_panel_records(records=group, taxonomy_db=tree, logger=self.logger)
        with self.assertLogs(self.logger, level="INFO"):
            _, issues, _ = merge.validate_panel_records(
                records=[{"k": 4, "kmer": "A"}], logger=self.logger
            )
        self.assertEqual(
            {r["issue_type"] for r in issues},
            {"missing_column", "missing_evidence_rank", "kmer_length_mismatch"},
        )

    def test_file_and_truth_validation(self) -> None:
        """Verify metadata paths and distinguish missing truth files from stale hashes."""
        config = self.root / "config.tsv"
        for value in ("", "missing.fna"):
            with self.assertRaises(FileNotFoundError):
                atcc._resolve_fasta_path(config_path=config, value=value)
        self.assertIsNone(audit._resolve_fasta_path(genome_config=config, value=""))
        path = self.root / "a.fna.gz"
        self.assertEqual(
            audit._resolve_fasta_path(genome_config=config, value=path.name), path.resolve()
        )
        truth = SimpleNamespace(species_name="Alpha", truth_fasta=path, truth_fasta_sha256="a" * 64)
        with self.assertRaises(FileNotFoundError):
            audit.truth_checksums(truth_records=[truth])
        path.write_bytes(gzip.compress(b">XYZ_1234.1 some description\nACTG\n"))
        with audit.open_text_auto(path=path) as handle:
            self.assertTrue(handle.readline().startswith(">XYZ"))
        with self.assertRaises(ValueError):
            audit.truth_checksums(truth_records=[truth])
        truth.truth_fasta_sha256 = ""
        with self.assertLogs(self.logger, level="DEBUG"):
            checks = audit.truth_checksums(truth_records=[truth], logger=self.logger)
        self.assertIn(hashlib.sha256(path.read_bytes()).hexdigest(), checks)
        self.assertEqual(atcc._deduplication_key(row={"genome_fasta": "test"}), ("fasta", "test"))
        for taxid in ("", "2"):
            with self.assertRaises(ValueError):
                atcc._genus_node(taxonomy=self.taxonomy, taxid=taxid, species_name="Example")

    def test_empty_inputs(self) -> None:
        """Keep missing and header-only samples out of count and plot tables."""
        path = self.root / "sample_species_kmer_hits.tsv"
        path.write_text("k\tv\n", encoding="utf-8")
        empty = pd.DataFrame()
        frame = pd.DataFrame(
            [dict(run_dir=str(self.root), kmersutra_calls_tsv=path.name, kmersutra_out_dir=".")] * 2
            + [dict(run_dir=str(self.root), kmersutra_calls_tsv="", kmersutra_out_dir="")]
        )
        self.assertTrue(summary.load_detection_call_files(summary_df=frame).empty)
        for data in (empty, frame):
            self.assertTrue(summary.load_hit_summary_files(summary_df=data).empty)
        self.assertTrue(summary.build_by_spike_summary(species_df=empty).empty)
        self.assertTrue(summary.build_call_counts(species_df=empty).empty)
        self.assertTrue(
            summary.build_run_qc(
                summary_df=empty, expected_replicates=1, expected_spike_levels=[1]
            ).empty
        )
        with self.assertRaises(ValueError):
            summary.parse_expected_spike_levels(raw_value="1,bad")
        self.assertEqual(post.summarise_numeric_features(records=[]), [])
        for value in (None, "bad"):
            self.assertEqual(post._to_float(value=value, default=-1), -1)
        output = self.root / "empty.xlsx"
        post.write_excel_workbook(tables={"blank": []}, output_path=output)
        self.assertTrue(output.is_file())
