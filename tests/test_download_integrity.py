"""Test local file integrity and downloader metadata without contacting a remote server."""

import gzip
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from kmersutra import ncbi_genomes as ncbi
from kmersutra.atomic import copy_complete_file
from kmersutra.cli import download_ncbi_taxon_genomes as legacy

SUMMARY = {
    "AssemblyAccession": "TEST_001",
    "FtpPath_RefSeq": "ftp://example.invalid/TEST_001",
    "SpeciesName": "Example alpha",
    "SpeciesTaxid": "7",
    "AssemblyLevel": "Complete Genome",
    "Biosource": {"InfraspeciesList": [{"Sub_type": "strain", "Sub_value": "toy"}]},
}
DATA = b">toy\nACCT\n"


class TestTransfers(unittest.TestCase):
    """Test file publication, retries, audit records and optional imports."""

    def setUp(self) -> None:
        """Create isolated temporary paths and a synthetic assembly record."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "file"
        self.record = ncbi.summary_to_record(
            summary=SUMMARY,
            query_taxid="7",
            assembly_uid="9",
            source="refseq",
            plan=ncbi.TaxonPlan(taxid="7"),
        )
        self.settings = dict(
            record=self.record,
            out_dir=self.root,
            formats=["genomic_fna"],
            force=False,
            retries=1,
            sleep_seconds=0,
            decompress=True,
            delete_archives=False,
            metadata_only=False,
            dry_run=False,
        )

    def test_malformed_metadata(self) -> None:
        """Reject bad headers, missing paths and directories masquerading as FASTA files."""
        self.path.write_text("", encoding="utf-8")
        self.assertEqual(ncbi.read_tsv(path=self.path), [])
        self.assertEqual(ncbi.load_custom_genome_config_rows(path=self.path), [])
        self.path.write_text("a\tb\n\n1\n2\t3\t4\n", encoding="utf-8")
        self.assertEqual(ncbi.read_tsv(path=self.path), [{"a": "1", "b": ""}, {"a": "2", "b": "3"}])
        with self.assertRaises(ValueError):
            ncbi.load_custom_genome_config_rows(path=self.path)
        for contents in ("accession\n", "bad\ntest\n"):
            self.path.write_text(contents, encoding="utf-8")
            with self.assertRaises(ValueError):
                ncbi.load_excluded_accessions(path=self.path)
        header = ncbi.KMERSUTRA_CONFIG_HEADER[:4]
        for value in ("  ", str(self.root / "missing"), str(self.root)):
            row = [value if key == "genome_fasta" else "sample" for key in header]
            self.path.write_text("\t".join(header) + "\n" + "\t".join(row) + "\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                ncbi.load_custom_genome_config_rows(path=self.path)
        for value in (None, "", "NaN", "inf", "bad"):
            self.assertEqual(ncbi.parse_int(value=value, default=-2), -2)
        self.assertEqual(ncbi.normalise_tsv_value(value=None), "")

    def test_limits_are_audited(self) -> None:
        """Differentiate a species cap from the overall assembly limit."""
        args = ncbi.parse_args(argv=["--out_dir", str(self.root), "--taxids", "7"])
        plan = ncbi.TaxonPlan(taxid="7", best_per_species=1, max_assemblies=1)
        with patch.object(ncbi, "search_assembly_uids", return_value=[]):
            self.assertEqual(ncbi.collect_records_for_plan(plan=plan, args=args), ([], []))
        summaries = [
            {
                **SUMMARY,
                "AssemblyAccession": f"TEST_{i}",
                "SpeciesName": name,
                "SpeciesTaxid": str(taxid),
            }
            for i, (taxid, name) in enumerate(
                [(7, "Example alpha"), (7, "Example alpha"), (8, "Example beta")]
            )
        ]
        with (
            patch.object(ncbi, "search_assembly_uids", return_value=["1", "2", "3"]),
            patch.object(ncbi, "fetch_assembly_summaries", return_value=summaries),
        ):
            selected, audit = ncbi.collect_records_for_plan(
                plan=plan, args=args, excluded_accessions={"OTHER"}
            )
        self.assertEqual(len(selected), 1)
        self.assertEqual(
            {r["filter_reason"] for r in audit},
            {"retained", "excluded_by_max_assemblies", "excluded_by_best_per_species"},
        )
        for key in ("min_scaffold_n50", "min_contig_n50"):
            self.assertEqual(
                ncbi.evaluate_record_filter_reason(record=self.record, **{key: 10}),
                "excluded_by_assembly_quality",
            )
        self.assertEqual(
            ncbi.choose_ftp_path(summary=SUMMARY, source="prefer_genbank")[0], "refseq"
        )

    def test_empty_taxid_plan_and_missing_email(self) -> None:
        """Fail locally before any public database query."""
        self.path.write_text("taxid\trole\n\tbackground\n", encoding="utf-8")
        argv = ["--out_dir", str(self.root)]
        args = ncbi.parse_args(argv=[*argv, "--taxid_plan", str(self.path)])
        with self.assertRaises(ValueError):
            ncbi.build_taxon_plan(args=args)
        with patch.object(ncbi, "configure_logging"), self.assertRaisesRegex(ValueError, "email"):
            ncbi.main(argv=[*argv, "--taxids", "7"])

    def test_audit_of_failed_and_excluded_files(self) -> None:
        """Retain the reason a file was dropped even after metadata selection."""
        argv = ["--out_dir", str(self.root), "--email", "test@example.invalid", "--taxids", "7"]
        self.path.write_bytes(b">NC_123456.1\nACTG\n")
        for file_info, reason in [
            ({"genomic_fna_status": "failed:mock"}, "download_failed"),
            ({"genome_fasta": str(self.path)}, "excluded_by_sequence_accession_table"),
        ]:
            audit = [{"assembly_accession": self.record.assembly_accession}]
            with (
                patch.object(ncbi, "configure_logging"),
                patch.object(ncbi, "configure_entrez"),
                patch.object(ncbi, "collect_records_for_plan", return_value=([self.record], audit)),
                patch.object(ncbi, "download_record_files", return_value=file_info),
                patch.object(ncbi, "load_excluded_accessions", return_value={"NC_123456"}),
            ):
                ncbi.main(argv=argv)
            saved = ncbi.read_tsv(path=self.root / "ncbi_assembly_candidate_audit.tsv")
            self.assertEqual(saved[0]["filter_reason"], reason)

    def test_atomic_copy(self) -> None:
        """Reject short transfers without losing a previous complete output."""
        self.path.write_bytes(b"old")
        broken = Mock()
        broken.read.side_effect = [b"first block", OSError("interrupted")]
        for stream in (broken, io.BytesIO()):
            with self.assertRaises(OSError):
                copy_complete_file(source=stream, destination=self.path)
            self.assertEqual(self.path.read_bytes(), b"old")
            self.assertEqual(list(self.root.iterdir()), [self.path])
        copy_complete_file(source=io.BytesIO(DATA), destination=self.path)
        self.assertEqual(self.path.read_bytes(), DATA)

    def test_download_retry_and_cache(self) -> None:
        """Retry timeouts and leave a complete cached file untouched after failure."""
        options = dict(out_path=self.path, force=False, retries=2, sleep_seconds=0)
        self.assertEqual(ncbi.download_file(url="", **options), "missing_url")
        options["url"] = "https://example.invalid/test"
        with patch.object(ncbi, "urlopen", side_effect=[TimeoutError(), io.BytesIO(DATA)]) as get:
            self.assertEqual(ncbi.download_file(**options), "downloaded")
            self.assertEqual(ncbi.download_file(**options), "exists")
            self.assertEqual(get.call_count, 2)
        options["force"] = True
        with patch.object(ncbi, "urlopen", side_effect=OSError("failed")):
            self.assertTrue(ncbi.download_file(**options).startswith("failed:"))
            self.assertEqual(self.path.read_bytes(), DATA)

    def test_metadata_and_compression(self) -> None:
        """Confirm planned, compressed, reused, deleted and failed archive states."""
        with patch.object(ncbi, "urlopen", return_value=io.BytesIO(gzip.compress(DATA))) as get:
            planned = ncbi.download_record_files(**{**self.settings, "dry_run": True})
            get.assert_not_called()
            self.assertEqual(planned["genomic_fna_status"], "planned")
            archived = ncbi.download_record_files(**{**self.settings, "decompress": False})
            self.assertEqual(archived["genome_fasta"], archived["genome_fasta_gz"])
            result = ncbi.download_record_files(**self.settings)
            self.assertEqual(Path(result["genome_fasta"]).read_bytes(), DATA)
            result = ncbi.download_record_files(**{**self.settings, "delete_archives": True})
            self.assertEqual(result["genomic_fna_decompress_status"], "exists")
            self.assertFalse(Path(result["genome_fasta_gz"]).exists())
        with patch.object(ncbi, "urlopen", side_effect=TimeoutError()):
            failed = ncbi.download_record_files(**self.settings)
        self.assertFalse(failed["genome_fasta"])
        self.assertTrue(failed["download_status"].startswith("failed"))

    def test_invalid_compressed_stream(self) -> None:
        """Truncated gzip input must leave no output even if the first block decoded."""
        archive = self.root / "test.gz"
        archive.write_bytes(gzip.compress(DATA)[:-3])
        with self.assertRaises(EOFError):
            ncbi.decompress_gzip(gzip_path=archive, out_path=self.path)
        self.assertFalse(self.path.exists())

    def test_redact_without_mutation(self) -> None:
        """Redact key options including repeated, abbreviated and equals forms."""
        args = ncbi.parse_args(
            argv=["--taxids", "7", "--out_dir", str(self.root), "--api_key", "secret"]
        )
        with patch.object(
            sys,
            "argv",
            ["cmd", "--api_key", "first", "--api_key=secret", "--api_k", "third", "--verbose"],
        ):
            ncbi.write_run_config(path=self.path, args=args, plans=[])
        text = self.path.read_text()
        for key in ("first", "secret", "third"):
            self.assertNotIn(key, text)
        self.assertEqual(args.api_key, "secret")
        self.assertIn("--verbose", json.loads(text)["command"])

    def test_legacy_success_and_failure(self) -> None:
        """Keep successful and failed records separate and close both Entrez handles."""
        api = Mock()
        api.read.side_effect = [
            {"IdList": ["1", "2"]},
            {"DocumentSummarySet": {"DocumentSummary": [SUMMARY]}},
            {"DocumentSummarySet": {"DocumentSummary": [{}]}},
        ]
        command = [
            "cmd",
            "--taxids",
            "7",
            "--email",
            "test@example.invalid",
            "--out_dir",
            str(self.root),
            "--sleep_seconds",
            "0",
        ]
        with (
            patch.object(sys, "argv", command),
            patch.object(legacy, "_require_biopython", return_value=api),
            patch.object(legacy, "urlopen", return_value=io.BytesIO(gzip.compress(DATA))) as get,
        ):
            legacy.main()
            local = next(self.root.rglob("*.fna"))
            legacy.download_and_extract_fasta(
                url="unused", output_path=local, timeout=1, force=False
            )
            get.assert_called_once()
        api.esearch.return_value.close.assert_called_once()
        self.assertEqual(api.esummary.return_value.close.call_count, 2)
        self.assertEqual(local.read_bytes(), DATA)
        self.assertIn("TEST_001", (self.root / "genome_config.tsv").read_text())
        self.assertIn("No RefSeq", (self.root / "download_failures.tsv").read_text())
        self.assertEqual(
            legacy._assembly_url(ftp_path="ftp://example.invalid/x/"),
            "https://example.invalid/x/x_genomic.fna.gz",
        )

    def test_configure_and_paginate(self) -> None:
        """Use a local Entrez double for the complete search and metadata path."""
        api = Mock()
        api.read.side_effect = [
            {"Count": "3"},
            {"IdList": ["9"]},
            {"DocumentSummarySet": {"DocumentSummary": [SUMMARY]}},
        ]
        command = [
            "--taxids",
            "7",
            "--email",
            "test@example.invalid",
            "--out_dir",
            str(self.root),
            "--sleep_seconds",
            "0",
            "--api_key",
            "hidden",
            "--formats",
            "genomic_fna",
            "--max_entrez_records_per_taxid",
            "1",
            "--decompress",
        ]
        with (
            patch.dict(sys.modules, {"Bio": SimpleNamespace(Entrez=api)}),
            patch.object(ncbi, "Entrez", None),
            patch.object(ncbi, "urlopen", return_value=io.BytesIO(gzip.compress(DATA))),
        ):
            self.assertIs(legacy._require_biopython(), api)
            self.assertEqual(ncbi.main(argv=command), 0)
            self.assertEqual(api.api_key, "hidden")
            self.assertEqual(api.esearch.call_args.kwargs["retmax"], 1)
        self.assertIn("TEST_001", (self.root / "kmersutra_genome_config.tsv").read_text())
        self.assertNotIn("hidden", (self.root / "run_config.json").read_text())
        self.assertEqual(ncbi.read_tsv(path=self.root / "query_summary.tsv")[0]["n_species"], "1")

    def test_missing_dependencies_and_empty_results(self) -> None:
        """Test optional dependency errors and an empty search with no summary request."""
        with patch.dict(sys.modules, {"Bio": None}), self.assertRaises(ImportError):
            legacy._require_biopython()
        with (
            patch.object(ncbi, "require_entrez", return_value=Mock()),
            patch.object(ncbi, "entrez_read_retry", return_value={"Count": 0}),
        ):
            self.assertEqual(ncbi.search_assembly_uids(taxid="7", retries=1, sleep_seconds=0), [])
        with self.assertRaises(ValueError):
            ncbi.fetch_assembly_summaries(
                assembly_uids=[], batch_size=0, retries=1, sleep_seconds=0
            )
        for source in ("genbank", "prefer_genbank", "prefer_refseq", "refseq"):
            result = ncbi.choose_ftp_path(
                summary={**SUMMARY, "FtpPath_GenBank": "other"}, source=source
            )
            self.assertEqual(result[0], source.removeprefix("prefer_"))
        self.assertEqual(
            ncbi.extract_strain_name(
                summary={"Biosource": {"InfraspeciesList": [{"Sub_value": "other"}]}}
            ),
            "other",
        )

    def test_retry_exhaustion(self) -> None:
        """Retain the cause of exhausted transient failures."""
        with self.assertRaises(RuntimeError) as error:
            ncbi.entrez_retry(func=Mock(side_effect=TimeoutError()), retries=2, sleep_seconds=0)
        self.assertIsInstance(error.exception.__cause__, TimeoutError)
        self.assertEqual(
            ncbi.entrez_retry(
                func=Mock(side_effect=[TimeoutError(), 4]), retries=2, sleep_seconds=0
            ),
            4,
        )
