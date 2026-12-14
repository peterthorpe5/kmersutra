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
        self.record = ncbi.summary_to_record(summary=SUMMARY, query_taxid="7", assembly_uid="9",
            source="refseq", plan=ncbi.TaxonPlan(taxid="7"))
        self.settings = dict(record=self.record, out_dir=self.root, formats=["genomic_fna"],
            force=False, retries=1, sleep_seconds=0, decompress=True, delete_archives=False,
            metadata_only=False, dry_run=False)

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
        args = ncbi.parse_args(argv=["--taxids","7","--out_dir",str(self.root),"--api_key","secret"])
        with patch.object(sys, "argv", ["cmd", "--api_key", "first", "--api_key=secret",
                                       "--api_k", "third", "--verbose"]):
            ncbi.write_run_config(path=self.path, args=args, plans=[])
        text = self.path.read_text()
        for key in ("first","secret","third"):
            self.assertNotIn(key,text)
        self.assertEqual(args.api_key,"secret")
        self.assertIn("--verbose",json.loads(text)["command"])

    def test_legacy_success_and_failure(self) -> None:
        """Keep successful and failed records separate and close both Entrez handles."""
        api = Mock()
        api.read.side_effect = [{"IdList":["1","2"]}, {"DocumentSummarySet":{"DocumentSummary":[SUMMARY]}},
                                {"DocumentSummarySet":{"DocumentSummary":[{}]}}]
        command = ["cmd","--taxids","7","--email","test@example.invalid","--out_dir",str(self.root),
                   "--sleep_seconds","0"]
        with patch.object(sys,"argv",command), patch.object(legacy,"_require_biopython",return_value=api), \
             patch.object(legacy,"urlopen",return_value=io.BytesIO(gzip.compress(DATA))) as get:
            legacy.main()
            local = next(self.root.rglob("*.fna"))
            legacy.download_and_extract_fasta(url="unused",output_path=local,timeout=1,force=False)
            get.assert_called_once()
        api.esearch.return_value.close.assert_called_once()
        self.assertEqual(api.esummary.return_value.close.call_count,2)
        self.assertEqual(local.read_bytes(),DATA)
        self.assertIn("TEST_001",(self.root/"genome_config.tsv").read_text())
        self.assertIn("No RefSeq",(self.root/"download_failures.tsv").read_text())
        self.assertEqual(legacy._assembly_url(ftp_path="ftp://example.invalid/x/"),
                         "https://example.invalid/x/x_genomic.fna.gz")

    def test_configure_and_paginate(self) -> None:
        """Use a local Entrez double for the complete search and metadata path."""
        api = Mock()
        api.read.side_effect = [{"Count":"3"},{"IdList":["9"]},
            {"DocumentSummarySet":{"DocumentSummary":[SUMMARY]}}]
        command = ["--taxids","7","--email","test@example.invalid","--out_dir",str(self.root),
                   "--sleep_seconds","0","--api_key","hidden","--formats","genomic_fna",
                   "--max_entrez_records_per_taxid","1","--decompress"]
        with patch.dict(sys.modules,{"Bio":SimpleNamespace(Entrez=api)}), \
            patch.object(ncbi,"Entrez",None),patch.object(ncbi,"urlopen",return_value=io.BytesIO(gzip.compress(DATA))):
            self.assertIs(legacy._require_biopython(),api)
            self.assertEqual(ncbi.main(argv=command),0)
            self.assertEqual(api.api_key,"hidden")
            self.assertEqual(api.esearch.call_args.kwargs["retmax"],1)
        self.assertIn("TEST_001",(self.root/"kmersutra_genome_config.tsv").read_text())
        self.assertNotIn("hidden",(self.root/"run_config.json").read_text())
        self.assertEqual(ncbi.read_tsv(path=self.root/"query_summary.tsv")[0]["n_species"],"1")

    def test_missing_dependencies_and_empty_results(self) -> None:
        """Test optional dependency errors and an empty search with no summary request."""
        with patch.dict(sys.modules, {"Bio":None}), self.assertRaises(ImportError):
            legacy._require_biopython()
        with patch.object(ncbi,"require_entrez",return_value=Mock()), \
             patch.object(ncbi,"entrez_read_retry",return_value={"Count":0}):
            self.assertEqual(ncbi.search_assembly_uids(taxid="7", retries=1, sleep_seconds=0),[])
        with self.assertRaises(ValueError):
            ncbi.fetch_assembly_summaries(assembly_uids=[], batch_size=0, retries=1,sleep_seconds=0)
        for source in ("genbank","prefer_genbank","prefer_refseq","refseq"):
            result = ncbi.choose_ftp_path(summary={**SUMMARY,"FtpPath_GenBank":"other"},source=source)
            self.assertEqual(result[0],source.removeprefix("prefer_"))
        self.assertEqual(ncbi.extract_strain_name(summary={"Biosource":{"InfraspeciesList":[{"Sub_value":"other"}]}}),"other")

    def test_retry_exhaustion(self) -> None:
        """Retain the cause of exhausted transient failures."""
        with self.assertRaises(RuntimeError) as error:
            ncbi.entrez_retry(func=Mock(side_effect=TimeoutError()), retries=2, sleep_seconds=0)
        self.assertIsInstance(error.exception.__cause__, TimeoutError)
        self.assertEqual(ncbi.entrez_retry(func=Mock(side_effect=[TimeoutError(),4]), retries=2, sleep_seconds=0),4)
