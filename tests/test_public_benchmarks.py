"""Cross-check the archived public comparisons without downloading any reads."""

import csv
import hashlib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "benchmarks"
PUBLIC = ROOT / "public"


def read_table(*, path: Path) -> list[dict[str, str]]:
    """Load one benchmark table using its header.

    Args:
        path: Path to a UTF-8 tab-separated file.

    Returns:
        One mapping of column names to values per row.

    Raises:
        ValueError: If any record contains an unexpected number of fields.
    """
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Malformed row in {path}")
    return rows


class PublicBenchmarks(unittest.TestCase):
    """Keep accession metadata, source fingerprints and manuscript counts aligned."""

    def test_manifest(self) -> None:
        """Detect files added, lost or changed since the supplementary data import."""
        paths = set()
        for row in read_table(path=PUBLIC / "checksums.tsv"):
            path = ROOT / row["file"]
            with self.subTest(file=path.name):
                data = path.read_bytes()
                self.assertEqual(len(data), int(row["bytes"]))
                self.assertEqual(hashlib.sha256(data).hexdigest(), row["sha256"])
                self.assertTrue(read_table(path=path))
                paths.add(path)
        self.assertEqual(
            paths, set(PUBLIC.glob("*/*.tsv")) | {ROOT / "atcc_msa1003_hifi/truth_manifest.tsv"}
        )
        for run in read_table(path=PUBLIC / "datasets.tsv"):
            self.assertTrue((PUBLIC / run["run_accession"]).is_dir())

    def test_zymo_panel_and_threshold(self) -> None:
        """Count species separately from alternative labels at each archived setting."""
        root = PUBLIC / "ERR5396170"
        expected = {row["expected_label"] for row in read_table(path=root / "zymo_expected.tsv")}
        self.assertEqual(len(expected), 10)
        observations = read_table(path=root / "organism_evidence.tsv")
        for entry in read_table(path=root / "zymo_expanded.tsv"):
            rows = [
                r
                for r in observations
                if r["run_type"] == entry["run_type"] and r["threshold"] == entry["threshold"]
            ]
            self.assertEqual(
                {r["expected_organism"] for r in rows if int(r["best_unique_kmers"])}, expected
            )
            self.assertEqual(sum(int(r["reportable_rows"]) > 0 for r in rows), 2)
            self.assertEqual(entry["n_reportable_expected_organisms"], "2")
        calls = read_table(path=root / "reportable_rows.tsv")
        for entry in read_table(path=root / "zymo_thresholds.tsv"):
            matches = [r for r in calls if r["run_key"] == entry["run_key"]]
            self.assertEqual(len(matches), int(entry["n_reportable_rows"]))
            if entry["run_key"] == "minmixed_0p05":
                self.assertEqual(len(matches), 10)
                self.assertEqual(entry["n_expected_organisms_reportable"], "10/10")

    def test_hifi_comparison(self) -> None:
        """Verify that the four presets share a screen and only one was preselected."""
        root = PUBLIC / "SRR9328980"
        expected = read_table(path=ROOT / "atcc_msa1003_hifi/truth_manifest.tsv")
        self.assertEqual(sum(r["expected"] == "true" for r in expected), 20)
        results = read_table(path=root / "hifi_kmersutra.tsv")
        self.assertEqual(
            [r["call_preset"] for r in results if r["setting_context"] == "locked_primary"],
            ["lineage_aware"],
        )
        self.assertEqual(
            {
                (r["raw_expected_species_with_evidence"], r["raw_additional_species_with_evidence"])
                for r in results
            },
            {("20", "60")},
        )
        self.assertEqual(
            {
                r["call_preset"]: (
                    int(r["reportable_expected_species"]),
                    int(r["reportable_additional_species"]),
                )
                for r in results
            },
            {
                "lineage_aware": (10, 0),
                "conservative": (19, 3),
                "legacy": (19, 4),
                "strict": (5, 0),
            },
        )

    def test_offline_report(self) -> None:
        """Exercise the public CLI and verify that a changed table blocks publication."""
        import tempfile
        import shutil
        from scripts import public_benchmark_report as report

        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            output = folder / "report.html"
            self.assertEqual(report.main(argv=["--output", str(output)]), 0)
            text = output.read_text(encoding="utf-8")
            for label in ("20 of 20", "10 of 20", "2 of 10", "ERR5396170", "SRR9328980"):
                self.assertIn(label, text)
            self.assertNotIn('src="http', text)
            self.assertNotIn("/gpfs/", text)
            copied = folder / "benchmarks" / "public"
            shutil.copytree(PUBLIC, copied)
            (copied / "SRR9328980" / "hifi_kmersutra.tsv").write_text("changed", encoding="utf-8")
            with self.assertLogs(report.LOGGER, level="ERROR"):
                self.assertEqual(
                    report.main(argv=["--input-dir", str(copied), "--output", str(output)]), 1
                )
            self.assertEqual(output.read_text(encoding="utf-8"), text)
