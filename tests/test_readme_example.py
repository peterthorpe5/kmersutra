"""Keep the public walkthrough executable and its interpretation reproducible."""

import csv
import json
import re
import shlex
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from kmersutra.cli import build_clade_kmer_panel as build
from kmersutra.cli import explore
from kmersutra.cli import rescore
from kmersutra.cli import review as explain
from kmersutra.cli import screen_reads_for_clade_kmers as screen

ROOT = Path(__file__).resolve().parents[1]


class TestReadmeExample(unittest.TestCase):
    """Build, screen and rescore the bundled example using the README commands."""

    def test_worked_example(self) -> None:
        """Distinguish observed evidence below the threshold from a missing signal."""
        markdown = (ROOT / "README.md").read_text(encoding="utf-8")
        blocks = re.findall(r"^```bash\n(.*?)^```", markdown, re.DOTALL | re.MULTILINE)
        commands = [shlex.split(block.replace("\\\n", " ")) for block in blocks if "demo/" in block]
        self.assertEqual(
            [cmd[0] for cmd in commands],
            [
                "kmersutra-build-panel",
                "kmersutra-screen",
                "kmersutra-explore",
                "kmersutra-rescore",
                "kmersutra-review",
            ],
        )
        with tempfile.TemporaryDirectory() as directory:
            for module, command in zip(
                (build, screen, explore, rescore, explain), commands, strict=True
            ):
                argv = [
                    str(Path(directory) / arg) if arg.startswith("demo/") else arg
                    for arg in command
                ]
                with patch("sys.argv", argv):
                    self.assertIn(module.main(), (None, 0))
            folder = Path(directory) / "demo/screen"
            self.assertTrue((folder / "evidence_explorer.html").is_file())
            explorer = (folder.parent / "explorer.html").read_text(encoding="utf-8")
            self.assertIn('"id":"ASM_ALPHA"', explorer)
            self.assertIn('"query_bases":true', explorer)
            self.assertIn('"origin":"panel"', explorer)
            self.assertIn('"kind":"recovered"', explorer)
            self.assertIn("Read positions", explorer)
            self.assertIn('"total":19', explorer)
            comparison = folder.parent / "decisions"
            self.assertTrue((comparison / "index.html").is_file())
            with (comparison / "decisions.tsv").open(encoding="utf-8") as handle:
                evidence = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [r["primary_stage"] for r in evidence], ["initial_criteria", "no_marker"]
            )
            with (folder / "species_detection_calls.tsv").open(encoding="utf-8") as table:
                rows = list(csv.DictReader(table, delimiter="\t"))
            self.assertEqual(
                [r["call"] for r in rows], ["observed_below_threshold", "not_detected"]
            )
            self.assertEqual(
                [
                    rows[0][field]
                    for field in (
                        "n_hits",
                        "n_unique_kmers",
                        "n_positive_sequences",
                        "n_k_values_positive",
                        "best_k",
                        "signal_confidence_score",
                    )
                ],
                ["19", "10", "1", "2", "7", "0.5472"],
            )
            page = (folder / "species_detection_report.html").read_text(encoding="utf-8")
            self.assertIn("No species passed", page)
            self.assertIn("Evidence below the reporting criteria", page)
            self.assertIn("Species alpha", page)
            review = folder.parent / "review"
            audit = json.loads((review / "audit.json").read_text(encoding="utf-8"))
            self.assertEqual(audit["raw_reads_processed"], 0)
            self.assertEqual(audit["evidence_rows"], len(rows))
            self.assertEqual(audit["settings"], 27)
            self.assertTrue((review / "index.html").is_file())
            with (review / "summary.tsv").open(encoding="utf-8") as table:
                results = list(csv.DictReader(table, delimiter="\t"))
            self.assertEqual(len(results), audit["settings"])
            self.assertTrue(all(r["reported"] == "0" and r["recall"] == "" for r in results))
