"""Keep the public walkthrough executable and its interpretation reproducible."""

import csv
import re
import shlex
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from kmersutra.cli import build_clade_kmer_panel as build
from kmersutra.cli import screen_reads_for_clade_kmers as screen

ROOT = Path(__file__).resolve().parents[1]


class TestReadmeExample(unittest.TestCase):
    """Run the two local commands from the README against the bundled example."""

    def test_worked_example(self) -> None:
        """Distinguish observed evidence below the threshold from a missing signal."""
        markdown = (ROOT / "README.md").read_text(encoding="utf-8")
        blocks = re.findall(r"^```bash\n(.*?)^```", markdown, re.DOTALL | re.MULTILINE)
        commands = [shlex.split(block.replace("\\\n", " ")) for block in blocks if "demo/" in block]
        self.assertEqual(
            [cmd[0] for cmd in commands], ["kmersutra-build-panel", "kmersutra-screen"]
        )
        with tempfile.TemporaryDirectory() as directory:
            for module, command in zip((build, screen), commands):
                argv = [
                    str(Path(directory) / arg) if arg.startswith("demo/") else arg
                    for arg in command
                ]
                with patch("sys.argv", argv):
                    self.assertIn(module.main(), (None, 0))
            folder = Path(directory) / "demo/screen"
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
