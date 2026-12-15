"""Guard the public documentation and the coverage figures displayed on GitHub."""

from __future__ import annotations

import ast
import contextlib
import io
import json
import re
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from scripts import coverage_summary as coverage
from KmerSutra_read_metrics import summarise_fastq_read_metrics_v3 as metrics

ROOT = Path(__file__).resolve().parents[1]


class TestQualityContract(unittest.TestCase):
    """Exercise the release checks without relying on CI or network access."""

    def test_threshold_uses_counts(self) -> None:
        """Reject exactly 95 percent even where a display rounds the figure up."""
        with tempfile.TemporaryDirectory() as temp:
            report = Path(temp) / "report.json"
            badge = Path(temp) / "badges/coverage.svg"
            for lines, branches, expected in [
                (95, 100, 1),
                (100, 90, 1),
                (95, 95, 1),
                (100, 91, 0),
                (96, 96, 0),
            ]:
                totals = dict(
                    covered_lines=lines,
                    covered_branches=branches,
                    num_statements=100,
                    num_branches=100,
                )
                report.write_text(json.dumps({"totals": totals}), encoding="utf-8")
                with (
                    contextlib.redirect_stdout(io.StringIO()) as log,
                    contextlib.redirect_stderr(io.StringIO()),
                ):
                    code = coverage.main(argv=["--report", str(report), "--badge", str(badge)])
                self.assertEqual(code, expected)
                percent = f"{(lines + branches) / 200:.2%}"
                self.assertIn(percent, log.getvalue())
                self.assertIn(percent, ET.parse(badge).getroot().attrib["aria-label"])

    def test_fastq_metrics(self) -> None:
        """Reject invalid records instead of publishing a partial read summary."""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "test.fastq"
            good = "@id\nACTG\n+\nIIII\n"
            path.write_text(good, encoding="utf-8")
            self.assertEqual(list(metrics.parse_fastq(path=path)), [("@id", "ACTG", "IIII")])
            for bad in (good[:-5], good.replace("+", "?"), good.replace("IIII", "I"), good[1:]):
                path.write_text(good + bad, encoding="utf-8")
                with self.assertRaises(ValueError):
                    list(metrics.parse_fastq(path=path))

    def test_bad_report(self) -> None:
        """Fail closed when branch totals are missing or counts are nonsensical."""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "invalid.json"
            for item in (
                "{",
                "[]",
                '{"totals":{"covered_lines":9,"num_statements":8}}',
                '{"totals":{"covered_lines":5,"num_statements":8}}',
            ):
                path.write_text(item, encoding="utf-8")
                with self.assertLogs(coverage.LOGGER, level="ERROR"):
                    self.assertEqual(coverage.main(argv=["--report", str(path)]), 2)
            with self.assertRaises(ValueError):
                coverage.write_badge(path=path, covered=1, total=0)

    def test_function_contracts(self) -> None:
        """Require a purpose, all arguments and a return or yield description."""
        for directory in (
            "kmersutra",
            "scripts",
            "kmersutra_ai_validation",
            "KmerSutra_read_metrics",
        ):
            for path in (ROOT / directory).rglob("*.py"):
                tree = ast.parse(path.read_text(encoding="utf-8"))
                for function in ast.walk(tree):
                    if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        continue
                    doc = ast.get_docstring(function) or ""
                    with self.subTest(module=path.name, function=function.name):
                        self.assertTrue(doc.strip())
                        args = function.args
                        parameters = [
                            *args.posonlyargs,
                            *args.args,
                            args.vararg,
                            *args.kwonlyargs,
                            args.kwarg,
                        ]
                        for param in parameters:
                            if param and param.arg not in {"self", "cls"}:
                                self.assertIn("\nArgs:\n", doc)
                                self.assertRegex(
                                    doc, rf"(?m)^    \*{{0,2}}{re.escape(param.arg)}: \S"
                                )
                        if not function.name.startswith("test_") and function.name not in {
                            "setUp",
                            "tearDown",
                        }:
                            self.assertRegex(doc, r"(?m)^(Returns|Yields):\n    \S")
