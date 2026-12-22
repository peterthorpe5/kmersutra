"""Regression tests for the general caller inventory and interactive rule comparison."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from kmersutra import explorer, rescore
from kmersutra.build_panel import load_panel
from kmersutra.io import write_tsv
from kmersutra.panel_labels import species_rows
from kmersutra.summarise_hits import load_panel_species_metadata
from tests.test_explorer import payload
from tests.test_rescore import BODY, HEADER


class PanelLabels(unittest.TestCase):
    """Exercise arbitrary taxa without using an expected species list."""

    def setUp(self) -> None:
        """Make a self-consistent fictional label."""
        self.entry = dict(
            kmer="AACGT",
            k="5",
            panel_type="species_unique",
            species_name="",
            clade="Example alpha",
            evidence_name="Example alpha",
            evidence_taxid="7654",
            evidence_rank="species",
            source_taxids="7654",
        )

    def test_all_sources_and_unnamed(self) -> None:
        """Require identical naming for the index and the inventory of zero-hit labels."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fiction.tsv.gz"
            rows = [
                self.entry,
                dict(self.entry, kmer="AGGTA", clade="A broad group"),
                dict(self.entry, kmer="AATCT", species_name="Alternative one"),
                dict(self.entry, kmer="ACGAT", panel_type="genus_core"),
            ]
            write_tsv(records=rows, output_path=path)
            panel = load_panel(panel_path=path)[5]
            keys = load_panel_species_metadata(panel_path=path)
            names = [r["species_name"] for r in keys]
            self.assertEqual(names, ["Alternative one", "Example alpha"])
            self.assertEqual(panel["AACGT"][0].species_name, "Example alpha")
            self.assertEqual(panel["AGGTA"][0].panel_type, "species_unassigned")
            self.assertEqual(panel["ACGAT"][0].panel_type, "genus_core")
            self.assertEqual(self.entry["species_name"], "")

    def test_ambiguous_metadata(self) -> None:
        """Keep non-species evidence separate and reject ambiguous merges in either order."""
        for key, value in (
            ("evidence_name", ""),
            ("evidence_taxid", "1"),
            ("evidence_taxid", "not-an-id"),
            ("source_taxids", "7654;6789"),
            ("evidence_rank", "genus"),
            ("clade", "Mixed samples"),
        ):
            item = next(species_rows(records=[self.entry | {key: value}]))
            self.assertEqual(item["panel_type"], "species_unassigned")
        other = dict(self.entry, evidence_taxid="8888", source_taxids="8888")
        named = dict(self.entry, species_name="Example alpha")
        for left, right in ((self.entry, named), (named, self.entry), (other, self.entry)):
            with self.assertRaises(ValueError):
                list(species_rows(records=[left, right]))
        self.assertEqual(len(list(species_rows(records=[self.entry, self.entry]))), 2)


class ReportingComparison(unittest.TestCase):
    """Run the exact embedded functions against the Python implementation."""

    def setUp(self) -> None:
        """Build a portable multi-sample report with no taxonomy or read sidecars."""
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.source = self.root / "source.tsv"
        self.source.write_text(
            HEADER + BODY + "B\tNovel none\tG\t0\t0\t0\t0\t0\t0\t0\n",
            encoding="utf-8",
        )
        self.report = self.root / "board.html"
        explorer.build(evidence=self.source, output=self.report)
        self.data = payload(path=self.report)

    def test_panel_counts(self) -> None:
        """Reject stale, ambiguous and impossible denominators and preserve all calls."""
        digest = rescore._hash(path=self.source)
        header = "sample_id\tspecies_name\tclade\tpanel_markers\tevidence_sha256\n"
        line = f"A\tGroup top\tG\t125\t{digest}\n"
        counts = self.root / "denominators.tsv"
        counts.write_text(header + line)
        page = self.root / "with_counts.html"
        explorer.build(evidence=self.source, output=page, panel_counts=counts)
        data = payload(path=page)
        first = data["samples"][0]["rows"][0]
        self.assertEqual(first.pop("panelMarkers"), 125)
        self.assertEqual(first.pop("panelOrigin"), "supplied count")
        self.assertEqual(data["samples"], self.data["samples"])
        for bad in (
            line.replace(digest, "wrong"),
            line * 2,
            line.replace("125\t", "99\t"),
            line.replace("Group top", "Missing"),
            line.replace("125\t", "-1\t"),
        ):
            counts.write_text(header + bad)
            target = self.root / "invalid.html"
            with self.assertRaises(ValueError):
                explorer.build(evidence=self.source, output=target, panel_counts=counts)
            self.assertFalse(target.exists())

    def test_blind_and_scored(self) -> None:
        """Keep an answer key downstream of the caller, including an empty expected set."""
        truth = self.root / "truth.tsv"
        truth.write_text("sample_id\tspecies_name\nA\tOther small\nB\t-\n")
        scored = self.root / "scored.html"
        explorer.build(evidence=self.source, output=scored, truth=truth)
        self.assertEqual(
            [s["rows"] for s in self.data["samples"]],
            [s["rows"] for s in payload(path=scored)["samples"]],
        )
        self.assertEqual(self.data["profiles"]["review_one"][rescore.GLOBAL], 0.01)
        self.assertEqual(self.data["reference"][rescore.GLOBAL], 0.25)
        self.assertNotIn("__COMPARISON__", self.report.read_text())

    @unittest.skipUnless(shutil.which("node"), "Optional Node.js parity test")
    def test_engine(self) -> None:
        """Test every column, alias counting, warnings, missing assessments and switches."""
        source = self.report.read_text()
        engine = "\n".join(
            re.search(r'<script id="' + k + r'">([\s\S]+?)</script>', source)[1]
            for k in ("engine", "ruleComparison")
        )
        script = engine + """
const data = JSON.parse(require('fs').readFileSync(0,'utf8'));
const out = [];
for (const block of data.samples) {
  for (const ref of [data.reference, {...data.reference, flag_dominance:true},
                     {...data.reference, allow_mixed_species:false}]) {
    const cols = compareRuleSets(block,ref,data.profiles,data.checks);
    const raw = replay(initial(block.rows,ref,data.checks),ref);
    const key = new Set(['Other small', 'Outside']);
    const unknown = countsForRule(cols[0],cols[0].reports,null);
    if (unknown.matched !== null || unknown.extra !== null) throw Error("Unscored");
    const matrix = matrixData(raw.rows,cols,key);
    if (!matrix.some(r=>r.name==='Outside' && !r.best)) throw Error("Missing comparison");
    if (block.id === 'A') {
      const group = raw.rows.map(r=>({...r,species:'Merged',report:true}));
      const merged = describeRules('live','Live',ref,{...raw,rows:group});
      if (merged.reports.size!==1) throw Error("Duplicate count");
      const totals = countsForRule(merged,new Set(),new Set());
      if (totals.extra!==1 || totals.matched!==0) throw Error("Explicit negative");
    }
    out.push(cols.map(c=>[c.profile,[...c.reports].sort(),[...c.flags].sort()]));
  }
}
console.log(JSON.stringify(out));
"""
        result = subprocess.run(
            ["node", "-e", script],
            input=json.dumps(self.data),
            capture_output=True,
            check=True,
            text=True,
        )
        comparisons = json.loads(result.stdout)
        blocks = explorer._source(path=self.source)[0]
        self.assertEqual(len(comparisons), 6)
        for i, choices in enumerate(comparisons):
            self.assertEqual(len(choices), 5 if i % 3 == 2 else 6)
            if i % 3 != 2:
                self.assertIsNot(choices[-1][0]["flag_dominance"], choices[0][0]["flag_dominance"])
            for params, names, flags in choices:
                native = explorer._sample(
                    block=blocks[i // 3],
                    profile=params,
                    aliases={},
                    expected=None,
                    background=set(),
                )["rows"]
                reported = [r for r in native if r["baseline"][1] == "reportable_species"]
                self.assertEqual(names, sorted(r["species"] for r in reported))
                self.assertEqual(
                    flags,
                    sorted(
                        r["species"] for r in reported
                        if r["baseline"][2] == "same_genus_dominance_flagged"
                    ),
                )

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional browser test")
    def test_offline(self) -> None:
        """Check card selection, matrix, live changes, reset and the Excel export."""
        from openpyxl import load_workbook
        from playwright.sync_api import sync_playwright

        # Chromium cancels downloads when the driver stages them under a symlink.
        with patch.dict(os.environ, TMPDIR=str(self.root.resolve())), sync_playwright() as engine:
            browser = engine.chromium.launch(
                executable_path=os.environ["KMERSUTRA_CHROMIUM"],
                downloads_path=self.root.resolve() / "downloads",
            )
            page = browser.new_page()
            page.goto(self.report.as_uri())
            page.click("#toggleMatrix")
            page.click('[data-apply-rule="review_one"]')
            self.assertEqual(page.input_value("#n_min_mixed_species_fraction"), "1")
            page.check("#changedNames")
            self.assertIn("Other small", page.inner_text("#matrixTable"))
            page.click('[data-apply-rule="warning"]')
            self.assertTrue(page.is_checked("#c_flag_dominance"))
            self.assertEqual(page.input_value("#n_min_mixed_species_fraction"), "25")
            page.fill("#n_min_mixed_species_fraction", "1")
            page.locator("#n_min_mixed_species_fraction").press("Tab")
            self.assertEqual(page.evaluate("p.min_mixed_species_fraction"), 0.01)
            page.click("#reset")
            self.assertFalse(page.is_checked("#c_flag_dominance"))
            self.assertEqual(page.input_value("#n_min_mixed_species_fraction"), "25")
            with page.expect_download() as download:
                page.click("#excel")
            path = self.root / "output.xlsx"
            download.value.save_as(path)
            book = load_workbook(filename=path, read_only=True)
            try:
                self.assertIn("Compare rules", book.sheetnames)
                self.assertIn("Rule settings", book.sheetnames)
                sheet = book["Evidence"]
                self.assertEqual(sheet["AA3"].value, "Few repeated markers")
                self.assertEqual(sheet["AB3"].value, "Review only")
                self.assertIn(sheet["AB4"].value, ("Yes", "No"))
                self.assertEqual(sheet["AE3"].value, "Count source")
                self.assertEqual(sheet["AD3"].value, "Fraction observed")
                self.assertEqual(page.locator("#signalLinks button").count(), 3)
                page.select_option("#filter", "reviewOnly")
                self.assertTrue(page.evaluate("visible.every(r=>r.reviewOnly)"))
                with page.expect_download() as save_tsv:
                    page.click("#tsv")
                out = self.root / "evidence.tsv"
                save_tsv.value.save_as(out)
                cells = [s.split("\t") for s in out.read_text().splitlines()]
                self.assertIn("review_only", cells[0])
                self.assertTrue(all(len(row) == len(cells[0]) for row in cells))
                self.assertEqual(len(cells), 1 + page.evaluate("result.rows.length"))
            finally:
                book.close()
            page.select_option("#sample", "1")
            self.assertIn("No matching names", page.inner_text("#matrixCount"))
            browser.close()
