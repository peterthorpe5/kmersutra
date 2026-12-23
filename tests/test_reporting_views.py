"""Keep explanations, fixed Explorer views and exports consistent with native calls."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from kmersutra import explorer
from tests.test_explorer import payload
from tests.test_rescore import BODY, HEADER


class ReportingViewTests(unittest.TestCase):
    """Use invented labels to exercise the actual generated report."""

    def setUp(self) -> None:
        """Create a complete screen including a weak row and a second, empty sample."""
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name).resolve()
        self.evidence = self.root / "source.tsv"
        self.evidence.write_text(
            HEADER + BODY + "A\tGroup weak\tG\t2\t2\t1\t1\t51\t2\t0\n"
            "B\tOther zero\tG\t0\t0\t0\t0\t0\t0\t0\n",
            encoding="utf-8",
        )
        self.path = self.root / "review.html"
        explorer.build(evidence=self.evidence, output=self.path)

    @unittest.skipUnless(shutil.which("node"), "Node.js required")
    def test_profiles_and_explanations(self) -> None:
        """Check gates, disabled switches, strict equality and all three native profiles."""
        source = self.path.read_text(encoding="utf-8")
        parts = []
        for key in ("engine", "interpretationEngine"):
            match = re.search(r'<script id="' + key + r'">([\s\S]+?)</script>', source)
            self.assertIsNotNone(match)
            parts.append(match[1])
        script = "\n".join(parts) + """
const a = require("node:assert/strict");
const d = JSON.parse(require("fs").readFileSync(0,"utf8"));
const old = JSON.stringify(d);
const start = {...d.reference, consolidate:false, flag_dominance:true,
  min_unique_kmers:999, allow_mixed_species:false, min_unique_kmer_margin:2};
const fixed = reportingViews(start,d.profiles);
a.equal(fixed.mixed.min_unique_kmer_margin,2);
a.equal(fixed.conservative.consolidate,true);
a.equal(fixed.conservative.min_unique_kmers,20);
a.equal(fixed.mixed.allow_mixed_species,true);
a.equal(start.min_unique_kmers,999);
const modes = reportingViews(d.reference,d.profiles);
const views = Object.values(modes);
const rows = d.samples[0].rows;
const explain = (input,p) => {
  const result = replay(initial(input,p,d.checks),p);
  const best = result.rows.find(r=>r.n_unique_kmers===result.strongest && r.passed);
  return Object.fromEntries(result.rows.map(r=>[r.name,explainRow(
    r,best,result.floor,p,d.checks,{},String,n=>100*n+"%")]));
};
const [base,warn,explore] = views.map(v=>explain(rows,v));
a.equal(base["Group top"][0],"Reported");
a.equal(base["Group sibling"][0],"Genus dominance");
a.match(base["Group sibling"][1],/60 markers/);
a.match(base["Other small"][1],/at least 25/);
a.equal(warn["Group sibling"][0],"Reported with warning");
a.equal(warn["Other small"][0],"Sample minimum");
a.equal(explore["Other small"][0],"Reported");
a.equal(base["Novel none"][0],"No matches");
a.equal(base["Group weak"][0],"Initial minimum");
const earlier = views[0];
const custom = {...earlier,same_genus_reportable_min_fraction:0.5};
a.equal(explain(rows,custom)["Group sibling"][0],"Genus minimum");
custom.same_genus_reportable_min_fraction=0.4;
a.equal(explain(rows,custom)["Group sibling"][0],"Genus dominance");
custom.flag_dominance=true;
a.equal(explain(rows,custom)["Group sibling"][0],"Reported with warning");
const changed = rows.map(r=>({...r,background:true}));
a.equal(explain(changed,earlier)["Group top"][0],"Background list");
a.equal(explain(rows,{...earlier,allow_mixed_species:false})
  ["Group sibling"][0],"Conflicting evidence");
a.equal(JSON.stringify(d),old);
console.log(JSON.stringify(views.map(p=>replay(initial(rows,p,d.checks),p).rows
    .map(r=>[r.call,r.layer,r.reason]))));
"""
        run = subprocess.run(
            args=["node", "-e", script],
            text=True,
            input=json.dumps(payload(path=self.path)),
            capture_output=True,
            timeout=30,
        )
        self.assertEqual(run.returncode, 0, run.stderr)
        block = explorer._source(path=self.evidence)[0][0]
        for (floor, flag), answer in zip(
            [(0.25, False), (0.25, True), (0.01, True)], json.loads(run.stdout), strict=True
        ):
            native = explorer._sample(
                block=block,
                profile=dict(
                    explorer.DEFAULTS, flag_dominance=flag, min_mixed_species_fraction=floor
                ),
                aliases={},
                expected=None,
                background=set(),
            )
            self.assertEqual(answer, [r["baseline"] for r in native["rows"]])

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional Chromium test")
    def test_switches_and_downloads(self) -> None:
        """Exercise keyboard controls, filters, settings, mobile layout and export columns."""
        from openpyxl import load_workbook
        from playwright.sync_api import sync_playwright

        with patch.dict(os.environ, TMPDIR=str(self.root)), sync_playwright() as driver:
            browser = driver.chromium.launch(executable_path=os.environ["KMERSUTRA_CHROMIUM"])
            page = browser.new_page(offline=True)
            errors = []
            page.on("pageerror", lambda error: errors.append(str(error)))
            page.set_default_timeout(6000)
            page.goto(self.path.as_uri())
            self.assertIn("Conservative", page.inner_text("#viewName"))
            page.click("#showHeld")
            self.assertEqual(page.locator("#rows tr").count(), 2)
            self.assertIn("Genus dominance", page.inner_text("#detail"))
            page.locator('[data-view-rule="mixed"]').press("Enter")
            self.assertIn("Reported with warning", page.inner_text("#detail"))
            self.assertEqual(page.locator("#rows tr").count(), 1)
            page.click('[data-view-rule="explore"]')
            self.assertTrue(page.is_disabled("#showHeld"))
            self.assertEqual(page.input_value("#n_min_mixed_species_fraction"), "1")
            page.fill("#n_min_mixed_species_fraction", "7")
            page.locator("#n_min_mixed_species_fraction").press("Tab")
            self.assertIn("Custom", page.inner_text("#viewName"))
            page.click('[data-view-rule="conservative"]')
            self.assertTrue(page.evaluate("same(reference,p)"))
            page.click('[data-view-rule="mixed"]')
            for key in ("tsv", "excel"):
                with page.expect_download() as download:
                    page.click("#" + key)
                download.value.save_as(self.root / ("export.tsv" if key == "tsv" else "excel.xlsx"))
            with (self.root / "export.tsv").open(encoding="utf-8") as handle:
                records = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual({r["reporting_view"] for r in records}, {"Mixed-sample review"})
            book = load_workbook(filename=self.root / "excel.xlsx", read_only=True)
            try:
                rows = list(book["Evidence"].values)[3:]
                self.assertEqual({r[-1] for r in rows}, {r["explanation"] for r in records})
            finally:
                book.close()
            page.select_option("#sample", value="1")
            self.assertTrue(page.is_disabled("#showHeld"))
            self.assertIn("0 reported", page.inner_text("#reportViews"))
            page.click("#reset")
            page.set_viewport_size({"width": 390, "height": 845})
            self.assertTrue(page.evaluate("document.body.scrollWidth <= innerWidth"))
            self.assertEqual(errors, [])
            browser.close()
