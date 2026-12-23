"""Regression cases for label identity, denominator handling and the offline review."""

import csv
import hashlib
import os
import tempfile
import unittest
from pathlib import Path

from kmersutra import explorer
from kmersutra.lineage_interpretation import interpret_lineage_evidence
from kmersutra.panel_review import assess
from kmersutra.thresholds import call_species_presence
from tests.test_explorer import payload
from tests.test_rescore import BODY, HEADER


def row(*, name: str, count: int, total: int | None, clade: str = "K") -> dict:
    """Create a minimal exact evidence row without any truth information.

    Args:
        name: Original label.
        count: Number of observed distinct markers.
        total: Retained markers, or unknown.
        clade: Panel key component.

    Returns:
        Synthetic count record.
    """
    return dict(
        sample_id="s",
        species_name=name,
        clade=clade,
        n_unique_kmers=count,
        n_hits=count,
        n_exact_hits=count,
        n_fuzzy_hits=0,
        n_positive_sequences=min(count, 10),
        n_k_values_positive=min(3, count),
        best_k=101 if count else 0,
        panelMarkers=total,
    )


class TestReview(unittest.TestCase):
    """Guard against accidental pooling and sample-dependent artefacts."""

    def setUp(self):
        """Create one strong name and a fully observed small panel."""
        self.big = row(name="Large alpha", count=200, total=400)
        self.small = row(name="Small beta", count=20, total=20)

    def test_competition_and_lineage(self):
        """A repeated name supplies its maximum once, in either row order."""
        rows = [self.big, dict(self.big, clade="Other", n_unique_kmers=40), self.small]
        forward = call_species_presence(evidence_records=rows)
        self.assertEqual(forward, call_species_presence(evidence_records=rows[::-1])[::-1])
        for field in ("conflicting_unique_kmers", "reportable_conflicting_unique_kmers"):
            self.assertEqual([r[field] for r in forward], [20, 20, 200])
        options = dict(min_unique_kmer_ratio=0.25, min_unique_kmer_margin=0)
        self.assertEqual(
            call_species_presence(evidence_records=rows, **options),
            call_species_presence(evidence_records=rows[::-1], **options)[::-1],
        )
        summaries = interpret_lineage_evidence(species_calls=forward[:2], taxonomic_evidence=[])
        self.assertEqual(summaries[0]["lineage_call"], "species_detected")
        self.assertEqual(summaries[0]["n_reportable_rows"], 2)
        self.assertEqual(summaries[0]["n_reportable_species"], 1)
        self.assertEqual(summaries[0]["second_species"], "")
        weak = [dict(r, call="observed_below_threshold") for r in forward[:2]]
        (summary,) = interpret_lineage_evidence(species_calls=weak, taxonomic_evidence=[])
        self.assertEqual(summary["n_neighbour_species"], 1)
        self.assertEqual(summary["n_low_evidence_species"], 1)
        (summary,) = interpret_lineage_evidence(
            species_calls=weak[:1] + forward[1:],
            taxonomic_evidence=[],
            species_map={"Large alpha": "Demo alpha", "Small beta": "Demo alpha"},
        )
        self.assertEqual(summary["n_reportable_species"], 1)
        self.assertEqual(summary["n_reportable_labels"], 2)
        self.assertEqual(summary["n_neighbour_species"], 0)
        self.assertEqual(summary["report_name"], "Demo alpha")
        with self.assertRaises(ValueError):
            interpret_lineage_evidence(species_calls=forward, taxonomic_evidence=[], species_map={})

    def test_single_length_is_explicit(self):
        """Never relax length requirements based on a weak sample alone."""
        control = dict(self.big, n_k_values_positive=1, best_k=51)
        zero = row(name="Empty signal", count=0, total=5)
        self.assertEqual(assess(rows=[control, zero])["reported"], [])
        plan = assess(rows=[control, zero], single_length=51)
        self.assertTrue(plan["policy"].endswith("-single-k-51"))
        self.assertEqual(plan["reported"], ["Large alpha"])
        for length in (0, 51.0, False, 77):
            with self.assertRaises(ValueError):
                assess(rows=[control], single_length=length)
        with self.assertRaises(ValueError):
            assess(rows=[self.big], single_length=101)

    def test_inclusive_boundaries(self):
        """Check two independent inclusive routes and the absolute evidence minimum."""
        rows = [
            self.big,
            self.small,
            row(name="Tiny near", count=19, total=19),
            row(name="Zero none", count=0, total=None),
            row(name="Edge exact", count=20, total=80),
            row(name="Below edge", count=20, total=81),
            row(name="Count only", count=50, total=2000),
        ]
        result = assess(rows=rows)
        self.assertEqual(result["countFloor"], 50)
        self.assertEqual(
            result["reported"], ["Count only", "Edge exact", "Large alpha", "Small beta"]
        )
        self.assertEqual(
            [r["route"] for r in result["decisions"]],
            ["both", "breadth", "", "", "breadth", "", "count"],
        )
        self.assertEqual(result["decisions"][5]["needed"], 21)
        self.assertEqual(result["decisions"][2]["state"], "initial")
        self.assertEqual(result["decisions"][3]["state"], "no_match")
        self.assertEqual(
            assess(rows=rows, use_breadth=False)["reported"], ["Count only", "Large alpha"]
        )
        self.assertEqual(assess(rows=rows, fraction=0.07)["countFloor"], 14)
        self.assertEqual(assess(rows=rows[:2][::-1])["decisions"][::-1], result["decisions"][:2])

    def test_mask_and_mapped_identity(self):
        """No self-competition, gate inheritance or stacking clades into one count."""
        rows = [self.big, self.small, row(name="Small beta", count=21, total=300, clade="J")]
        mapping = {"Large alpha": "Demo one", "Small beta": "Demo one"}
        decision = assess(rows=rows, species_map=mapping)
        self.assertEqual(decision["reported"], ["Demo one"])
        self.assertEqual(decision["reportLabels"], 2)
        self.assertEqual(decision["reportRows"], 2)
        self.assertFalse(decision["warnings"])
        self.assertEqual(decision["decisions"][-1]["state"], "sample")
        self.assertEqual(
            assess(rows=rows, species_map=mapping, background={"Small_beta"})["reported"], []
        )
        masked = assess(rows=rows, background={"Large_alpha"})
        self.assertEqual(masked["countLeader"], 21)
        self.assertEqual(masked["decisions"][0]["state"], "background")
        self.assertEqual(rows[0]["species_name"], "Large alpha")

    def test_rival_below_sample_floor(self):
        """Let a stronger same-genus rival compete even if both global tests fail."""
        rows = [
            row(name="First top", count=1000, total=1000),
            row(name="Second larger", count=150, total=1500),
            row(name="Second smaller", count=60, total=60),
            row(name="First tiny", count=20, total=20),
        ]
        plan = assess(rows=rows)
        self.assertEqual(plan["warnings"], ["Second smaller"])
        self.assertEqual(plan["decisions"][2]["rivalCount"], 150)
        self.assertEqual(plan["decisions"][1]["state"], "sample")
        self.assertEqual(plan["decisions"][3]["state"], "genus")
        self.assertEqual(
            assess(rows=rows, check_all_rivals=False)["reported"], ["First top", "Second smaller"]
        )

    def test_missing_and_invalid(self):
        """Do not estimate missing counts or accept a broken inventory."""
        unknown = dict(self.small, panelMarkers=None)
        self.assertEqual(assess(rows=[unknown, self.big])["missing"], 1)
        self.assertEqual(assess(rows=[unknown])["decisions"], [])
        for options in (
            dict(rows=[]),
            dict(rows=[self.big, self.big]),
            dict(rows=[self.big], fraction=1.1),
            dict(rows=[self.big], species_map={}),
            dict(rows=[self.big], use_breadth=1),
            dict(rows=[dict(self.big, panelMarkers=199)]),
            dict(rows=[self.big, dict(self.small, sample_id="t")]),
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                assess(**options)
        self.assertEqual(assess(rows=[row(name="No hits", count=0, total=None)])["reported"], [])


class ReviewPage(unittest.TestCase):
    """Exercise the packaged report offline."""

    def setUp(self):
        """Bind denominators to a temporary evidence table."""
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name).resolve()
        source = root / "test.tsv"
        source.write_text(HEADER + BODY)
        counts = root / "counts.tsv"
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        counts.write_text(
            "sample_id\tspecies_name\tclade\tpanel_markers\tevidence_sha256\n"
            + "".join(
                f"A\t{name}\tG\t{n}\t{digest}\n"
                for name, n in (("Group top", 150), ("Group sibling", 200), ("Other small", 22))
            )
        )
        self.page = root / "report.html"
        explorer.build(evidence=source, panel_counts=counts, output=self.page)

    def test_json(self):
        """The new report is a separate, fixed decision series."""
        data = payload(path=self.page)
        review = data["views"]["panel"][0]
        self.assertEqual(review["reported"], ["Group top", "Other small"])
        self.assertEqual(review["warnings"], ["Group sibling"])
        self.assertEqual(data["samples"][0]["rows"][1]["baseline"][0], "neighbour_lineage_evidence")

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional offline Chromium check")
    def test_browser(self):
        """Exercise the panel link, live comparison and two separate exports."""
        from openpyxl import load_workbook
        from playwright.sync_api import sync_playwright

        with sync_playwright() as engine:
            browser = engine.chromium.launch(executable_path=os.environ["KMERSUTRA_CHROMIUM"])
            page = browser.new_page(offline=True)
            page.set_default_timeout(5500)
            errors = []
            page.on("pageerror", lambda error: errors.append(str(error)))
            page.goto(self.page.as_uri())
            page.click("#breadthOpen summary")
            self.assertIn("1 gained", page.inner_text("#breadthStatus"))
            self.assertIn("Other small", page.inner_text("#breadthTable"))
            page.click('[data-review-row="1"]')
            self.assertIn("Other small", page.inner_text("#inspector"))
            page.click('[data-view-rule="explore"]')
            self.assertIn("0 gained", page.inner_text("#breadthStatus"))
            with page.expect_download() as download:
                page.click("#breadthSave")
            with download.value.path().open() as stream:
                records = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual(len(records), 4)
            self.assertEqual(records[1]["route"], "breadth")
            self.assertEqual(records[2]["warning_only"], "1")
            with page.expect_download() as download:
                page.click("#excel")
            out = self.page.parent / "export.xlsx"
            download.value.save_as(out)
            book = load_workbook(out)
            self.assertEqual(book["Panel review"]["F5"].value, 1)
            self.assertEqual(book["Panel review"]["I6"].value, "warning")
            book.close()
            self.assertEqual(errors, [])
            browser.close()
