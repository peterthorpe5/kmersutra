"""Test the offline coordinate browser independently of matching and species calling."""

from __future__ import annotations

import gzip
import hashlib
import os
import sys
import tempfile
import unittest
import xml.etree.ElementTree as element_tree
from pathlib import Path
from unittest.mock import patch

from kmersutra import explorer as ex
from kmersutra import explorer_evidence as positions
from kmersutra.cli import screen_reads_for_clade_kmers as screen
from tests import test_rescore as fixture
from tests.test_explorer import HIT, HITS, payload

LABEL = ("A", "Group top", "G")
MANIFEST = "species_name\tclade\tassembly_id\tgenome_fasta\tsample_id\n"
ROW = "Group top\tG\tDisplay\tassembly.fna\tA\n"
HEADER = HITS.rstrip("\n") + "\tmatched_kmer\tquery_kmer\n"
OBSERVED = (
    HIT
    + "0\t3\t0\tAAA\tAAA\n"
    + HIT.replace("private", "second")
    + "4\t3\t0\tAAC\tGTT\n"
    + HIT
    + "1\t3\t0\tAAA\tAAA\n"
    + HIT.replace("private", "third")
    + "1\t4\t1\tATAT\tATAC\n"
)
EVIDENCE = fixture.HEADER + "A\tGroup top\tG\t4\t3\t2\t2\t4\t3\t1\n"


class CoordinateTests(unittest.TestCase):
    """Use artificial records with known repeats, reversed and palindromic words."""

    def setUp(self) -> None:
        """Isolate a reference, positive sequences and a non-contiguous hit table."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.assembly = self.folder / "assembly.fna"
        self.assembly.write_text(">rev\nGTTATAT\n>many\nAAAA\n>empty\nNNN\n")
        self.mapping = self.folder / "references.tsv"
        self.mapping.write_text(MANIFEST + ROW)
        self.reads = self.folder / "reads.fasta"
        self.reads.write_text(">third\nNATAC\n>unused\nAA\n>private\nAAAAGG\n>second\nNNNNGTT\n")
        self.evidence = self.folder / "evidence.tsv"
        self.evidence.write_text(EVIDENCE)
        self.hits = self.folder / "observed.tsv"
        self.hits.write_text(HEADER + OBSERVED)
        self.page = self.folder / "viewer.html"

    def render(self, **kwargs) -> dict:
        """Build the offline page using the local fixture.

        Args:
            **kwargs: Named explorer options for this test.

        Returns:
            First panel row with enriched evidence.
        """
        ex.build(evidence=self.evidence, output=self.page, read_hits=self.hits, **kwargs)
        return payload(path=self.page)["samples"][0]["rows"][0]

    def test_overlap_reference_and_spill(self) -> None:
        """Merge overlapping hits once, count all IDs even for restricted previews."""
        with patch.object(positions, "MAX_IDS", 1):
            row = self.render(
                references=self.mapping,
                reads=self.reads,
                read_format="fasta",
                read_ids=["private"],
                max_spans=1,
                include_bases=True,
            )
        self.assertEqual(row["distribution"], [[1, 2], [2, 1]])
        self.assertEqual(row["sizes"], [[3, 3, 0], [4, 0, 1]])
        self.assertEqual(row["markers"], [[3, 2, 0], [3, 1, 0], [4, 0, 1]])
        self.assertEqual(
            row["tracks"],
            [dict(id="Sequence 1", total=2, end=4, length=6, bases="AAAAGG", spans=[[0, 3, 0, 1]])],
        )
        a = row["assemblies"][0]
        self.assertEqual((a["length"], a["covered"], a["unique"]), (14, 11, 7))
        self.assertEqual((a["single"], a["multi"], a["unplaced"], a["placements"]), (2, 1, 0, 4))
        self.assertEqual(a["contigs"][0]["spans"], [[0, 3, 2, "−", 1], [3, 4, 3, "±", 1]])
        self.assertEqual(a["contigs"][1]["spans"], [[0, 3, 1, "+", 2], [1, 3, 1, "+", 2]])
        self.assertEqual(a["contigs"][2]["covered"], 0)
        self.assertEqual(a["sha256"], hashlib.sha256(self.assembly.read_bytes()).hexdigest())
        self.assertNotIn("private", self.page.read_text())

    def test_another_assembly_and_fastq(self) -> None:
        """Keep assemblies separate, never infer sequence length from the last hit."""
        other = self.folder / "alt.fna.gz"
        other.write_bytes(gzip.compress(b">short\nAAA\n"))
        self.mapping.write_text(
            MANIFEST + ROW + ROW.replace("Display", "Another").replace("assembly.fna", other.name)
        )
        self.reads.write_text("@second\nNNNNGTTNN\n+\nIIIIIIIII\n")
        row = self.render(
            references=self.mapping, reads=self.reads, read_ids=["second"], include_ids=True
        )
        self.assertEqual(row["assemblies"][1]["unplaced"], 2)
        self.assertEqual(row["assemblies"][1]["unique"], 3)
        self.assertEqual(row["tracks"][0]["length"], 9)
        self.assertNotIn("bases", row["tracks"][0])
        self.assertEqual(row["tracks"][0]["id"], "second")
        self.assertEqual(row["distribution"], [[1, 2], [2, 1]])

    def test_bad_query_selection(self) -> None:
        """Reject empty selections, ambiguous IDs, missing queries and incorrect sequences."""
        for value in (
            ">private\nA\n",
            ">private\nCCCC\n",
            ">wrong\nAAAA\n",
            ">private\nAAAA\n" * 2,
        ):
            self.reads.write_text(value)
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.render(reads=self.reads, read_format="fasta", read_ids=["private"])
        with self.assertRaisesRegex(ValueError, "no retained"):
            self.render(read_ids=["unknown"])
        self.reads.write_text(">private\nAAAA\n")
        with patch.object(positions, "MAX_BASES", 1), self.assertRaisesRegex(ValueError, "million"):
            self.render(
                reads=self.reads, read_format="fasta", read_ids=["private"], include_bases=True
            )
        self.assertFalse(self.page.exists())

    def test_reference_rejections(self) -> None:
        """Refuse stale labels, ambiguous manifest rows and unsafe assembly dimensions."""
        for change in (
            ROW + ROW,
            ROW.replace("top", "bad"),
            ROW.replace("Display", " "),
            ROW.replace(".fna", ".wrong"),
            ROW.replace("\tA\n", "\tB\n"),
        ):
            self.mapping.write_text(MANIFEST + change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.render(references=self.mapping)
        self.mapping.write_text(MANIFEST + ROW)
        with patch.object(positions.rescore, "LIMIT", 1), self.assertRaises(ValueError):
            positions.reference_plan(path=self.mapping, facts={LABEL: {}})
        for setting in ("MAX_PLACEMENTS", "MAX_MARKERS", "MAX_CONTIGS"):
            with (
                patch.object(positions, setting, 1),
                self.subTest(setting=setting),
                self.assertRaises(ValueError),
            ):
                self.render(references=self.mapping)
        for contents in ("", ">a\nACGT\n>a\nA\n", ">empty\n>next\nA\n"):
            self.assembly.write_text(contents)
            with self.subTest(contents=contents), self.assertRaises(ValueError):
                self.render(references=self.mapping)
        self.assertFalse(self.page.exists())

    def test_invalid_hits_and_lengths(self) -> None:
        """Check identifiers, words, lengths and mismatches before publishing."""
        for value in (
            OBSERVED.replace("AAC\tGTT", "NNN\tGTT"),
            OBSERVED.replace("AAC\tGTT", "AAA\tAAA"),
            OBSERVED.replace("AAC\tGTT", "AACC\tGTT"),
            OBSERVED.replace("ATAT\tATAC", "ATAT\tCCCC"),
            OBSERVED.replace("second", "private"),
            OBSERVED.replace("ATAT\tATAC", "ATAT\tATAT"),
            OBSERVED.replace("1\t4\t1", "1\t4\t0"),
        ):
            self.hits.write_text(HEADER + value)
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.render(references=self.mapping)
        self.hits.write_text(
            HEADER.rstrip("\n")
            + "\tquery_length\n"
            + "".join(f"{line}\t{8 + i}\n" for i, line in enumerate(OBSERVED.splitlines()))
        )
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            self.render()
        with self.assertRaises(ValueError):
            list(positions.observations(path=None, native=None))
        self.assertFalse(self.page.exists())

    def test_incompatible_sources(self) -> None:
        """Validate option dependencies and size limits before input processing."""
        for options in (
            {"references": self.mapping},
            {"read_hits": self.hits, "native_hits": []},
            {"include_bases": True},
            {"read_hits": self.hits, "max_spans": 0},
            {"read_hits": self.hits, "max_reads": 1001},
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                ex.build(evidence=self.evidence, output=self.page, **options)
        self.evidence.write_text(EVIDENCE + EVIDENCE.splitlines()[1].replace("A\t", "B\t") + "\n")
        with self.assertRaisesRegex(ValueError, "one sample"):
            self.render(reads=self.reads)
        self.assertFalse(self.page.exists())

    def test_default_screen_and_opt_out(self) -> None:
        """Generate tracks by default, keep original evidence identical in all display modes."""
        panel = self.folder / "panel.tsv"
        panel.write_text(
            "kmer\tk\tpanel_type\tspecies_name\tclade\tsource_genomes\tsource_contigs\t"
            "example_position\nAAA\t3\tspecies_unique\tGroup top\tG\tx\ty\t0\n"
        )
        args = [
            "screen",
            "--panel",
            str(panel),
            "--input",
            str(self.reads),
            "--sample_id",
            "A",
            "--input_format",
            "fasta",
            "--out_dir",
        ]
        for name, flags in (
            ("default", []),
            ("off", ["--no-explorer"]),
            ("summary", ["--no_read_level_hits"]),
            (
                "mapping",
                ["--explorer-references", str(self.mapping), "--explorer-bases", "--explorer-ids"],
            ),
        ):
            with patch.object(sys, "argv", [*args, str(self.folder / name), *flags]):
                screen.main()
            report = self.folder / name / "evidence_explorer.html"
            if name == "off":
                self.assertFalse(report.exists())
            else:
                data = payload(path=report)
                row = data["samples"][0]["rows"][0]
                self.assertEqual(data["audit"]["tracks"], name != "summary")
                if name == "default":
                    self.assertEqual(row["tracks"][0]["length"], 6)
                    self.assertNotIn("bases", row["tracks"][0])
                    self.assertNotIn("private", report.read_text())
                if name == "mapping":
                    self.assertEqual(row["tracks"][0]["bases"], "AAAAGG")
                    self.assertEqual(row["tracks"][0]["id"], "private")
                    self.assertEqual(row["assemblies"][0]["covered"], 4)
            for original in ("sample_species_kmer_evidence.tsv", "species_detection_calls.tsv"):
                self.assertEqual(
                    (self.folder / name / original).read_bytes(),
                    (self.folder / "default" / original).read_bytes(),
                )
        with (
            patch.object(
                sys, "argv", [*args, str(self.folder / "bad"), "--no-explorer", "--explorer-bases"]
            ),
            self.assertRaises(ValueError),
        ):
            screen.main()
        with (
            patch.object(ex, "MAX_ROWS", 0),
            patch.object(sys, "argv", [*args, str(self.folder / "limit")]),
        ):
            screen.main()
        with patch.object(
            sys, "argv", [*args, str(self.folder / "zero"), "--min_unique_kmers", "0"]
        ):
            screen.main()
        for subdir in ("limit", "zero"):
            self.assertFalse((self.folder / subdir / "evidence_explorer.html").exists())
            self.assertTrue((self.folder / subdir / "species_detection_calls.tsv").exists())

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional offline Chromium check")
    def test_interactive_coordinates_and_exports(self) -> None:
        """Check keyboard navigation, cross-links, zoom, print pages and actual Excel data."""
        from openpyxl import load_workbook
        from playwright.sync_api import sync_playwright

        self.mapping.write_text(MANIFEST + ROW.replace("Display", "=1+1"))
        self.render(
            references=self.mapping, reads=self.reads, read_format="fasta", include_bases=True
        )
        errors, requests = [], []
        with patch.dict(os.environ, TMPDIR=str(self.folder.resolve())), sync_playwright() as engine:
            browser = engine.chromium.launch(
                executable_path=os.environ["KMERSUTRA_CHROMIUM"],
                downloads_path=self.folder.resolve() / "downloads",
            )
            page = browser.new_page(offline=True)
            page.set_default_timeout(5000)
            page.on("pageerror", lambda error: errors.append(error))
            page.on("request", lambda request: requests.append(request.url))
            page.goto(self.page.as_uri())
            self.assertTrue(page.is_visible("#lanes"))
            page.locator('#lanes [data-index="1"]').press("Enter")
            self.assertEqual(page.input_value("#readChoice"), "1")
            page.click("[data-act=laneScale]")
            self.assertIn("100%", page.inner_text("#lanes"))
            page.select_option("#readChoice", "0")
            page.click("[data-browser=genome]")
            self.assertEqual(page.locator("#circle svg").count(), 1)
            page.locator('#circle g[data-index="2"]').press("Enter")
            self.assertIn("No marker", page.inner_text("#coordinates"))
            page.select_option("#contigChoice", "1")
            for action in ("ringSvg", "linearSvg"):
                with page.expect_download() as graphic:
                    page.click(f"[data-act={action}]")
                svg = element_tree.parse(graphic.value.path())
                self.assertTrue(svg.getroot().tag.endswith("svg"))
                self.assertIn("KmerSutra", "".join(svg.getroot().itertext()))
            page.click("[data-act=zoomIn]")
            self.assertTrue(page.is_enabled("#pan"))
            page.locator("#pan").press("End")
            page.click("[data-act=resetZoom]")
            page.click("[data-act=cross]")
            self.assertEqual(page.locator("mark").first.inner_text(), "AAA")
            self.assertTrue(page.is_visible("#violin"))
            page.select_option("#readChoice", "2")
            self.assertIn("1 mismatch", page.inner_text("#coordinates"))
            page.click("[data-act=cross]")
            self.assertIn("4–7 bp", page.inner_text("#coordinates"))
            page.locator("#r_min_mixed_species_fraction").press("Home")
            with page.expect_download() as download:
                page.click("#excel")
            excel = self.folder / "book.xlsx"
            download.value.save_as(excel)
            book = load_workbook(excel)
            references = [row[1] for row in book["Summary"].rows if row[0].value == "Reference"]
            self.assertEqual(len(references), 1)
            self.assertEqual(references[0].value, "=1+1")
            self.assertEqual(references[0].data_type, "s")
            self.assertEqual(book["Evidence"]["E4"].value, 3)
            self.assertEqual(book["Evidence"].freeze_panes, "A4")
            self.assertEqual(book["Markers"]["D6"].value, 1)
            self.assertEqual(book["Positions"].max_row, 7)
            self.assertEqual(book["Read preview"].max_row, 7)
            self.assertEqual(book["Hit distribution"]["D4"].value, 2)
            rules = {row[0].value: row[2].value for row in list(book["Rules"].rows)[3:]}
            self.assertEqual(rules["min_mixed_species_fraction"], 0)
            book.close()
            page.evaluate("window.print=()=>{}")
            page.click("#pdf")
            self.assertEqual(page.locator("#printout article").count(), 3)
            self.assertNotIn("AAAAGG", page.locator("#printout").text_content())
            self.assertTrue(page.pdf(prefer_css_page_size=True).startswith(b"%PDF"))
            page.set_viewport_size({"width": 390, "height": 800})
            for mode in ("read", "genome"):
                page.click(f"[data-browser={mode}]")
                self.assertTrue(page.evaluate("document.body.scrollWidth <= innerWidth"))
            browser.close()
        self.assertEqual(errors, [])
        self.assertEqual(requests, [self.page.as_uri()])
