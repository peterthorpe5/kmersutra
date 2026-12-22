"""Validate offline evidence integrity, native reporting parity and optional position tracks."""

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from kmersutra import explorer as ex
from kmersutra import rescore, review
from kmersutra.cli import explore, screen_reads_for_clade_kmers
from tests import test_rescore as fixtures


BY_K = (
    "sample_id\tpanel_type\tlabel\tclade\tk\tn_hits\tn_unique_kmers\t"
    "n_positive_sequences\tn_exact_hits\tn_fuzzy_hits\n"
)
HITS = "sample_id\tsequence_id\tpanel_type\tspecies_name\tclade\tquery_position\tk\tmismatches\n"
ONE = "A\tGroup top\tG\t3\t2\t1\t2\t51\t2\t1\n"
HIT = "A\tprivate\tspecies_unique\tGroup top\tG\t"
SPLIT = "A\tspecies_unique\tGroup top\tG\t21\t2\t1\t1\t2\t0\n"
LONG = "A\tspecies_unique\tGroup top\tG\t51\t1\t1\t1\t0\t1\n"


def payload(*, path: Path) -> dict:
    """Read the JSON embedded in a generated report.

    Args:
        path: Local report from a test.

    Returns:
        Decoded report data.
    """
    return json.loads(path.read_text(encoding="utf-8").split('id="data">')[1].split("</script>")[0])


class ExplorerTests(unittest.TestCase):
    """Check read-only replay and error handling on small, deterministic fixtures."""

    def setUp(self) -> None:
        """Use a private result directory and the existing four-label replay fixture."""
        self.fixture = fixtures.ReplayTests()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.root = self.fixture.root
        self.input = self.fixture.input
        self.page = self.root / "result.html"
        self.lengths = self.root / "support.tsv"
        self.hits = self.root / "hits.tsv"
        self.truth = self.root / "truth.tsv"
        self.truth.write_text("sample_id\tspecies_name\nA\tGroup top\n", encoding="utf-8")

    def test_pcr_comparison_does_not_change_calls(self) -> None:
        """Ignore an unknown in the denominator without manufacturing a negative."""
        header = "sample_id\tpcr_status\tpcr_species_canonical\tinclude_in_primary_comparison\n"
        row = "A\tpositive\tGroup top; Missing species\ttrue\n"
        unknown = "B\tunknown\t\tfalse\n"
        pcr = self.root / "pcr.tsv"
        pcr.write_text(header + row + unknown)
        self.assertEqual(
            ex.pcr_comparison(path=pcr, samples={"A", "B"}),
            {"A": ["Group top", "Missing species"], "B": None},
        )
        for bad in (
            row,
            header + row * 2,
            header + unknown,
            header + row.replace("true", "false"),
            header + row.replace("Missing species", "Group top"),
            header + row + "B\tunknown\n",
            header + row.replace("positive", "negative"),
            header + row.replace("top;", "top;;"),
        ):
            pcr.write_text(bad)
            with self.assertRaises(ValueError):
                ex.pcr_comparison(path=pcr, samples={"A"})
        pcr.write_text(header + row)
        ex.build(evidence=self.input, output=self.page)
        snapshot = payload(path=self.page)
        other = self.root / "tested.html"
        explore.main(
            argv=["--pcr", str(pcr), "--evidence", str(self.input), "--output", str(other)]
        )
        compared = payload(path=other)
        self.assertEqual(snapshot["samples"], compared["samples"])
        self.assertEqual(compared["views"]["pcr"]["A"], ["Group top", "Missing species"])
        self.assertEqual(
            compared["audit"]["sha256"]["pcr"], hashlib.sha256(pcr.read_bytes()).hexdigest()
        )
        with self.assertRaises(ValueError):
            ex.build(evidence=self.input, output=self.root / "x.html", pcr=pcr, truth=self.truth)

    def test_cli_gzip_truth_zero_and_escaping(self) -> None:
        """Retain zeros and hostile names as inert text with unchanged input bytes."""
        source = self.root / "sample.tsv.gz"
        name = "</script><b>untrusted</b>"
        source.write_bytes(
            gzip.compress((fixtures.HEADER + fixtures.BODY.replace("Novel none", name)).encode())
        )
        before = source.read_bytes()
        explore.main(
            argv=[
                "--evidence",
                str(source),
                "--truth",
                str(self.truth),
                "--title",
                name,
                "--output",
                str(self.page),
            ]
        )
        data = payload(path=self.page)
        self.assertEqual(data["title"], name)
        self.assertNotIn(name, self.page.read_text())
        self.assertEqual(data["samples"][0]["expected"], ["Group top"])
        self.assertEqual(data["samples"][0]["rows"][-1]["baseline"][0], "not_detected")
        self.assertEqual(source.read_bytes(), before)
        self.assertEqual(data["audit"]["sha256"]["evidence"], hashlib.sha256(before).hexdigest())
        with self.assertRaises(SystemExit) as problem:
            explore.main(argv=["--evidence", str(source), "--output", str(self.page)])
        self.assertNotEqual(problem.exception.code, 0)
        self.assertEqual(data, payload(path=self.page))

    def test_empty_lengths_and_zero_panel(self) -> None:
        """A header with no observations is valid for optional files on a clean panel."""
        self.input.write_text(fixtures.HEADER + "A\tNo signal\tG\t0\t0\t0\t0\t0\t0\t0\n")
        self.lengths.write_text(BY_K)
        self.hits.write_text(HITS)
        ex.build(evidence=self.input, output=self.page, by_k=self.lengths, read_hits=self.hits)
        self.assertEqual(payload(path=self.page)["samples"][0]["rows"][0]["tracks"], [])

    def test_tracks_and_optional_identifiers(self) -> None:
        """Bound the preview, discard raw IDs by default and retain true interval endpoints."""
        self.input.write_text(fixtures.HEADER + ONE)
        self.lengths.write_text(
            BY_K + SPLIT + LONG + SPLIT.replace("species_unique", "clade_shared")
        )
        hits = HITS + HIT + "10\t21\t0\n" + HIT + "15\t21\t0\n" + HIT + "32\t51\t1\n"
        self.hits.write_text(hits + HIT.replace("species_unique", "other") + "100\t18\t0\n")
        with patch.object(ex, "MAX_SPANS", 1):
            ex.build(evidence=self.input, output=self.page, read_hits=self.hits, by_k=self.lengths)
        row = payload(path=self.page)["samples"][0]["rows"][0]
        self.assertEqual(
            row["tracks"], [dict(id="Sequence 1", end=83, total=3, spans=[[10, 21, 0]])]
        )
        self.assertEqual(row["lengths"], [[21, 1, 1, 2, 2, 0], [51, 1, 1, 1, 0, 1]])
        self.assertNotIn("private", self.page.read_text())
        zipped = self.root / "hits.tsv.gz"
        zipped.write_bytes(gzip.compress(hits.replace("private", "second", 2).encode()))
        out = self.root / "identified.html"
        with patch.object(ex, "MAX_READS", 1):
            ex.build(evidence=self.input, output=out, read_hits=zipped, include_ids=True)
        self.assertEqual(payload(path=out)["samples"][0]["rows"][0]["tracks"][0]["id"], "second")

    def test_reject_optional_table_mismatches(self) -> None:
        """Reject clashing labels, duplicated k, invalid intervals and inconsistent totals."""
        self.input.write_text(fixtures.HEADER + ONE)
        for value in (SPLIT + SPLIT, SPLIT, "", SPLIT.replace("top", "absent")):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.lengths.write_text(BY_K + value)
                ex.build(evidence=self.input, output=self.page, by_k=self.lengths)
        self.lengths.write_text(BY_K + SPLIT + LONG)
        for value in (
            "",
            HITS,
            HITS + "A\n",
            HITS + HIT + "-1\t21\t0\n",
            HITS + (HIT + "0\t21\t0\n") * 2 + HIT + "30\t21\t1\n",
            HITS + (HIT + "0\t51\t0\n") * 2 + HIT + "30\t21\t1\n",
            HITS + "".join(HIT + f"0\t{k}\t0\n" for k in range(1, 7)),
        ):
            self.hits.write_text(value)
            with self.subTest(value=value), self.assertRaises(ValueError):
                ex.build(
                    evidence=self.input, output=self.page, read_hits=self.hits, by_k=self.lengths
                )
        self.assertFalse(self.page.exists())

    def test_limits_and_file_changes(self) -> None:
        """Fail explicitly on out-of-range settings, huge values, edited input and write races."""
        for settings in (
            {"bad": 2},
            {"min_total_hits": -1},
            {rescore.GENUS: 1.1},
            {"dominant_species_min_ratio": float("nan")},
            {"consolidate": "no"},
        ):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                ex.build(evidence=self.input, output=self.page, settings=settings)
        with self.assertRaises(ValueError):
            ex.build(evidence=self.input, output=self.page, include_ids=True)
        with patch.object(ex, "MAX_ROWS", 1), self.assertRaises(ValueError):
            ex.build(evidence=self.input, output=self.page)
        with patch.object(rescore, "_hash", side_effect=["a", "b"]), self.assertRaises(ValueError):
            ex.build(evidence=self.input, output=self.page)
        with patch.object(rescore, "LIMIT", 5):
            for path in (self.lengths, self.input):
                path.write_text(fixtures.HEADER + ONE)
            with self.assertRaises(ValueError):
                ex._by_k(path=self.lengths, facts={})
            with self.assertRaises(ValueError):
                ex.build(evidence=self.input, output=self.page)
        with patch.object(rescore, "LIMIT", 500), self.assertRaises(ValueError):
            ex.build(evidence=self.input, output=self.page)
        for values in (
            "9007199254740992\t1\t1\t1\t51\t9007199254740992\t0",
            "9007199254740992\t9007199254740992\t1\t1\t51\t9007199254740992\t0",
        ):
            self.input.write_text(fixtures.HEADER + f"A\tLarge\tG\t{values}\n")
            with self.assertRaises(ValueError):
                ex.build(evidence=self.input, output=self.page)
        self.input.write_text(fixtures.HEADER + ONE)
        with (
            patch.object(ex.os, "link", side_effect=FileExistsError),
            self.assertRaises(FileExistsError),
        ):
            ex.build(evidence=self.input, output=self.page)
        self.assertFalse(self.page.exists())

    def test_v7(self) -> None:
        """Check archived controls before the optional reference labels reach the UI."""
        members = self.fixture.archive()
        source = self.fixture.pack(members=members)
        ex.build(evidence=source, output=self.page)
        block = payload(path=self.page)["samples"][0]
        self.assertEqual(set(block["expected"]), {"Group top", "Other small", "Novel none"})
        with self.assertRaises(ValueError):
            ex.build(evidence=source, truth=self.truth, output=self.root / "other.html")
        with self.assertRaises(ValueError):
            ex._source(path=self.fixture.pack(members=members, repeat=True))

    def test_paper_archives(self) -> None:
        """Preserve multi-clade report rows and reject corrupt, incomplete and ambiguous inputs."""
        evidence = fixtures.HEADER + fixtures.BODY + "A\tGroup top\tG2\t3\t2\t1\t2\t51\t3\t0\n"
        group = rescore._evidence(data=evidence.encode(), split_clades=True)["A"]
        with self.assertRaises(ValueError):
            rescore._evidence(data=evidence.encode())
        with self.assertRaises(ValueError):
            rescore._evidence(data=evidence.replace("G2", "G").encode(), split_clades=True)
        _, calls = rescore.evaluate(
            sample=rescore.Sample(name="A", evidence=group), profile=review.profiles()[0]
        )
        path = self.root / "calls.tsv"
        rescore._write(dest=path, rows=calls)
        inventory = "label\tspecies\n" + "".join(f"{r['species_name']}\tSpecies A\n" for r in group)
        members = {
            "inventory.tsv": inventory.encode(),
            "A/evidence.tsv": evidence.encode(),
            "A/calls.tsv": path.read_bytes(),
            "A/support.tsv": b"test",
        }
        for problem in (
            "",
            "study",
            "label",
            "name",
            "sample",
            "wrong",
            "decision",
            "inventory",
            "checksum",
        ):
            data = members.copy()
            if problem == "label":
                data["inventory.tsv"] += b"Group top\tSpecies B\n"
            if problem == "wrong":
                data["inventory.tsv"] = b"label\tspecies\nunknown\tA\n"
            if problem == "decision":
                data["A/calls.tsv"] = data["A/calls.tsv"].replace(b"not_detected", b"present")
            if problem == "name":
                data = {k.replace("A/", "../"): v for k, v in data.items()}
            manifest = {
                "study": {"study": "other", "wrong": "zymo-expanded"}.get(problem, "zymo-labels"),
                "runs": [{"sample": {"name": "..", "sample": "other"}.get(problem, "A")}],
                "members": {k: hashlib.sha256(v).hexdigest() for k, v in data.items()},
            }
            data["manifest.json"] = json.dumps(manifest).encode()
            if problem == "inventory":
                data["extra"] = b"changed"
            if problem == "checksum":
                data["A/support.tsv"] = b"changed"
            archive = self.fixture.pack(members=data)
            if not problem:
                ex.build(evidence=archive, output=self.page)
                rows = payload(path=self.page)["samples"][0]["rows"]
                self.assertEqual(len(rows), 5)
                self.assertEqual({r["species"] for r in rows}, {"Species A"})
            else:
                with self.subTest(problem=problem), self.assertRaises(ValueError):
                    ex._source(path=archive)

    def test_screen_flags(self) -> None:
        """Exercise integrated defaults, custom thresholds, full tracks and conflicting flags."""
        panel = self.root / "panel.tsv"
        panel.write_text(
            "kmer\tk\tpanel_type\tspecies_name\tclade\tsource_genomes\tsource_contigs\t"
            "example_position\nAAAAA\t5\tspecies_unique\tArtificial alpha\tG\tx\ty\t0\n"
        )
        reads = self.root / "artificial.fasta"
        reads.write_text(">artificial_one\nCCAAAAAG\n>artificial_two\nTTAAAAAG\n")
        for mode, extras in (
            (
                "tracks",
                ["--consolidate_species_calls", "--background_candidate_taxa", "Artificial alpha"],
            ),
            ("summary", ["--no_read_level_hits"]),
        ):
            directory = self.root / mode
            args = [
                "kmersutra-screen",
                "--input",
                str(reads),
                "--panel",
                str(panel),
                "--sample_id",
                "A",
                "--input_format",
                "fasta",
                "--out_dir",
                str(directory),
                "--explorer",
                mode,
                "--min_unique_kmers",
                "1",
                *extras,
            ]
            with patch.object(sys, "argv", args):
                screen_reads_for_clade_kmers.main()
                with self.assertRaises(FileExistsError):
                    screen_reads_for_clade_kmers.main()
            data = payload(path=directory / "evidence_explorer.html")
            row = data["samples"][0]["rows"][0]
            self.assertEqual(data["audit"]["kind"], "screen")
            self.assertEqual(len(row["tracks"]), 2 if mode == "tracks" else 0)
            self.assertEqual(
                row["baseline"][0],
                "background_candidate_signal" if mode == "tracks" else "present_high_confidence",
            )
            with self.assertRaisesRegex(ValueError, "disagrees"):
                ex.build(
                    evidence=directory / rescore.EVIDENCE,
                    output=self.page,
                    screen_calls=directory / rescore.CALLS,
                )
        with (
            patch.object(sys, "argv", args + ["--explorer", "tracks"]),
            self.assertRaises(ValueError),
        ):
            screen_reads_for_clade_kmers.main()

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional offline Chromium check")
    def test_offline_interactions(self) -> None:
        """Exercise charts, saved settings, privacy, TSVs and the native grid without network."""
        from playwright.sync_api import sync_playwright

        self.input.write_text(fixtures.HEADER + fixtures.BODY + fixtures.BODY.replace("A\t", "B\t"))
        ex.build(evidence=self.input, output=self.page)
        errors, requests = [], []
        # Chromium can cancel a download if the driver stages it under a path containing '..'.
        with patch.dict(os.environ, TMPDIR=str(self.root.resolve())), sync_playwright() as engine:
            browser = engine.chromium.launch(
                executable_path=os.environ["KMERSUTRA_CHROMIUM"],
                downloads_path=self.root.resolve() / "downloads",
            )
            page = browser.new_page(offline=True)
            page.set_default_timeout(5000)
            page.on("pageerror", lambda error: errors.append(error))
            page.on("request", lambda req: requests.append(req.url))
            page.goto(self.page.as_uri())
            for name in ("Neighbour", "Below minimum", "Reported"):
                page.locator(f'#definitions [data-def="{name}"]').press("Enter")
                self.assertEqual(page.inner_text("#topic"), name)
                page.keyboard.press("Escape")
            page.locator("#r_min_mixed_species_fraction").press("Home")
            page.select_option("#filter", "changed")
            self.assertIn("1 of 4", page.inner_text("#rowCount"))
            page.click("#rows button")
            self.assertIn("Other small", page.inner_text("#identity"))
            page.click("[data-pane=reads]")
            self.assertIn("Positions unavailable", page.inner_text("#detail"))
            for view in ("map", "sweep", "compare", "organisms", "path", "rank"):
                page.click(f"[data-view={view}]")
                self.assertTrue(page.locator("#plot svg").is_visible())
            page.click("#export")
            for key in ("outRows", "outSettings", "outGrid", "outFigure"):
                with page.expect_download() as result:
                    page.click("#" + key)
                result.value.save_as(self.root / key)
            page.click("#close")
            page.click("#reset")
            page.set_input_files("#load", self.root / "outSettings")
            page.wait_for_function("document.getElementById('preset').value === 'conservative'")
            page.set_viewport_size({"width": 390, "height": 850})
            self.assertTrue(page.evaluate("document.body.scrollWidth <= innerWidth"))
            browser.close()
        self.assertEqual(errors, [])
        self.assertEqual(requests, [self.page.as_uri()])
        self.assertIn("<svg", (self.root / "outFigure").read_text())
        profile = rescore.scenarios(grid=self.root / "outGrid")[-1]
        self.assertEqual(profile["name"], "explorer")
        native = rescore.evaluate(
            sample=rescore.load_source(source=self.input)[0][0], profile=profile
        )[1]
        with (self.root / "outRows").open(encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        for key in ("call", "report_layer", "consolidation_reason"):
            self.assertEqual([r[key] for r in rows], [r[key] for r in native])

    @unittest.skipUnless(shutil.which("node"), "Node.js is used only for the browser parity test")
    def test_browser_rules_match_native_decisions(self) -> None:
        """Run the shipped engine against Python for thresholds, clades, ties and mixed calls."""
        body = fixtures.BODY + (
            "A\tLeading type\tG\t400\t400\t20\t3\t151\t400\t0\n"
            "A\tBoundary row\tG\t28\t28\t10\t2\t101\t28\t0\n"
            "A\tGroup top\tG2\t5\t5\t2\t1\t77\t5\t0\n"
            "A\tOther equal\tG\t22\t22\t10\t2\t101\t22\t0\n"
            "A\tOther fuzzy\tG\t22\t22\t10\t2\t101\t0\t22\n"
            "A\tOther high\tG\t22\t22\t11\t2\t101\t22\t0\n"
            "A\tOther long\tG\t22\t22\t11\t2\t151\t22\t0\n"
        )
        self.input.write_text(fixtures.HEADER + body)
        ex.build(evidence=self.input, output=self.page, background={"Other small"})
        engine = re.search(r'<script id="engine">(.*?)</script>', self.page.read_text(), re.S)[1]
        data = payload(path=self.page)
        sample = ex._source(path=self.input)[0][0]
        options = [
            dict(ex.DEFAULTS, **d)
            for d in (
                *ex.PROFILES.values(),
                *[{rescore.GLOBAL: i / 100} for i in range(101)],
                *[{rescore.GENUS: i / 100, rescore.GLOBAL: 0} for i in (0, 5, 40, 50, 100)],
                *[{k: 501} for k in rescore.MINIMA],
                {"consolidate": False},
                {"demote_same_genus_neighbours": False},
                {"allow_mixed_species": False},
                {"allow_mixed_species": False, "max_conflict_ratio": 1},
                {"min_confidence_score": 1},
                {"min_confidence_score": 0.9333},
                {"flag_dominance": True, rescore.GLOBAL: 0},
                {"flag_dominance": True, rescore.GLOBAL: 0, rescore.GENUS: 0.8},
                {"dominant_species_min_ratio": 10},
                {"dominant_species_min_margin": 500},
                {"min_mixed_species_fraction": 1e-7},
            )
        ]
        js = (
            engine
            + """
const fs = require("node:fs");
const {sample, profiles, checks} = JSON.parse(fs.readFileSync(0, "utf8"));
const answers = profiles.map(p => replay(initial(sample.rows,p,checks),p).rows.map(r =>
    [r.call,r.layer,r.reason, r.raw, r.primary?.name || ""]));
process.stdout.write(JSON.stringify(answers));
"""
        )
        actual = json.loads(
            subprocess.run(
                ["node", "-e", js],
                check=True,
                capture_output=True,
                input=json.dumps(
                    dict(sample=data["samples"][0], profiles=options, checks=review.CHECKS)
                ),
                text=True,
                timeout=30,
            ).stdout
        )
        self.assertEqual(len(options), len(actual))
        for profile, values in zip(options, actual, strict=True):
            with self.subTest(profile=profile):
                native = ex._sample(
                    block=sample,
                    profile=profile,
                    aliases={},
                    expected=None,
                    background={"Other small"},
                )
                self.assertEqual([r["baseline"] for r in native["rows"]], [r[:3] for r in values])
                if profile["consolidate"]:
                    args = {k: profile[k] for k in (*ex.PROFILES["legacy"], "allow_mixed_species")}
                    raw = ex.call_species_presence(evidence_records=sample.evidence, **args)
                    self.assertEqual([r["call"] for r in raw], [r[3] for r in values])
                    options_for_genus = {
                        k: profile[k]
                        for k in (
                            rescore.GENUS,
                            "demote_same_genus_neighbours",
                            "flag_dominance",
                            "dominant_species_min_ratio",
                            "dominant_species_min_margin",
                        )
                    }
                    calls = ex.consolidate_species_calls(
                        species_calls=raw,
                        background_candidate_taxa={"Other small"},
                        **options_for_genus,
                    )
                    self.assertEqual([r["primary_species"] for r in calls], [r[4] for r in values])
