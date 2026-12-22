"""Exercise build-time provenance and optional, independent browser features."""

import gzip
import hashlib
import json
import os
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from kmersutra import explorer, rescore
from kmersutra import explorer_capture as cap
from kmersutra.cli import build_clade_kmer_panel as builder
from kmersutra.cli import screen_reads_for_clade_kmers as screener
from kmersutra.config import GenomeConfig
from tests.test_explorer import payload


class CaptureTests(unittest.TestCase):
    """Check the panel and run companions on deterministic artificial records."""

    def setUp(self) -> None:
        """Create a verified panel and a separate query with unused flanking bases."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.panel = self.root / "panel"
        self.build_args = [
            "build",
            "--genome_config",
            "examples/example_genome_config.tsv",
            "--k_values",
            "5",
            "7",
            "--panel_storage_format",
            "tsv",
            "--no_write_module_manifest",
            "--out_dir",
            str(self.panel),
        ]
        with patch.object(sys, "argv", self.build_args + ["--require-marker-loci"]):
            builder.main()
        self.archive = self.panel / cap.LOCI
        self.assertTrue(self.archive.is_file())
        self.reads = self.root / "queries.fna"
        seq = "".join(Path("examples/species_a.fna").read_text().splitlines()[1:])
        self.reads.write_text(">private_id\n" + seq + "NNNNNN\n")
        self.length = len(seq) + 6
        self.run_dir = self.root / "screen"
        self.hits = self.run_dir / "read_level_species_kmer_hits.tsv.gz"
        self.evidence = self.run_dir / rescore.EVIDENCE
        self.support = self.run_dir / cap.SUPPORT

    def screen(self, *, extra: list[str] | None = None) -> dict:
        """Run the command so that discovery is checked with the actual files.

        Args:
            extra: Optional named arguments.

        Returns:
            Embedded page data.
        """
        args = [
            "screen",
            "--panel",
            str(self.panel / "species_kmer_panel.tsv.gz"),
            "--input",
            str(self.reads),
            "--input_format",
            "fasta",
            "--sample_id",
            "sample",
            "--out_dir",
            str(self.run_dir),
            *(extra or []),
        ]
        with patch.object(sys, "argv", args):
            screener.main()
        return payload(path=self.run_dir / "evidence_explorer.html")

    def replay(self, *, name: str, include_hits: bool = True) -> dict:
        """Reopen saved information without providing a reference or query FASTA.

        Args:
            name: Unique report stem.
            include_hits: Whether to attach individual read intervals.

        Returns:
            Report decoded from the published file.
        """
        page = self.root / f"{name}.html"
        explorer.build(
            evidence=self.evidence,
            output=page,
            support=self.support,
            read_hits=self.hits if include_hits else None,
            panel_loci=self.archive,
        )
        return payload(path=page)

    def test_historical_settings_and_warning_replay(self) -> None:
        """Recover the opt-in choice and default older support files to hard demotion."""
        self.screen(extra=["--consolidate_species_calls", "--flag-dominance"])
        saved = self.replay(name="warning_recovered")
        self.assertEqual(saved["audit"]["kind"], "recovered")
        self.assertTrue(saved["reference"]["flag_dominance"])
        with zipfile.ZipFile(self.support) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        rules = json.loads(members["rules.json"])
        del rules["settings"]["flag_dominance"]
        members["rules.json"] = json.dumps(rules).encode()
        manifest = json.loads(members["manifest.json"])
        manifest["rules"] = hashlib.sha256(members["rules.json"]).hexdigest()
        manifest["version"] = "0.53.0rc5"
        members["manifest.json"] = json.dumps(manifest).encode()
        self.support = self.root / "legacy.zip"
        with zipfile.ZipFile(self.support, "x") as archive:
            for name, data in members.items():
                archive.writestr(name, data)
        old = self.replay(name="old_recovered")
        self.assertEqual(old["audit"]["kind"], "recovered")
        self.assertFalse(old["reference"]["flag_dominance"])

    def test_replay_unchanged_after_removing_inputs(self) -> None:
        """Verify recovered lengths, marker counts and checksums on a copied result."""
        initial = self.screen()
        row = initial["samples"][0]["rows"][0]
        a = row["assemblies"][0]
        self.assertEqual((a["id"], a["origin"]), ("ASM_ALPHA", "panel"))
        self.assertEqual(a["single"] + a["multi"], row["n_unique_kmers"])
        self.assertTrue(a["multi"])
        self.assertNotIn("private_id", json.dumps(initial))
        self.assertNotIn("_matched", json.dumps(initial))
        self.assertEqual(a["sha256"], rescore._hash(path=Path("examples/species_a.fna")))
        with zipfile.ZipFile(self.support) as z:
            self.assertNotIn(b"private_id", z.read("support.json"))
        self.reads.unlink()
        (self.panel / "species_kmer_panel.tsv.gz").unlink()
        fresh = self.replay(name="portable")["samples"][0]["rows"][0]
        self.assertEqual(fresh["assemblies"], row["assemblies"])
        self.assertEqual(fresh["tracks"], row["tracks"])
        self.assertEqual(fresh["tracks"][0]["length"], self.length)
        self.assertEqual(len(fresh["markers"][0][3]), 64)
        self.assertEqual(len(fresh["tracks"][0]["spans"][0]), 4)

    def test_spooled_source_order(self) -> None:
        """Keep each word once per source in insertion order, even across interleaved rows."""
        header = "panel_type\tk\tkmer\tclade\tspecies_name\tsource_genomes\n"
        body = (
            "species_unique\t3\tTTT\tc\ts\tb;a\n"
            "species_unique\t3\tACC\tc\ts\ta\n"
            "species_unique\t3\tTTT\tc\ts\ta\n"
        )
        path = self.root / "tiny.tsv.gz"
        ids = {n: GenomeConfig(genome_fasta=self.reads, species_name=n) for n in "ab"}
        path.write_bytes(gzip.compress((header + body).encode()))
        groups = dict(cap._marker_groups(panel=path, sources=ids))
        self.assertEqual(list(groups), [("s", "c", "a"), ("s", "c", "b")])
        self.assertEqual(groups["s", "c", "a"], {"TTT": [1, 0, 0], "ACC": [2, 0, 0]})
        self.assertEqual(groups["s", "c", "b"], {"TTT": [1, 0, 0]})
        self.assertRaises(ValueError, list, cap._marker_groups(panel=path, sources={}))
        path.write_bytes(gzip.compress((header + body.replace("ACC", "ANN")).encode()))
        self.assertRaises(ValueError, list, cap._marker_groups(panel=path, sources=ids))

    def test_portable_lengths_without_companions(self) -> None:
        """Keep flanking bases in the display extent after losing every optional input."""
        self.screen()
        self.support.unlink()
        self.reads.unlink()
        self.archive.unlink()
        records = gzip.decompress(self.hits.read_bytes()).decode().splitlines()
        self.assertTrue(records[0].endswith("\tquery_length"))
        self.assertTrue(all(row.endswith(f"\t{self.length}") for row in records[1:]))
        item = self.replay(name="standalone")["samples"][0]["rows"][0]
        self.assertEqual(item["tracks"][0]["length"], self.length)
        # A file with the old layout has no implicit flanking sequence.
        legacy = "\n".join(row.rsplit("\t", 1)[0] for row in records) + "\n"
        self.hits.write_bytes(gzip.compress(legacy.encode()))
        old = self.replay(name="legacy")["samples"][0]["rows"][0]
        self.assertNotIn("length", old["tracks"][0])
        self.assertEqual(old["n_hits"], item["n_hits"])
        self.assertEqual(old["tracks"][0]["spans"], item["tracks"][0]["spans"])

    def test_no_read_output_retains_only_marker_support(self) -> None:
        """Retain the genome view without retaining any query-level information."""
        d = self.screen(extra=["--no_read_level_hits"])
        self.assertFalse(self.hits.exists())
        self.assertFalse(d["audit"]["tracks"])
        with zipfile.ZipFile(self.support) as z:
            self.assertEqual(json.loads(z.read("support.json"))["lengths"], [])
        row = self.replay(name="no_hits", include_hits=False)["samples"][0]["rows"][0]
        self.assertTrue(row["assemblies"])
        self.assertGreaterEqual(row["panelMarkers"], row["n_unique_kmers"])
        self.assertEqual(row["panelOrigin"], "linked inventory")
        self.assertFalse(row["tracks"])
        self.assertNotIn("distribution", row)
        self.assertEqual(row["assemblies"], d["samples"][0]["rows"][0]["assemblies"])

    def test_recurrence_without_genome_positions(self) -> None:
        """Count repeated markers only from validated run support, even with no loci."""
        self.screen(extra=["--no_read_level_hits"])
        self.archive.unlink()
        saved = self.replay(name="recurrence", include_hits=False)
        rows = saved["samples"][0]["rows"]
        with zipfile.ZipFile(self.support) as archive:
            entries = json.loads(archive.read("support.json"))["markers"]
        expected = {
            (name, clade): sum(record[2] + record[3] > 1 for record in values)
            for _, name, clade, values in entries
        }
        for row in rows:
            self.assertEqual(
                row["repeatedMarkers"], expected.get((row["name"], row["clade"]), 0)
            )
        self.support.write_bytes(b"damaged")
        output = self.root / "fallback.html"
        explorer.build(
            evidence=self.evidence,
            output=output,
            settings=saved["reference"],
            support=self.support,
        )
        fallback = payload(path=output)["samples"][0]["rows"]
        self.assertTrue(all("repeatedMarkers" not in row for row in fallback))
        self.assertEqual([r["baseline"] for r in rows], [r["baseline"] for r in fallback])

    def test_missing_corrupt_and_wrong_companions(self) -> None:
        """Optional files cannot change decisions or make the other evidence disappear."""
        expected = self.screen()["samples"][0]["rows"][0]
        pristine = self.archive.read_bytes()
        self.archive.unlink()
        for name in (
            "missing",
            "corrupt",
            "wrong",
            "incomplete",
            "duplicate",
            "damaged",
            "unknown",
        ):
            if name == "corrupt":
                self.archive.write_bytes(b"damaged")
            elif name not in ("missing", "corrupt"):
                self.archive.write_bytes(pristine)
                with zipfile.ZipFile(self.archive) as z:
                    records = {info.filename: z.read(info) for info in z.infolist()}
                meta = json.loads(records["manifest.json"])
                if name == "wrong":
                    meta["panels"] = ["0" * 64]
                if name == "incomplete":
                    meta["assemblies"] = []
                if name == "duplicate":
                    meta["assemblies"] *= 2
                if name == "damaged":
                    records["assembly/0.json"] = b"{}"
                if name == "unknown":
                    meta["assemblies"][0][2] = "wrong"
                records["manifest.json"] = json.dumps(meta).encode()
                with zipfile.ZipFile(self.archive, "w") as z:
                    for key, raw in records.items():
                        z.writestr(key, raw)
            report = self.replay(name=name)
            row = report["samples"][0]["rows"][0]
            self.assertNotIn("assemblies", row)
            self.assertEqual(report["audit"]["kind"], "recovered")
            self.assertEqual(row["baseline"], expected["baseline"])
            self.assertEqual(row["tracks"][0]["length"], self.length)
            self.assertEqual(len(row["tracks"][0]["spans"][0]), 3)
        self.archive.write_bytes(pristine)
        with patch.object(cap, "MAX_PLACEMENTS", 0):
            self.assertNotIn("assemblies", self.replay(name="limited")["samples"][0]["rows"][0])
        self.support.unlink()
        report = self.replay(name="missing-support")
        self.assertEqual(report["audit"]["kind"], "table")
        basic = report["samples"][0]["rows"][0]
        self.assertEqual(basic["tracks"][0]["length"], self.length)
        self.assertNotIn("assemblies", basic)
        self.assertEqual(basic["n_hits"], expected["n_hits"])
        self.assertEqual(report["reference"], explorer.DEFAULTS)

    def test_mismatched_support_and_oversize(self) -> None:
        """Do not carry a length observation to a differently ordered or edited hit file."""
        self.screen()
        with zipfile.ZipFile(self.support) as z:
            data = json.loads(z.read("support.json"))
            meta = json.loads(z.read("manifest.json"))
        self.hits.write_bytes(gzip.compress(gzip.decompress(self.hits.read_bytes()), mtime=1))
        self.assertNotIn("assemblies", self.replay(name="changed")["samples"][0]["rows"][0])
        for name in ("duplicate", "invalid", "totals", "length"):
            altered = json.loads(json.dumps(data))
            if name == "duplicate":
                altered["markers"] *= 2
            elif name == "invalid":
                altered["markers"][0][-1][0][1] = -7
            elif name == "totals":
                altered["markers"][0][-1][0][2] += 1
            else:
                altered["lengths"] = [[2, -1]]
            with zipfile.ZipFile(self.support, "w") as z:
                meta["support"] = cap._store(archive=z, name="support.json", value=altered)
                cap._store(archive=z, name="manifest.json", value=meta)
            row = self.replay(name=name, include_hits=False)["samples"][0]["rows"][0]
            self.assertNotIn("assemblies", row)
        with (
            patch.object(rescore, "LIMIT", 1),
            zipfile.ZipFile(self.support) as z,
            self.assertRaises(ValueError),
        ):
            cap._load(archive=z, name="manifest.json")
        with (
            patch.object(rescore, "LIMIT", 1),
            zipfile.ZipFile(self.root / "other.zip", "w") as z,
            self.assertRaises(ValueError),
        ):
            cap._store(archive=z, name="other", value=data)

    def test_source_coordinates_and_overlaps(self) -> None:
        """Only selected markers contribute, and omitted markers do not inflate breadth."""
        word = cap.token(word="AAA")
        self.assertEqual(word, hashlib.sha256(b"AAA").hexdigest())
        src = dict(
            id="ref",
            species_name="Group",
            clade="G",
            length=9,
            sha256="a" * 64,
            markers=[[word, 3], [cap.token(word="CCC"), 3]],
            contigs=[
                dict(
                    name="same",
                    length=9,
                    spans=[[0, 3, 1, "+", 2], [1, 3, 1, "+", 2], [6, 3, 2, "+", 1]],
                )
            ],
        )
        opts = dict(
            entries=[[word, 3, 1, 0]],
            budget={"contigs": 50, "placements": 50},
            key=("x", "Group", "G"),
        )
        out = cap._project(source=src, **opts)
        self.assertEqual((out["covered"], out["unique"], out["multi"]), (4, 0, 1))
        for changes in (
            {"length": 20},
            {"markers": [[word, 4]]},
            {"species_name": "wrong"},
            {"contigs": [dict(name="x", length=0, spans=[])]},
            {"contigs": [dict(name="x", length=9, spans=[[8, 3, 1, "+", 1]])]},
        ):
            with self.assertRaises(ValueError):
                cap._project(source={**src, **changes}, **opts)

    def test_same_contig_name_in_two_sources(self) -> None:
        """Avoid cross products of contig labels in two distinct source assemblies."""
        f1 = self.root / "a.fna"
        f2 = self.root / "b.fna"
        f1.write_text(">shared\nAAATTT\n>unused\nNNN\n")
        f2.write_text(">shared\nGGGAAACC\n")
        configs = [GenomeConfig(genome_fasta=path, species_name="S") for path in (f1, f2)]
        table = self.root / "panel.tsv.gz"
        original = "kmer\tk\tpanel_type\tspecies_name\tclade\tsource_genomes\n"
        raw = original + "AAA\t3\tspecies_unique\tS\tC\ta;b\nAAA\t3\tclade_shared\tS\tC\ta\n"
        table.write_bytes(gzip.compress(raw.encode()))
        before = {p: rescore._hash(path=p) for p in (f1, f2, table)}
        args = dict(
            panel=table,
            parquet=None,
            configs=configs,
            config_path=table,
            before=before,
            mask_lowercase=False,
        )
        archive = cap.build_loci(**args)
        with zipfile.ZipFile(archive) as z:
            a, b = [json.loads(z.read(f"assembly/{i}.json")) for i in range(2)]
        key = ("Sample", "S", "C")
        views, totals = cap._projection_plan(
            path=archive,
            panel_hash=before[table],
            catalogues={key: [[cap.token(word="AAA"), 3, 1, 0]]},
        )
        self.assertEqual(len(views[key]), 2)
        self.assertEqual(totals, {key: 1})
        self.assertEqual(a["length"], 9)
        self.assertEqual(a["contigs"][0]["spans"], [[0, 3, 1, "+", 2], [3, 3, 1, "−", 2]])
        self.assertEqual(b["contigs"][0]["spans"], [[3, 3, 1, "+", 1]])
        cap.build_loci(**args)
        self.assertEqual(len(list(self.root.glob("species_kmer_panel.loci.*.zip"))), 1)
        with self.assertRaises(ValueError):
            cap.build_loci(**{**args, "configs": [configs[0]] * 2})
        f1.write_text(">shared\nAAACCC\n")
        with self.assertRaises(ValueError):
            cap.build_loci(**args)
        for change in (raw.replace("a;b", "bad"), raw.replace("AAA", "NNN")):
            table.write_bytes(gzip.compress(change.encode()))
            with self.assertRaises(ValueError):
                cap.build_loci(**args)

    def test_best_effort_and_strict(self) -> None:
        """A failed optional companion leaves a usable panel unless strict mode was chosen."""
        with patch.object(cap, "build_loci", side_effect=ValueError("unavailable")):
            with patch.object(sys, "argv", self.build_args):
                builder.main()
            with (
                patch.object(sys, "argv", self.build_args + ["--require-marker-loci"]),
                self.assertRaises(ValueError),
            ):
                builder.main()
        with patch.object(sys, "argv", self.build_args + ["--no-marker-loci"]):
            builder.main()
        with patch.object(cap, "save_support", side_effect=ValueError("not available")):
            result = self.screen()
        self.assertTrue(result["samples"][0]["rows"][0]["tracks"])
        self.assertNotIn("assemblies", result["samples"][0]["rows"][0])

    @unittest.skipUnless(os.getenv("KMERSUTRA_CHROMIUM"), "Optional offline Chromium check")
    def test_reduced_feature_browser(self) -> None:
        """Verify functional browser views with no read table or no reference coordinates."""
        from playwright.sync_api import sync_playwright

        self.screen(extra=["--no_read_level_hits"])
        self.archive.unlink()
        self.replay(name="counts", include_hits=False)
        errors = []
        with sync_playwright() as engine:
            browser = engine.chromium.launch(executable_path=os.environ["KMERSUTRA_CHROMIUM"])
            page = browser.new_page(offline=True)
            page.set_default_timeout(5000)
            page.on("pageerror", lambda error: errors.append(error))
            page.goto((self.run_dir / "evidence_explorer.html").as_uri())
            self.assertIn("Panel source", page.inner_text("#coordinates"))
            self.assertTrue(page.is_visible("#circle"))
            page.click("[data-browser=read]")
            self.assertIn("unavailable", page.inner_text("#coordinates"))
            page.goto((self.root / "counts.html").as_uri())
            page.click("[data-browser=genome]")
            self.assertIn("Build positions unavailable", page.inner_text("#coordinates"))
            page.click("[data-browser=overview]")
            page.select_option("#preset", "legacy")
            self.assertTrue(page.is_visible("#plot svg"))
            browser.close()
        self.assertEqual(errors, [])
