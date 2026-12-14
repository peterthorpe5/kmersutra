"""Check report meaning, safe rendering and file resolution across copied runs."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from kmersutra import benchmark_postprocess as post
from kmersutra import comparable_benchmark_summary as compare
from kmersutra import reporting
from kmersutra import spikein_summary as spike
from kmersutra import threshold_sweep as sweep
from tests import test_threshold_sweep as sweep_fixtures


class ReportBoundaryTests(unittest.TestCase):
    """Check labels and edge cases using local tables."""

    def setUp(self) -> None:
        """Prepare an isolated run directory."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "data.tsv"

    def test_escape_and_preserve_columns(self) -> None:
        """Keep identifiers as data and display columns absent from the first row."""
        attack = '</script><img src=x onerror="bad">'
        rows = [
            {"call": "present", "species_name": attack},
            {"call": "not_detected", "late_column": "<b>example</b>", "other": None},
        ]
        page = reporting.build_html_report(title=attack, detection_calls=rows, hit_summary=[])
        self.assertNotIn(attack, page)
        self.assertIn("&lt;img", page)
        self.assertIn("late_column", page)
        self.assertIn("Reportable call rows</dt><dd>1", page)
        self.assertIn("Other call rows</dt><dd>1", page)
        self.assertEqual(page.count("<script>"), 1)
        self.assertNotIn("innerHTML", page)
        self.assertIn("No rows", page)
        self.assertNotIn("Panel summary", page)
        self.assertIn(
            "No call rows", reporting.build_html_report(title="empty", detection_calls=[])
        )
        self.assertIn("No report data", reporting.build_html_report(title="empty"))

    def test_preview_labels(self) -> None:
        """Disclose truncation, escape HTML and reject invalid limits in every preview."""
        frame = pd.DataFrame({"label": ["<b>first</b>", "omitted"], "value": [pd.NA, 2]})
        for renderer in [
            compare.html_table,
            spike.dataframe_to_html_table,
            sweep.html_table,
            post.html_table,
        ]:
            data = (
                {"records": frame.to_dict("records")}
                if renderer == post.html_table
                else {"dataframe": frame}
            )
            with self.subTest(renderer=renderer):
                fragment = renderer(**data, max_rows=1)
                self.assertIn("1 of 2", fragment)
                self.assertIn("&lt;b&gt;", fragment)
                self.assertNotIn("omitted", fragment)
                with self.assertRaises(ValueError):
                    renderer(**data, max_rows=0)
        compare.write_html_report(
            tables={"sample_status": pd.DataFrame({"screen_status": ["ok", "missing"]})},
            title="mixed <sample>",
            path=self.path,
            out_root=self.root,
        )
        self.assertIn("1 / 2", self.path.read_text())
        self.assertNotIn("<sample>", self.path.read_text())

    def test_resolve_copied_paths(self) -> None:
        """Prefer explicit relative paths and never use another sample's file by chance."""
        for missing in [None, "NA", " ", "missing"]:
            self.assertIsNone(spike.resolve_output_path(raw_path=missing, run_dir=self.root))
        child = self.root / "sub"
        child.mkdir()
        target = child / "calls.tsv"
        target.write_text("a\n")
        for raw in ("sub/calls.tsv", "/original/path/calls.tsv", str(target)):
            self.assertEqual(spike.resolve_output_path(raw_path=raw, run_dir=self.root), target)
        (self.root / "calls.tsv").touch()
        with self.assertLogs(spike.LOGGER, level="WARNING"):
            self.assertIsNone(
                spike.resolve_output_path(raw_path="/old/calls.tsv", run_dir=self.root)
            )

    def test_fallback_per_input_directory(self) -> None:
        """A match under one input cannot suppress nested runs in a second input."""
        direct = self.root / "direct"
        nested = self.root / "other" / "nested"
        for folder in [direct, nested]:
            folder.mkdir(parents=True)
            (folder / spike.SUMMARY_FILE_NAME).touch()
        args = dict(
            input_dirs=[direct, nested.parent, self.root / "absent"],
            summary_name=spike.SUMMARY_FILE_NAME,
            run_glob="no-*",
        )
        found = spike.find_summary_files(**args)
        self.assertEqual(len(found), 2)
        self.assertTrue(spike.load_run_summaries(summary_paths=found).empty)
        self.assertTrue(spike.read_tsv_file(path=self.path).empty)
        self.path.write_text("\n\n")
        self.assertTrue(spike.read_tsv_file(path=self.path).empty)
        self.assertTrue(compare.safe_read_tsv(path=self.path).empty)

    def test_spike_summary_cli(self) -> None:
        """Exercise file discovery, numeric conversion, stored hit rows and report output."""
        run = self.root / "spikein_multi_kmersutra_toy"
        run.mkdir()
        summary = run / spike.SUMMARY_FILE_NAME
        options = ["spike", "--input_dir", str(self.root), "--out_dir", str(self.root / "reports")]
        with patch("sys.argv", options), self.assertRaises(ValueError):
            summary.touch()
            spike.main()
        summary.write_text(
            "replicate\tspike_n\ttotal_spiked_reads\tkmersutra_out_dir\t"
            "kmersutra_Alpha_a_call\tkmersutra_Alpha_a_unique_kmers\t"
            "kmersutra_Alpha_a_positive_reads\tkmersutra_Alpha_a_confidence\n"
            "1\t0\t0\tresults\tnot_detected\t0\t0\t0.0\n"
        )
        folder = run / "results"
        folder.mkdir()
        hit = folder / "sample_species_kmer_evidence.tsv"
        hit.write_text("species_name\tn_hits\nAlpha a\t2\n")
        frame = spike.load_run_summaries(summary_paths=[summary])
        observed = spike.load_hit_summary_files(summary_df=pd.concat([frame, frame]))
        self.assertEqual(observed["n_hits"].tolist(), [2])
        with patch("sys.argv", options):
            spike.main()
        self.assertIn("Alpha", next((self.root / "reports").glob("*.html")).read_text())
        summary.unlink()
        with patch("sys.argv", options), self.assertRaises(FileNotFoundError):
            spike.main()

    def test_legacy_columns(self) -> None:
        """Accept a historical read count and retain explicit unknown states."""
        legacy = pd.DataFrame({"n_positive_reads": [2]})
        actual = spike.choose_authoritative_species_table(
            species_long_df=pd.DataFrame(), detection_calls_df=legacy
        )
        self.assertEqual(actual["n_positive_sequences"].tolist(), [2])
        self.assertNotIn("n_positive_sequences", legacy)
        self.assertEqual(spike.classify_call_state(call_value=None), "not_detected")
        self.assertEqual(spike.classify_call_state(call_value="unexpected"), "other")
        self.assertIsNone(spike.parse_expected_spike_levels(raw_value=None))
        self.assertTrue(spike.build_species_long_from_wide(summary_df=pd.DataFrame()).empty)

    def test_comparable_paths(self) -> None:
        """Detect missing or ambiguous manifests, preserving an explicit selection."""
        with self.assertRaises(FileNotFoundError):
            compare.resolve_manifest_path(out_root=self.root)
        with self.assertRaises(FileNotFoundError):
            compare.resolve_manifest_path(out_root=self.root, manifest_path=self.path)
        manifest = self.root / "custom_manifest.tsv"
        manifest.write_text("sample\tname\ncase\ttest\n")
        self.assertEqual(compare.resolve_manifest_path(out_root=self.root), manifest)
        (self.root / "another_manifest.tsv").write_text("x")
        with self.assertRaises(ValueError):
            compare.resolve_manifest_path(out_root=self.root)
        self.assertEqual(
            compare.resolve_manifest_path(out_root=self.root, manifest_path=manifest), manifest
        )
        self.assertIn(
            "sample_id",
            compare.normalise_manifest_columns(manifest=pd.DataFrame({"sample": ["x"]})),
        )
        self.assertEqual(compare.read_panel_targets(path=manifest), ["test"])
        self.path.write_text("unlabelled\tother\n001\tExample\n")
        self.assertEqual(compare.read_panel_targets(path=self.path), ["Example"])
        self.path.write_text("unlabelled\n1\n")
        self.assertEqual(compare.read_panel_targets(path=self.path), [])

    def test_ambiguous_sample_folders(self) -> None:
        """Refuse two plausible call files for either historical naming convention."""
        family = self.root / "samples" / "toy"
        row = {"benchmark_family": "toy", "sample_id": "kmersutra_v014_case"}
        for key in ("source_relative_dir", "sample_id"):
            args = {**row, "source_relative_dir": "case" if key == "source_relative_dir" else ""}
            with self.subTest(key=key):
                for prefix in ["a", "b"]:
                    child = family / f"{prefix}_case"
                    child.mkdir(parents=True)
                    (child / "species_detection_calls.tsv").touch()
                    if prefix == "a":
                        self.assertEqual(
                            compare.sample_output_dir(out_root=self.root, row=args), child
                        )
                with self.assertRaisesRegex(ValueError, "Ambiguous"):
                    compare.sample_output_dir(out_root=self.root, row=args)
                for child in family.iterdir():
                    (child / "species_detection_calls.tsv").unlink()
                    child.rmdir()

    def test_comparable_cli(self) -> None:
        """Exercise historical input switches and normalise direct and file labels."""
        with self.assertRaises(FileNotFoundError):
            compare.read_taxon_list(path=self.path)
        self.path.write_text("#comment\n\nExample_one\nEXAMPLE one\nExample two\n")
        self.assertEqual(compare.read_taxon_list(path=self.path), ["example one", "example two"])
        with (
            patch(
                "sys.argv",
                [
                    "summary",
                    "--out_root",
                    str(self.root),
                    "--manifest",
                    str(self.path),
                    "--background_candidate_file",
                    str(self.path),
                    "--background_candidate_taxa",
                    "other",
                    "--allow_partial",
                ],
            ),
            patch.object(compare, "run_summary", autospec=True) as run,
        ):
            compare.main()
            self.assertEqual(
                run.call_args.kwargs["background_candidate_taxa"],
                {"example one", "example two", "other"},
            )
        self.assertFalse(compare.truthy_value(value=None))
        self.assertTrue(compare.truthy_value(value="Yes"))
        self.assertFalse(compare.truthy_value(value="false"))
        self.assertEqual(compare.split_label_string(value=None), [])
        values = compare.coerce_numeric(
            dataframe=pd.DataFrame({"x": ["a", "1"]}), columns=["x", "absent"]
        )
        self.assertTrue(pd.isna(values.loc[0, "x"]))
        compare.validate_completion(status_df=pd.DataFrame(), strict=True, allow_partial=False)
        with self.assertLogs(compare.LOGGER, level="WARNING"):
            compare.validate_completion(
                status_df=pd.DataFrame({"screen_status": ["failed"]}),
                strict=False,
                allow_partial=False,
            )

    def test_threshold_cli(self) -> None:
        """Exercise the threshold summary command and reject malformed input."""
        for invalid in ("missing", ":", "empty:", "name:bad", "a:k1,,"):
            with self.assertRaises(ValueError):
                sweep.parse_threshold_spec(spec=invalid)
        with self.assertRaises(FileNotFoundError):
            sweep.read_calls_table(path=self.path)
        self.path.write_text("bad\n1\n")
        with self.assertRaises(ValueError):
            sweep.read_calls_table(path=self.path)
        sweep_fixtures.TestThresholdSweep().make_calls(path=self.path)
        sweep.main(
            argv=[
                "--calls_table",
                str(self.path),
                "--out_dir",
                str(self.root),
                "--threshold",
                "demo:k1,u8,p1,e8,best101,conf0.50,conflict0.10",
            ]
        )
        self.assertIn("KmerSutra threshold sweep", next(self.root.glob("*.html")).read_text())
