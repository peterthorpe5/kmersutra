"""Exercise the packaged examples, module round trips and invalid inputs."""

from __future__ import annotations

import gzip
import json
import logging
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

from kmersutra import global_candidate_evidence as global_index
from kmersutra import marker_selection as markers
from kmersutra import module_export as export
from kmersutra import parquet_modules as modules
from kmersutra import screen_reads as reads
from kmersutra.cli import build_clade_kmer_panel as build
from kmersutra.cli import merge_modules
from kmersutra.cli import screen_reads_for_clade_kmers as screen
from kmersutra.table_io import read_records_table
from tests.test_marker_selection import make_marker
from tests.test_target_evidence import write_test_taxdump

ROOT = Path(__file__).resolve().parents[1]
LOGGER = logging.getLogger(__name__)


class TestPanelIO(unittest.TestCase):
    """Exercise the panel and screening interfaces using invented short sequences."""

    def setUp(self) -> None:
        """Create a small configuration with a local taxonomy and outgroup."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.tax = self.root / "tax"
        write_test_taxdump(root=self.tax)
        self.config = self.root / "genomes.tsv"
        records = ["genome_fasta\tspecies_name\tstrain_name\ttaxid\trole\tclade"]
        for identifier, taxon, role, sequence in [
            ("11", "Alpha target", "target_species", "AAAAACCCCCGGGGG"),
            ("12", "Alpha neighbour", "near_neighbour", "TTTTTCCCCCAAAAA"),
            ("21", "Beta outgroup", "outgroup", "ACGTACGTACGT"),
        ]:
            path = self.root / f"{identifier}.fna"
            path.write_text(f">toy_{identifier}\n{sequence}\n")
            records.append(f"{path}\t{taxon}\tx\t{identifier}\t{role}\t{taxon.split()[0]}")
        self.config.write_text("\n".join(records) + "\n")
        self.out = self.root / "panel"
        self.panel = self.out / "species_kmer_panel.tsv.gz"
        self.build_args = [
            "build",
            "--genome_config",
            str(self.config),
            "--out_dir",
            str(self.out),
            "--k_values",
            "5",
            "7",
            "--ram_log_interval_seconds",
            "0",
        ]

    def test_starting_example(self) -> None:
        """Freeze the worked example in the README including both non-reportable outcomes."""
        with patch(
            "sys.argv",
            [
                "build",
                "--genome_config",
                "examples/example_genome_config.tsv",
                "--out_dir",
                str(self.out),
                "--k_values",
                "5",
                "7",
                "--panel_storage_format",
                "tsv",
                "--no_write_module_manifest",
            ],
        ):
            build.main()
        args = [
            "screen",
            "--input",
            "examples/species_a.fna",
            "--input_format",
            "fasta",
            "--panel",
            str(self.panel),
            "--out_dir",
            str(self.root),
            "--sample_id",
            "example",
            "--call_preset",
            "lineage_aware",
            "--consolidate_species_calls",
        ]
        with patch("sys.argv", args + ["--screen_preset", "exact"]):
            screen.main()
        rows = read_records_table(input_path=self.root / "species_detection_calls.tsv")
        self.assertEqual(
            [(r["species_name"], r["n_hits"], r["n_unique_kmers"], r["call"]) for r in rows],
            [
                ("Species alpha", "19", "10", "observed_below_threshold"),
                ("Species beta", "0", "0", "not_detected"),
            ],
        )
        for minimum in [1, 100]:
            run = self.root / f"minimum_{minimum}"
            args[args.index("--out_dir") + 1] = str(run)
            with patch(
                "sys.argv",
                args
                + [
                    "--screen_preset",
                    "raw_ont_sensitive",
                    "--profile",
                    "--fuzzy_rescue_min_unique_kmers",
                    str(minimum),
                    "--fuzzy_rescue_min_positive_sequences",
                    "1",
                    "--fuzzy_min_k",
                    "5",
                ],
            ):
                screen.main()
            profile = (run / "profile_timing.tsv").read_text()
            self.assertTrue((run / "evidence_explorer.html").is_file())
            self.assertEqual("two_stage_fuzzy_rescue" in profile, minimum == 1)
        self.assertTrue((self.root / "species_detection_report.html").is_file())

    def test_multiple_build_modes(self) -> None:
        """Test the in-process CLI for each storage mode with and without a cap."""
        for mode in (
            "--target_evidence_only",
            "--all_candidate_evidence",
            "--global_candidate_evidence",
            "--legacy_observation_build",
            "--compact_build",
        ):
            extra = ["--taxonomy_dir", str(self.tax), "--profile", "--panel_storage_format", "tsv"]
            if mode == "--global_candidate_evidence":
                extra += [
                    "--max_per_species_per_k",
                    "3",
                    "--max_per_genome_bin_by_k",
                    "5:2,7:1",
                    "--global_index_progress_interval",
                    "1",
                    "--sqlite_batch_size",
                    "2",
                ]
            with self.subTest(mode=mode), patch("sys.argv", self.build_args + [mode] + extra):
                build.main()
                with gzip.open(self.panel, "rt") as handle:
                    self.assertIn("kmer", handle.readline())
                    self.assertTrue(handle.readline())
                self.assertTrue((self.out / "build_profile_timing.tsv").exists())

    def test_invalid_cli_combinations(self) -> None:
        """Fail before writing a partial panel."""
        for flags in [
            ["--target_evidence_only", "--all_candidate_evidence"],
            ["--write_module_parquet"],
            ["--global_candidate_evidence"],
            ["--panel_storage_format", "parquet"],
        ]:
            with (
                self.subTest(flags=flags),
                patch("sys.argv", self.build_args + flags),
                patch.object(build, "pyarrow_available", return_value=False),
                self.assertRaises(ValueError),
            ):
                build.main()
        self.assertFalse(self.panel.exists())

    @unittest.skipUnless(find_spec("pyarrow"), "Optional Parquet integration")
    def test_module_round_trip(self) -> None:
        """Export a populated index and re-import it through the public merge command."""
        directory = self.root / "export"
        merged = self.root / "merged"
        with patch(
            "sys.argv",
            self.build_args
            + [
                "--taxonomy_dir",
                str(self.tax),
                "--global_candidate_evidence",
                "--write_module_parquet",
                "--module_parquet_dir",
                str(directory),
                "--sqlite_batch_size",
                "2",
                "--panel_storage_format",
                "parquet",
            ],
        ):
            build.main()
        source = directory / "global_kmers.parquet"
        records = list(modules.read_parquet_records(parquet_path=source, batch_size=2))
        self.assertGreater(len(records), 2)
        self.assertTrue(
            export.read_panel_records(panel_path=self.out / "species_kmer_panel.parquet")
        )
        self.assertEqual(
            modules.resolve_global_kmer_parquet_paths(global_kmer_parquets=[source]), [source]
        )
        with patch(
            "sys.argv",
            [
                "merge",
                "--module_dirs",
                str(directory),
                "--taxonomy_dir",
                str(self.tax),
                "--out_dir",
                str(merged),
                "--write_merged_module_parquet",
                "--sqlite_batch_size",
                "2",
            ],
        ):
            merge_modules.main()
        metadata = json.loads((merged / "module_merge_metadata.json").read_text())
        self.assertGreater(metadata["n_diagnostic_kmers"], 0)
        self.assertEqual(metadata["module_parquets"], [str(source)])
        self.assertTrue((merged / "merged_module_parquet/global_kmers.parquet").exists())

    def test_storage_validation(self) -> None:
        """Invalid batch sizes and unsupported tables fail before opening SQLite or Arrow."""
        source = self.root / "missing.parquet"
        for options in [{"module_dirs": [self.root]}, {"global_kmer_parquets": [source]}]:
            with self.assertRaises(FileNotFoundError):
                modules.resolve_global_kmer_parquet_paths(**options)
        with self.assertRaises(ValueError):
            modules.resolve_global_kmer_parquet_paths()
        with self.assertRaises(ValueError):
            list(modules.read_parquet_records(parquet_path=source, batch_size=0))
        with self.assertRaises(ValueError):
            modules.write_records_to_parquet(records=[], output_path=source, batch_size=0)
        with self.assertRaises(ValueError):
            modules.import_global_kmer_parquets_to_sqlite(
                parquet_paths=[], sqlite_path=source, batch_size=0
            )
        for size in (0, 1):
            with self.assertRaises(ValueError):
                list(
                    modules.iter_sqlite_table_records(
                        sqlite_path=source, table_name="wrong", columns=["k"], batch_size=size
                    )
                )
        with self.assertRaises(ValueError):
            modules.export_sqlite_table_to_parquet(
                sqlite_path=source, table_name="wrong", output_path=source
            )
        with (
            patch.dict("sys.modules", {"pyarrow": None}),
            self.assertRaises(modules.OptionalParquetDependencyError),
        ):
            modules.require_pyarrow()
        self.assertFalse(source.exists())

    def test_module_config(self) -> None:
        """Check gate bounds and differences between missing and optional backends."""
        for key, value in dict(
            min_gate_unique_kmers=0,
            min_gate_positive_sequences=0,
            min_gate_k_values=0,
            min_gate_best_k=-1,
            max_gate_records_per_module_per_k=-1,
            panel_storage_format="unknown",
        ).items():
            with self.subTest(key=key), self.assertRaises(ValueError):
                export.ModuleExportConfig(gate_ranks=set(), **{key: value}).validate()
        with patch.object(export, "pyarrow_available", return_value=False):
            with self.assertRaises(ValueError):
                export.ModuleExportConfig(
                    gate_ranks=set(), panel_storage_format="parquet"
                ).validate()
            self.assertEqual(
                export._resolved_panel_suffix(
                    config=export.ModuleExportConfig(gate_ranks=set()), logger=LOGGER
                ),
                ".tsv.gz",
            )
        self.assertEqual(export.infer_genus_from_record(record={"clade": "Group"}), "Group")
        self.assertEqual(export.infer_genus_from_record(record={}), "")
        rows = [{"k": "5"}, {"k": "7"}, {"k": "5", "other": "x"}]
        self.assertEqual(export._limit_gate_records(records=rows, max_per_module_per_k=1), rows[:2])
        with self.assertRaises(FileNotFoundError):
            export.read_panel_records(panel_path=self.panel)
        header = "\t".join(export.PANEL_FIELDNAMES) + "\n"
        for text in ("wrong\n", header, header + "\n\t\n"):
            self.config.write_text(text)
            with self.assertRaises(ValueError):
                export.read_panel_records(panel_path=self.config)
        self.config.write_text(header + "ACGTA\t5\n" + "\t".join(["test"] * 50) + "\n")
        self.assertEqual(len(export.read_panel_records(panel_path=self.config)), 2)

    def test_global_index_bounds(self) -> None:
        """Validate every numeric limit before creating the index."""
        index = self.root / "never.sqlite"
        base = dict(sqlite_path=index, genome_configs=[], k_values=[5])
        limits = dict(batch_size=0, progress_interval=0)
        bins = dict(
            **limits, genome_bin_size=0, max_per_genome_bin=0, min_cross_k_marker_distance=-1
        )
        for fn, options, invalid in [
            (
                global_index.collect_candidate_universe_sqlite,
                base,
                dict(
                    **bins,
                    assembly_small_length=0,
                    assembly_small_min_bin_size=0,
                    assembly_small_target_bins=0,
                    assembly_fragmented_contig_count=0,
                    assembly_fragmented_n50_multiplier=0,
                    assembly_fragmented_max_global_bins=0,
                ),
            ),
            (global_index.annotate_candidate_universe_sources_sqlite, base, limits),
            (
                global_index.collect_global_kmer_sources_sqlite,
                base,
                dict(**bins, source_index_mode="bad"),
            ),
            (
                global_index.build_global_candidate_evidence_sqlite,
                dict(**base, taxonomy_db=object()),
                dict(**limits, source_index_mode="bad", taxonomy_db=None, max_per_evidence_per_k=0),
            ),
            (
                global_index.assign_global_candidate_evidence_sqlite,
                dict(sqlite_path=index, taxonomy_db=object()),
                dict(batch_size=0, max_per_evidence_per_k=0),
            ),
            (
                global_index.summarise_candidate_universe_audit_sqlite,
                dict(sqlite_path=index, taxonomy_db=object()),
                dict(taxonomy_db=None, batch_size=0),
            ),
        ]:
            for key, value in invalid.items():
                with self.subTest(fn=fn.__name__, key=key), self.assertRaises(ValueError):
                    fn(**{**options, key: value})
        self.assertFalse(index.exists())

    def test_quotas_and_labels(self) -> None:
        """Test configuration parsing and ambiguous labels without real marker data."""
        for text in ("5", "a:1", "5:x", "0:2", "1:0"):
            with self.assertRaises(ValueError):
                global_index.parse_max_per_genome_bin_by_k_spec(spec=text)
        self.assertEqual(global_index.parse_max_per_genome_bin_by_k_spec(spec=None), {})
        self.assertEqual(global_index.parse_max_per_genome_bin_by_k_spec(spec="5:1,,"), {5: 1})
        for limit in (0, 1):
            with self.assertRaises(ValueError):
                global_index.resolve_candidate_bin_quota(
                    k=5, max_per_genome_bin=limit, max_per_genome_bin_by_k={5: 0}
                )
        for rank, expected in [("genus", "genus"), ("family", "higher_rank"), ("", "none")]:
            self.assertEqual(global_index._rank_group(evidence_rank=rank), expected)
        for text, expected in [
            ("alpha", "alpha"),
            ("alpha;beta", ""),
            (None, ""),
            ("alpha;;", "alpha"),
        ]:
            self.assertEqual(global_index._single_semicolon_value(value=text), expected)
        self.assertEqual(global_index._merge_semicolon_values(existing="b", new_value="a"), "a;b")
        self.assertEqual(global_index._join_semicolon_from_csv(value="c,a,b"), "a;b;c")

    def test_marker_bucket_replacement(self) -> None:
        """Replacing the worst entry must keep the per-bin counts consistent."""
        state = markers._BucketState()
        config = markers.MarkerSelectionConfig(max_per_bucket=2, max_per_genome_bin=2)
        with self.assertRaises(ValueError):
            markers._find_worst_index(selected=[])
        self.assertIsNone(markers._find_worst_index_in_bin(selected=[], bin_key=("a", "b", 0)))
        for score, bin_id in [(8, 0), (7, 0), (4, 0), (10, 0), (1, 1), (6, 1), (2, 1), (5, 2)]:
            entry = markers._SelectedMarker(
                item=make_marker(kmer="ACGTA", position=bin_id),
                score=score,
                bin_key=("a", "b", bin_id),
            )
            markers._add_or_replace_genome_spread_marker(
                state=state, candidate=entry, config=config
            )
            self.assertEqual(sum(state.bin_counts.values()), len(state.selected))
            self.assertLessEqual(len(state.selected), 2)
        self.assertEqual(sorted(row.score for row in state.selected), [1, 5])

    def test_interval_boundaries(self) -> None:
        """Reject backwards coordinates, negative padding and invalid marker quotas."""
        for params in [
            {"max_per_genome_bin_by_k": {0: 1}},
            {"max_per_genome_bin_by_k": {1: 0}},
            {"min_cross_k_marker_distance": -1},
        ]:
            with self.assertRaises(ValueError):
                markers.MarkerSelectionConfig(**params).validate()
        with self.assertRaises(ValueError):
            markers.max_per_genome_bin_for_k(
                config=markers.MarkerSelectionConfig(max_per_genome_bin=0), k=3
            )
        for changes in [dict(padding=-1), dict(candidate_end=0), dict(existing_end=0)]:
            opts = dict(
                candidate_start=1, candidate_end=2, existing_start=2, existing_end=3, padding=1
            )
            with self.assertRaises(ValueError):
                markers.interval_overlaps_with_padding(**{**opts, **changes})
        index = markers.SelectedIntervalIndex()
        key = ("g", "c")
        for end, k in [(0, 1), (2, 0)]:
            with self.assertRaises(ValueError):
                index.add(scope_key=key, start=1, end=end, k=k)
        index.add(scope_key=key, start=1, end=4, k=3)
        self.assertEqual(index.n_intervals(), 1)
        self.assertEqual(index.n_intervals(scope_key=key), 1)
        for pad in [-1, 0, 2]:
            opts = dict(
                selected_positions=[("g", "c", 1, 3), ("h", "c", 1, 4)],
                genome_id="g",
                contig_id="c",
                position=1,
                k=3,
                min_cross_k_marker_distance=pad,
            )
            if pad < 0:
                with self.assertRaises(ValueError):
                    markers.cross_k_region_is_available(**opts)
            else:
                self.assertTrue(markers.cross_k_region_is_available(**opts))
        self.assertEqual(markers.calculate_k_bin_offset(k=7, k_values=[5], genome_bin_size=10), 5)
        with self.assertRaises(ValueError):
            markers.calculate_k_bin_offset(k=7, k_values=[5], genome_bin_size=0)

    def test_window_and_worker_contract(self) -> None:
        """Compare the toy neighbourhood with all two-letter strings except the original."""
        self.assertEqual(
            len(set(reads.iter_mismatch_neighbourhood(kmer="AC", max_mismatches=2))), 15
        )
        self.assertFalse(list(reads.iter_mismatch_neighbourhood(kmer="AC", max_mismatches=0)))
        reads._init_worker(
            panel_index={},
            sample_id="toy",
            sequence_type="read",
            max_mismatches=0,
            fuzzy_min_k=5,
            exact_orientation_index={},
            one_mismatch_seed_indices=None,
        )
        self.assertEqual(reads._screen_chunk_worker(records=[]), [])
        for bad in ({"min_unique_kmers": -1}, {"min_positive_sequences": -1}):
            with self.assertRaises(ValueError):
                screen.select_fuzzy_rescue_species(
                    **{
                        **dict(
                            evidence_records=[],
                            max_species=1,
                            min_unique_kmers=1,
                            min_positive_sequences=1,
                            logger=LOGGER,
                        ),
                        **bad,
                    }
                )
        valid = {"species_name": "a", "n_hits": 1, "n_positive_sequences": 2, "n_unique_kmers": 3}
        data = [
            {},
            valid,
            valid,
            {**valid, "n_hits": "bad"},
            {**valid, "n_hits": 0},
            {**valid, "n_unique_kmers": 0},
            {**valid, "n_positive_sequences": 0},
        ]
        self.assertEqual(
            screen.select_fuzzy_rescue_species(
                evidence_records=data,
                max_species=4,
                min_unique_kmers=1,
                min_positive_sequences=1,
                logger=LOGGER,
            ),
            ["a"],
        )
