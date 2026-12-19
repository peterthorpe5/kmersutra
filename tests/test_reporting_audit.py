"""Exercise the reporting contract using non-biological count fixtures."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from kmersutra import rescore
from kmersutra.call_consolidation import consolidate_species_calls
from kmersutra.reporting import build_html_report
from kmersutra.thresholds import call_species_presence, mixed_marker_floor


class TestReportingAudit(TestCase):
    """Check equality, audit labels, background overrides and inert settings."""

    def setUp(self) -> None:
        """Make four synthetic count rows that straddle seven per cent of 400."""
        self.rows = [
            {
                "species_name": label,
                "sample_id": "mock",
                "clade": "example",
                "n_hits": n,
                "n_exact_hits": n,
                "n_fuzzy_hits": 0,
                "n_unique_kmers": n,
                "n_positive_sequences": 10,
                "best_k": 101,
                "n_k_values_positive": 2,
            }
            for label, n in (("A top", 400), ("B equal", 28), ("C below", 27), ("A two", 30))
        ]

    def test_inclusive_boundary(self) -> None:
        """Keep an exact decimal tie and reject the next lower count."""
        self.assertEqual(mixed_marker_floor(strongest=400, fraction=0.07), 28)
        self.assertEqual(mixed_marker_floor(strongest=401, fraction=0.07), 29)
        self.assertEqual(mixed_marker_floor(strongest=400, fraction=0.07000001), 29)
        self.assertEqual(mixed_marker_floor(strongest=0, fraction=1), 0)
        for top, fraction in ((-1, 0.25), (2, -0.01), (2, 1.1), (1, float("nan"))):
            with self.assertRaises(ValueError):
                mixed_marker_floor(strongest=top, fraction=fraction)
        raw = call_species_presence(evidence_records=self.rows, min_mixed_species_fraction=0.07)
        self.assertEqual(raw[1]["call"], "present_in_mixed_sample")
        self.assertEqual(raw[2]["call"], "neighbour_lineage_evidence")
        profile = dict(rescore.scenarios()[0], min_mixed_species_fraction=0.07)
        summary, calls = rescore.evaluate(
            sample=rescore.Sample(name="mock", evidence=self.rows), profile=profile
        )
        self.assertEqual(summary["effective_min_markers"], 28)
        self.assertEqual(summary["reported"], 2)
        self.assertEqual(calls[1]["report_layer"], "reportable_species")
        self.assertEqual(calls[3]["consolidation_reason"], "dominated_same_genus_neighbour")
        html = build_html_report(title="Test", detection_calls=calls)
        self.assertIn("Below sample-wide relative minimum", html)
        self.assertIn("Below same-genus criteria", html)

    def test_disabled_demotion_keeps_layer(self) -> None:
        """The layer must agree with positive labels when genus demotion is disabled."""
        raw = call_species_presence(evidence_records=self.rows, min_mixed_species_fraction=0.07)
        records = consolidate_species_calls(
            species_calls=raw,
            demote_same_genus_neighbours=False,
            background_candidate_taxa=["B equal"],
        )
        self.assertEqual(
            [r["report_layer"] for r in records],
            ["reportable_species", "background_candidate", "lineage_context", "reportable_species"],
        )
        self.assertEqual(records[3]["consolidation_reason"], "same_genus_demotion_disabled")
        self.assertNotIn("report_layer", raw[3])

    def test_sample_wide_and_genus_are_different(self) -> None:
        """An unrelated high-count row can change the initial outcome in mixed mode."""
        full = call_species_presence(evidence_records=self.rows, min_mixed_species_fraction=0.25)
        alone = call_species_presence(
            evidence_records=self.rows[1:2], min_mixed_species_fraction=0.25
        )
        self.assertEqual(full[1]["call"], "neighbour_lineage_evidence")
        self.assertEqual(alone[0]["call"], "present_high_confidence")
        self.assertEqual(alone[0]["signal_confidence_score"], full[1]["signal_confidence_score"])
        self.assertEqual(full[0]["reportable_conflict_ratio"], 0.0)
        self.assertGreater(full[0]["conflict_ratio"], 0.1)

    def test_mixed_conflict_limit_warning(self) -> None:
        """Protect against interpreting an inactive parameter as a new result."""
        with TemporaryDirectory() as folder:
            path = Path(folder) / "settings.tsv"
            path.write_text(
                "name\tpreset\tmax_conflict_ratio\ncheck\tlineage_aware\t0.99\n", encoding="utf-8"
            )
            with self.assertLogs("kmersutra.rescore", level="WARNING") as log:
                profiles = rescore.scenarios(grid=path)
            self.assertIn("has no effect", log.output[0])
            sample = rescore.Sample(name="mock", evidence=self.rows)
            baseline = rescore.evaluate(sample=sample, profile=profiles[0])[1]
            other = rescore.evaluate(sample=sample, profile=profiles[-1])[1]
            self.assertEqual([r["call"] for r in baseline], [r["call"] for r in other])
