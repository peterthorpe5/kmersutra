"""Regression checks for the frozen reporting benchmark driver."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import reproduce as study


class DriverTests(unittest.TestCase):
    """Check the comparison without storing empirical outputs in the code repository."""

    def setUp(self) -> None:
        """Make an isolated directory for each test."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_malformed_and_modified_inputs(self) -> None:
        """Reject broken tables and a changed fixed input."""
        path = self.root / "atcc_names.tsv"
        path.write_text("x\tx\n1\t2\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Malformed"):
            study.read(path=path)
        with self.assertRaisesRegex(ValueError, "Unexpected contents"):
            study.check_files(data=self.root)
        path.write_text("x\ty\n1\t2\n", encoding="utf-8")
        self.assertEqual(study.read(path=path), [{"x": "1", "y": "2"}])

    def test_parity_and_corruption(self) -> None:
        """Require every historical prediction and the twelve complete label sets."""
        records = []
        for name in sorted(study.MULTI | study.SINGLE):
            n = 99 if name in study.V7 else 383
            if name in study.SINGLE:
                n = {"51": 379, "77": 380, "101": 381, "151": 382}[name.split("_")[-1]]
            for i in range(n):
                records.append(
                    {
                        "sample_id": name,
                        "species_name": str(i),
                        "legacy": "0",
                        **{
                            k: str(int(i == 0)) for k in ("lineage_aware", "conservative", "strict")
                        },
                    }
                )
        previous = [r.copy() for r in records if r["sample_id"] in study.MULTI]
        controls = [
            {"sample_id": s, "rule": r, "reported_names": "0"}
            for s in study.V7
            for r in ("lineage_aware", "conservative", "strict")
        ]
        with patch.object(study, "read", side_effect=[records, previous, controls]):
            info = study.verify(data=self.root, result=self.root)
            self.assertEqual(info["original_decisions"], 5375)
            self.assertEqual(info["v7_controls"], 12)
        controls[0]["reported_names"] = "other"
        with (
            patch.object(study, "read", side_effect=[records, previous, controls]),
            self.assertRaisesRegex(ValueError, "control set"),
        ):
            study.verify(data=self.root, result=self.root)
        previous[0]["legacy"] = "1"
        with (
            patch.object(study, "read", side_effect=[records, previous]),
            self.assertRaisesRegex(ValueError, "Original decision"),
        ):
            study.verify(data=self.root, result=self.root)

    def test_depth_ranges_and_lengths(self) -> None:
        """Check the depth median and range and require a common cross-length rule."""
        rows = [
            {
                "sample_id": s,
                "rule": r,
                "recovered": s[-1] if s in study.SUBSETS else "4",
                "additional": "2",
                "panel_species": "5",
            }
            for s in study.MULTI | study.SINGLE
            for r in study.RULES
        ]
        with patch.object(study, "read", return_value=rows):
            study.summarise(result=self.root)
        depth = study.read(path=self.root / "depth.tsv")
        self.assertEqual(len(depth), 40)
        self.assertEqual(
            [depth[0]["recovered_" + key] for key in ("min", "median", "max")], ["1", "2", "3"]
        )
        self.assertEqual(depth[-1]["subsets"], "1")
        lengths = study.read(path=self.root / "lengths.tsv")
        self.assertEqual([r["length"] for r in lengths], ["all", "51", "77", "101", "151"])
        with patch.object(study, "read", return_value=rows[1:]), self.assertRaises(ValueError):
            study.summarise(result=self.root)

    def test_publish_and_protect(self) -> None:
        """Do not overwrite completed reports or publish a failed verification."""
        out = self.root / "result"
        args = ["--data", str(self.root), "--out-dir", str(out)]
        with (
            patch.object(study, "check_files"),
            patch.object(study.subprocess, "run", side_effect=self.fake_launch),
        ):
            with (
                patch.object(study, "verify", side_effect=ValueError("stop")),
                self.assertRaises(ValueError),
            ):
                study.main(argv=args)
            self.assertFalse(out.exists())
            with (
                patch.object(
                    study, "verify", return_value={"original_decisions": 1, "v7_controls": 2}
                ),
                patch.object(study, "summarise"),
            ):
                study.main(argv=args + ["--launcher", __file__])
            self.assertIn("summary.tsv", json.loads((out / "verified.json").read_text())["sha256"])
            with self.assertRaises(FileExistsError):
                study.main(argv=args)

    def fake_launch(self, args, *, check: bool) -> None:
        """Simulate writing one report without invoking external code.

        Args:
            args: Invocation passed to subprocess.run.
            check: Whether a failed command must stop the run.

        Returns:
            None.
        """
        self.assertTrue(check)
        folder = Path(args[-1])
        folder.mkdir()
        (folder / "summary.tsv").write_text("ok", encoding="utf-8")
