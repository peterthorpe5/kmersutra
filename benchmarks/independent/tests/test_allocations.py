"""Exercise Slurm CPU remapping and the child environment without native tools."""

import contextlib
import hashlib
import io
import json
import os
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
import run  # noqa: E402
import support  # noqa: E402


class Allocations(unittest.TestCase):
    """Protect the distinction between requested and allocated resources."""

    def test_rounded_allocation_and_explicit_budget(self) -> None:
        """Keep CLI and OpenMP consistent when the allocated CPU count is inflated."""
        with (
            TemporaryDirectory() as tmp,
            patch.dict(os.environ, SLURM_CPUS_PER_TASK="25"),
            patch.object(run, "freeze"),
            patch.object(run, "build") as build,
        ):
            common = ["--root", tmp, "--stage", "build"]
            for flags, count in [([], 8), (["--threads", "8"], 8), (["--threads", "16"], 16)]:
                run.main(argv=common + flags)
                self.assertEqual(build.call_args.kwargs["threads"], count)
                self.assertEqual(os.environ["OMP_NUM_THREADS"], str(count))
            for value in ("0", "3", "wrong"):
                os.environ["SLURM_CPUS_PER_TASK"] = value
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    run.main(argv=common + ["--threads", "8"])

    def test_runtime_scope(self) -> None:
        """Keep extra Linux runtime libraries local to the affected child process."""
        with (
            TemporaryDirectory() as tmp,
            patch.dict(os.environ, KS_ENV=tmp, LD_PRELOAD="old.so"),
            patch.object(support.sys, "platform", "linux"),
            patch("support.subprocess.call", return_value=0) as child,
        ):
            root = Path(tmp)
            support.execute(argv=["perseus"], folder=root, name="absent")
            self.assertEqual(child.call_args.kwargs["env"]["LD_PRELOAD"], "old.so")
            lib = root.resolve() / "lib"
            lib.mkdir()
            for name in ("libstdc++.so.6", "libgcc_s.so.1"):
                (lib / name).touch()
            support.execute(argv=["perseus", "filter"], folder=root, name="filter")
            self.assertEqual(
                child.call_args.kwargs["env"]["LD_PRELOAD"],
                f"{lib}/libgcc_s.so.1:{lib}/libstdc++.so.6:old.so",
            )
            support.execute(argv=["another"], folder=root, name="other")
            self.assertEqual(child.call_args.kwargs["env"]["LD_PRELOAD"], "old.so")
            self.assertEqual(os.environ["LD_PRELOAD"], "old.so")

    def test_source_integrity(self) -> None:
        """Check the distributed code against every entry of the release manifest."""
        manifest = json.loads((BASE / "release.json").read_text(encoding="utf-8"))
        self.assertTrue({"run.py", "launch.sh", "support.py"} <= manifest.keys())
        for file, digest in manifest.items():
            self.assertEqual(hashlib.sha256((BASE / file).read_bytes()).hexdigest(), digest, file)
