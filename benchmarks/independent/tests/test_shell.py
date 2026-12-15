"""Check cluster submission arguments using a local, inert scheduler double."""

import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

BASE = Path(__file__).resolve().parents[1]


class Scheduler(TestCase):
    """Inspect all job dependencies and sample identities without submitting jobs."""

    def setUp(self):
        """Make command recorders that never launch real Slurm jobs."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.env = dict(
            os.environ, KS_CODE=str(BASE), KS_ENV=str(self.root), TRACE=str(self.root / "trace")
        )
        self.env.pop("SLURM_ARRAY_TASK_ID", None)
        for name, source in {
            "sbatch": 'echo "$*" >> "$TRACE.jobs"\nwc -l < "$TRACE.jobs"\n',
            "python": 'echo "$*" >> "$TRACE.python"\n',
        }.items():
            tool = self.bin / name
            tool.write_text("#!/usr/bin/env bash\nset -eu\n" + source)
            tool.chmod(0o700)

    def test_syntax(self):
        """Parse each shipped shell script with Bash and check invalid arguments."""
        for path in BASE.glob("*.sh"):
            subprocess.run(["bash", "-n", path], check=True)
        for path in ("install.sh", "launch.sh"):
            self.assertNotEqual(
                subprocess.run(
                    ["bash", BASE / path, "--bogus"], check=False, capture_output=True
                ).returncode,
                0,
            )

    def test_default_submission(self):
        """Verify the build barrier, four array tasks and final all-success barrier."""
        launch = ["bash", BASE / "launch.sh", "--root", self.root / "work", "--threads", "8"]
        subprocess.run(launch, env=self.env, check=True, capture_output=True)
        calls = (self.root / "trace.jobs").read_text().splitlines()
        self.assertEqual(len(calls), 5)
        for i, stage in enumerate(("smoke", "fetch", "build", "analyse", "report")):
            self.assertIn("--stage " + stage, calls[i])
            if i:
                self.assertIn(f"--dependency=afterok:{i}", calls[i])
        self.assertIn("--array=0-3%2", calls[3])
        self.assertIn("--cpus-per-task=8", calls[3])
        self.assertIn("--account=barton", calls[3])
        self.assertIn("--partition=barton", calls[3])
        subprocess.run([*launch, "--offline"], env=self.env, check=True, capture_output=True)
        self.assertEqual(len((self.root / "trace.jobs").read_text().splitlines()), 9)
        subprocess.run([*launch, "--mode", "local"], env=self.env, check=True, capture_output=True)
        self.assertIn("--stage analyse", (self.root / "trace.python").read_text())
        self.assertIn("--stage fetch", (self.root / "trace.python").read_text())

    def test_array_mapping(self):
        """Propagate exactly one accession from each Slurm array index."""
        for index in range(4):
            subprocess.run(
                ["bash", BASE / "job.sh", "--stage", "analyse"],
                env=dict(self.env, SLURM_ARRAY_TASK_ID=str(index)),
                check=True,
            )
        log = (self.root / "trace.python").read_text().splitlines()
        self.assertEqual(
            [s.split("--sample ")[1] for s in log],
            ["SRR13128014", "ERR3152366", "SRR13128013", "SRR13128012"],
        )
