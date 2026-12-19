"""Check cluster submission arguments using a local, inert scheduler double."""

import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

BASE = Path(__file__).resolve().parents[1]


class Scheduler(TestCase):
    """Inspect all job dependencies and sample identities without submitting jobs."""

    def setUp(self) -> None:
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
            # BSD wc may pad its output. Slurm's --parsable IDs have no padding.
            "sbatch": (
                'printf "%s\\n" "$*" >> "$TRACE.jobs"\nawk \'END {print NR}\' "$TRACE.jobs"\n'
            ),
            "python": 'echo "$*" >> "$TRACE.python"\n',
        }.items():
            tool = self.bin / name
            tool.write_text("#!/usr/bin/env bash\nset -eu\n" + source)
            tool.chmod(0o700)

    def _launch(self, *, flags: tuple[str, ...] = ()) -> subprocess.CompletedProcess[str]:
        """Run the launcher against the isolated command recorders.

        Args:
            flags: Extra options appended to the test root and thread budget.

        Returns:
            The exit status and combined output for the test's failure message.
        """
        return subprocess.run(
            ["bash", BASE / "launch.sh", "--root", self.root / "work", "--threads", "8", *flags],
            env=self.env,
            check=False,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )

    def test_syntax(self) -> None:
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

    def test_default_submission(self) -> None:
        """Verify the build barrier, four array tasks and final all-success barrier."""
        result = self._launch()
        self.assertEqual(result.returncode, 0, result.stdout)
        calls = (self.root / "trace.jobs").read_text().splitlines()
        self.assertEqual(len(calls), 5)
        for i, stage in enumerate(("smoke", "fetch", "build", "analyse", "report")):
            self.assertIn("--stage " + stage, calls[i])
            budget = (2, 1, 8, 8, 1)[i]
            self.assertIn(f"--cpus-per-task={budget}", calls[i])
            self.assertIn(f"--threads {budget}", calls[i])
            if i:
                self.assertIn(f"--dependency=afterok:{i}", calls[i])
                self.assertIn("--kill-on-invalid-dep=yes", calls[i])
            else:
                self.assertNotIn("--dependency", calls[i])
                self.assertNotIn("--kill-on-invalid-dep", calls[i])
        self.assertIn("--array=0-3%2", calls[3])
        self.assertIn("--cpus-per-task=8", calls[3])
        self.assertIn("--account=barton", calls[3])
        self.assertIn("--partition=barton", calls[3])
        result = self._launch(flags=("--offline",))
        self.assertEqual(result.returncode, 0, result.stdout)
        offline = (self.root / "trace.jobs").read_text().splitlines()[5:]
        self.assertEqual(len(offline), 4)
        self.assertNotIn("--dependency", offline[0])
        self.assertIn("--stage build", offline[1])
        self.assertIn("--dependency=afterok:6", offline[1])
        result = self._launch(flags=("--mode", "local"))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("--stage analyse", (self.root / "trace.python").read_text())
        self.assertIn("--stage fetch", (self.root / "trace.python").read_text())

    def test_invalid_job_id_stops_submission(self) -> None:
        """Reject a malformed scheduler reply before attempting any dependent job."""
        (self.bin / "sbatch").write_text('#!/bin/sh\necho called >> "$TRACE.jobs"\necho "bad-id"\n')
        result = self._launch()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Unexpected sbatch reply bad-id", result.stdout)
        self.assertEqual((self.root / "trace.jobs").read_text().splitlines(), ["called"])

    def test_array_mapping(self) -> None:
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
