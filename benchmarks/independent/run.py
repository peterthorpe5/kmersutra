#!/usr/bin/env python3
"""Run the locked KmerSutra external comparison or its offline installation test."""

from __future__ import annotations

import argparse
import fcntl
import logging
import os
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

from panel import acquire, build, inputs
from report import report
from screen import analyse
from support import LOG, freeze


@contextmanager
def exclusive(*, path: Path) -> Iterator[None]:
    """Reject overlapping writers to the same stage or sample.

    Args:
        path: Local file used for the advisory lock.

    Yields:
        None while the caller has exclusive access.
    """
    with path.open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another process is using {path}") from exc
        yield


def main(*, argv: list[str] | None = None) -> None:
    """Parse named options, verify the plan and run the requested work.

    Args:
        argv: Command-line tokens. Defaults to the current process arguments.

    Returns:
        None after the selected step has completed successfully.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Persistent working directory")
    parser.add_argument(
        "--stage",
        choices=["check", "smoke", "fetch", "build", "analyse", "report", "all"],
        required=True,
        help="A single step, or all four public libraries",
    )
    parser.add_argument("--threads", type=int)
    parser.add_argument("--sample", help="Single accession, only with --stage analyse")
    args = parser.parse_args(argv)
    budget = os.getenv("SLURM_CPUS_PER_TASK")
    if budget is not None and (not budget.isdecimal() or int(budget) < 1):
        parser.error("Invalid SLURM_CPUS_PER_TASK")
    if args.threads is None:
        args.threads = min(8, int(budget)) if budget else 4
    if budget and args.threads > int(budget) and args.stage != "check":
        parser.error("Application threads exceed the Slurm allocation")
    root = args.root.expanduser().resolve()
    smoke = args.stage == "smoke"
    if args.threads < 1 or (args.sample and args.stage != "analyse"):
        parser.error("Use positive --threads. Only analyse accepts --sample.")
    if any(c.isspace() for c in str(root)):
        parser.error("KrakenUniq requires a work directory without spaces")
    refs, runs, truth = inputs(smoke=smoke)
    if args.sample and args.sample not in {r["sample"] for r in runs}:
        parser.error("Unknown accession. See design/runs.tsv")
    if smoke:
        root = root / "smoke"
    root.mkdir(parents=True, exist_ok=True)
    with exclusive(path=root / ".plan.lock"):
        key = freeze(root=root, smoke=smoke)
    LOG.info("Plan SHA-256 %s", key)
    os.environ["OMP_NUM_THREADS"] = str(args.threads)
    LOG.info("Application threads %d, Slurm CPUs per task %s", args.threads, budget or "unset")
    whole = args.stage in {"all", "smoke"}
    if whole or args.stage == "fetch":
        with exclusive(path=root / ".fetch.lock"):
            acquire(root=root, smoke=smoke, refs=refs, runs=runs)
    if whole or args.stage in {"build", "analyse"}:
        if args.stage == "analyse":
            build(root=root, refs=refs, smoke=smoke, threads=args.threads, verify=True)
        else:
            with exclusive(path=root / ".build.lock"):
                build(root=root, refs=refs, smoke=smoke, threads=args.threads)
    if whole or args.stage == "analyse":
        for run in runs:
            if args.sample and run["sample"] != args.sample:
                continue
            with exclusive(path=root / ("." + run["sample"] + ".lock")):
                analyse(root=root, refs=refs, run=run, threads=args.threads)
    if whole or args.stage == "report":
        with exclusive(path=root / ".report.lock"):
            pack = report(root=root, refs=refs, runs=runs, truth=truth)
        LOG.info("Completed %s", pack)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        main()
    except (OSError, RuntimeError, ValueError, KeyError):
        LOG.exception("Benchmark stopped. Fix the error and repeat the same command to resume.")
        sys.exit(1)
