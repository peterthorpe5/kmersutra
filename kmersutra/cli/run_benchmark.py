"""Command-line entry point for restartable KmerSutra benchmarks."""

from __future__ import annotations

from kmersutra.benchmark_workflow import run_benchmark


def main() -> int:
    """Run the benchmark controller.

    Returns:
        Process exit status.
    """
    return run_benchmark()


if __name__ == "__main__":
    raise SystemExit(main())
