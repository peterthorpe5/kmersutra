# Benchmark exact screening on the existing four libraries

This benchmark measures the cost of the KmerSutra screen only. It needs the
v7 comparison directory, including its linked input files and completed panel,
the original installed KmerSutra 0.52.0, and a separate Git checkout with this
launcher. Keep both the original and v7 result directories in place.

The launcher only reads those directories. It creates a new directory called
`benchmark_speed` beside them. It does not download reads, build a panel,
rerun other methods or install anything in the original environment.

## Choose a comparison

| Mode | New work per sample | What it measures |
| --- | --- | --- |
| `paired` (default) | Original and accelerated screens, one after the other | Same-node comparison of elapsed time, CPU time, throughput and peak memory |
| `reuse` | Accelerated screen only | Compares wall time with the archived v7 screen. Measures CPU and memory for the new screen only. |

Use paired measurements for the paper. The historical Slurm job also ran other
tasks, including Perseus, so its CPU time and peak memory cannot be attributed
to the KmerSutra screen alone. The v7 implementation saved separate elapsed
times in `screen.command.json`.

## Submit on Slurm

Run from the project containing `ks_environment` and `benchmark_results_v7`.
Use a **new checkout** called `kmersutra-speed` for the candidate. There is no
need to activate the environment or run pip.

```bash
git clone --single-branch --branch main \
  https://github.com/peterthorpe5/kmersutra.git kmersutra-speed
```

On subsequent visits, update only that checkout if a new revision is wanted.

```bash
git -C kmersutra-speed pull --ff-only origin main
```

For the first paired run, submit once.

```bash
ks_environment/bin/python -I kmersutra-speed/benchmarks/speed/run.py --submit --parallel 4
```

The submitter checks the project, input sizes and code. It saves the commit,
the original v7 plan checksum, input manifest, panel fingerprint, settings and a
snapshot of the candidate package. Workers execute the snapshot, so a later
Git pull cannot change a queued benchmark. Uncommitted changes to the candidate
code or design stop submission. The two entries printed are a four-element
`KS_match` job array and a `KS_metrics` report job.

If an existing `KS_analyse` array for this project is active, the paired
benchmark waits until it has finished. This avoids competition with the original
measurement. The report waits for all new tasks to succeed. An empty queue
alone does not confirm success. The launcher accepts `--now` in paired mode for
a deliberate overlapping run. Resource contention can affect that comparison.

For a quicker exploratory run, use the following command **instead of** a
paired submission. It waits for the original analysis to succeed if still
active. Otherwise, all four archived KmerSutra screens must already be complete.

```bash
ks_environment/bin/python -I kmersutra-speed/benchmarks/speed/run.py --submit --mode reuse
ks_environment/bin/python -I kmersutra-speed/benchmarks/speed/run.py --check --mode reuse
```

## Follow and resume the paired run

```bash
ks_environment/bin/python -I kmersutra-speed/benchmarks/speed/run.py --check
squeue -u "$USER"
```

The check prints Slurm status, the latest messages from each screen, passed
samples and the final table when available. The standard output location is
`benchmark_speed/paired`. Reuse mode writes to `benchmark_speed/reuse`.

- Each sample has an attempt directory containing `original` and `fast` or just
  `fast` in reuse mode. Each method has its own HTML report, data tables,
  `metrics.json`, `screen_reads.log` and `console.log`.
- For failures, inspect `logs/KS_match_*.err` and the affected attempt. A
  mismatch is recorded in `agreement.tsv`. Preserve the attempt for diagnosis.
- Once the failed chain has left the queue, repeat the same submission. The
  launcher skips samples with a successful marker, keeps previous attempts
  and starts a new attempt for each unfinished sample. It repeats the whole
  pair on one allocation if either method failed.
- To repeat a finished run or change code, add a fresh `--name` such as
  `--name paired_02` to both submission and status commands. Use the matching
  directory under `benchmark_speed`. This is also useful for independent timing
  replicates. The default design has one pair per sample.
- The defaults are the Dundee barton account and partition, eight CPUs, 192 GB
  requested per task and a 72-hour limit for each pair. The request is a limit,
  not a measurement of memory consumed. Use `--parallel 2` for two concurrent
  samples. Each screen still uses eight worker threads.

### Restart after a CPU allocation error

An earlier driver rejected a grant larger than eight. The driver now requests
one task on one node. It reports the task CPU count, node CPU allocation and
process affinity. It accepts larger allocations, runs the screen with eight
workers and refuses fewer than eight available CPUs. The array index has its
own check. A failed run keeps its original driver snapshot.

When using a fixed external driver alongside an existing checkout, select a
new output name. The snapshot records the hash of the external driver and
the commit of the unchanged screening package. From the project directory,
the following example times the accelerated screen alone against the archived
wall time.

```bash
ks_environment/bin/python -I KS_speed_v3.py --submit --checkout kmersutra-speed \
    --mode reuse --name reuse_v3 --parallel 4
ks_environment/bin/python -I KS_speed_v3.py --check --name reuse_v3
```

For a fresh comparison of CPU and peak memory for both versions, substitute
`--mode paired --name paired_v3` and check with `--name paired_v3`. A comparison
of reporting rules alone needs neither speed run. See the [saved evidence
scan](../rescore/README.md).

When the check prints **Verified speed report**, retrieve
`benchmark_speed/paired/results/speed_evidence.zip` from the project directory.
The archive includes an offline HTML report, TSVs, records and code.
It excludes the large FASTQ files and per-read data. Review local paths
and host names before sharing it publicly.

## What stays the same

The controls use the installed code from commit
`bd6c2d6b841eb590faca32a4d5d565821c0937bc`. The launcher verifies the original
screening module and CLI hashes. The candidate runs in a separate isolated
Python process with the committed source placed first on its import path.
Both use the same existing dependencies, compressed FASTQ, panel, eight worker
threads and 10,000 reads per task. The library is read in full in each run.

Both screens use flat exact matching, zero mismatches, the lineage-aware
call preset, species consolidation and the original 0.05 minimum reportable
fraction for same-genus evidence. Profiling is enabled and read-level hit export
is disabled as in v7. Input MD5 and panel SHA-256 checks happen before timing.
Sequential execution gives the second method a possible file-cache advantage.
Original goes first for SRR13128014 and SRR13128013. The candidate goes first
for ERR3152366 and SRR13128012. Different pairs can share a node. Cluster
traffic and filesystem caching remain sources of variation.

As of 0.53.0rc1 compatible commands automatically use this matcher. The
benchmark still passes `--fast_exact` to require it. The filter
uses NumPy to check four 12-base words at offsets 0, 12, 24 and 36 against
a 16 MiB membership table shared by the worker threads. Every complete match
must pass all four checks. Different keys can satisfy those checks, so the
matcher always verifies each candidate against the full original key and
checks the sequence boundaries and alphabet. The filter supports single-panel
flat exact screens with all k values at least 48. Use `--no_fast_exact` to
force the standard implementation in the new release. The original comparison
still uses the checked historical installation for the baseline.

## How to read the results

| File | Interpretation |
| --- | --- |
| `index.html` | Paired comparisons per library. The overall ratio divides the sum of original elapsed times by the sum of fast elapsed times. These sums are not the amount of time spent waiting for the entire job array. |
| `summary.tsv` | Wall and screening ratios are original divided by accelerated time. Above 1 means faster. Below 1 means slower. Original is the remeasured baseline in paired mode. |
| `resources.tsv` | One row per measurement. The method labelled v7 is historical. Empty CPU and memory fields mean unavailable. The CPU model, node, task order and allocation aid interpretation. |
| `agreement.tsv` | SHA-256 of each of nine TSV outputs and total hits. A header-only module activation table and disabled-hit notice are expected. The checks include raw and final species calls, evidence tables and per-sequence features. |
| `profile.tsv` | Timings reported by each step of KmerSutra. The screen stage includes consuming the input iterator. Stage times are not a substitute for whole-command elapsed time. |

The launcher uses monotonic wall time and Linux process resource accounting.
The timed command includes Python startup, panel loading, input, matching,
sorting, aggregation and reporting. Queue time, verification, the other
classifiers and the comparison report are excluded.

- `cpu_s` sums user and system CPU seconds. `mean_cores` divides CPU seconds by
  elapsed seconds. `worker_utilisation_pct` divides that average by eight and
  multiplies by 100. `worker_hours` is eight times command hours.
- `budget_cpus` uses the node allocation reported by Slurm or the single task's
  CPU count if the node value is missing. `budget_source` records which was used.
  `cpu_efficiency_pct` divides mean cores by this budget and multiplies by 100.
  `allocated_core_hours` multiplies command hours by the budget. These values
  exclude time outside the command. For exact job billing consult Slurm accounting.
- `peak_rss_mib` is the maximum resident set size reported by Linux for the
  timed child in MiB. It does not sum simultaneous processes. CPU time includes
  children the measured command waited for. Block I/O counters are kernel
  counters, not byte counts. `output_bytes` covers program files and excludes
  the wrapper log and metrics record.
- `reads_per_s` and `mbases_per_s` divide manifest counts by whole-command
  elapsed time. The latter uses millions of bases per second.

Each successful run checks the expected read total and the nine TSV outputs
plus total hits. If available, v7 is checked as a third reference in paired
mode. In reuse mode it is required. Logs, timing profiles and HTML are excluded
from byte equality. The original full read-by-position hit files were disabled,
so this test cannot establish identity of every individual hit. Synthetic tests
compare individual hit objects, including duplicated and overlapping matches.
Agreement demonstrates reproducibility of saved outputs on the tested inputs.
It does not establish accuracy or a general speed ratio across all panels.

## Developer checks

From a development checkout with the project dependencies, run the unit tests.
They use temporary files and simulated scheduler responses and submit no jobs.

```bash
python3 -m unittest discover -s tests -p 'test_fast_exact.py'
python3 -m unittest discover -s tests -p 'test_speed_runner.py'
python3 -m ruff check kmersutra tests benchmarks/speed
```
