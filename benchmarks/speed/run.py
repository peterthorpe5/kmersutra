"""Measure two exact KmerSutra screens on the same archived reads under Slurm."""

from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
import html
import importlib.util
from importlib.metadata import version
import json
import logging
import os
import platform
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

LOG = logging.getLogger("speed")
HERE = Path(__file__).resolve()
SCRIPT = Path("benchmarks/speed/run.py")
REPO = HERE.parent.parent.parent
DESIGN = Path("benchmarks/independent/design/runs.tsv")
PANEL = "species_kmer_panel.tsv.gz"
SAMPLES = ("SRR13128014", "ERR3152366", "SRR13128013", "SRR13128012")
TABLES = (
    "species_detection_calls.tsv",
    "species_detection_calls_raw.tsv",
    "sample_species_kmer_evidence.tsv",
    "sample_taxonomic_kmer_evidence.tsv",
    "sample_species_kmer_hits.tsv",
    "sample_lineage_interpretation.tsv",
    "sequence_ml_features.tsv",
    "module_activation.tsv",
    "read_level_species_kmer_hits.disabled.tsv",
)
ORIGINAL = {
    "screen_reads.py": "21ca5eb2a9468a3b163af85404d0cb762dedf2fe45799291d8094aff9ab9cbc5",
    "cli/screen_reads_for_clade_kmers.py": "c752c2cfd58795d559087bf64947dffe9bc2a8a2fa4d5b99cea00c15d6f25e9e",
}
CPUS = 8
MEMORY = "192G"
WALL = "72:00:00"


def digest(*, path: Path, kind: str = "sha256") -> str:
    """Hash a file in bounded memory.

    Args:
        path: Existing data or code file.
        kind: Hash algorithm used in the source manifest.

    Returns:
        Lower-case hexadecimal digest.
    """
    result = hashlib.new(kind)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def save(*, path: Path, record: dict) -> None:
    """Publish a complete record by atomic rename.

    Args:
        path: Destination within the owned benchmark directory.
        record: JSON-compatible metadata.

    Returns:
        None.
    """
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def load(*, path: Path) -> dict:
    """Read a JSON object.

    Args:
        path: Record to load.

    Returns:
        Parsed object, rejecting non-object records.
    """
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"Expected an object in {path}")
    return data


def table(*, path: Path, rows: list[dict]) -> None:
    """Write a tab-delimited file with consistent column names.

    Args:
        path: Destination in the report directory.
        rows: Non-empty list of summary records.

    Returns:
        None.
    """
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def options(*, source: Path, sample: str, folder: Path) -> list[str]:
    """Reconstruct the v7 screen arguments, including all reporting rules.

    Args:
        source: Absolute v7 work directory.
        sample: Run accession.
        folder: Private directory for this invocation.

    Returns:
        Named arguments shared by both methods.
    """
    return [
        "--input",
        str(source / "inputs" / f"{sample}.fastq.gz"),
        "--input_format",
        "fastq",
        "--out_dir",
        str(folder),
        "--sample_id",
        sample,
        "--screen_mode",
        "flat",
        "--panel",
        str(source / "ks" / PANEL),
        "--screen_preset",
        "exact",
        "--max_mismatches",
        "0",
        "--call_preset",
        "lineage_aware",
        "--same_genus_reportable_min_fraction",
        "0.05",
        "--consolidate_species_calls",
        "--no_read_level_hits",
        "--threads",
        str(CPUS),
        "--chunk_size",
        "10000",
        "--decompressor",
        "auto",
        "--profile",
        "--verbose",
    ]


def reference() -> Path:
    """Locate the original installed package in the isolated v7 interpreter.

    Returns:
        Resolved package directory after checking both original screening modules.
    """
    spec = importlib.util.find_spec("kmersutra")
    if spec is None or not spec.origin:
        raise RuntimeError("Run with the original ks_environment/bin/python -I interpreter.")
    package = Path(spec.origin).resolve().parent
    for name, expected in ORIGINAL.items():
        if digest(path=package / name) != expected:
            raise ValueError(f"Expected the unmodified v7 release in {package}. Check {name}.")
    return package


def environment(*, root: Path) -> dict[str, str]:
    """Prepare both child processes in the same existing CPU environment.

    Args:
        root: Original project directory.

    Returns:
        Copy of the environment with local binaries and runtime libraries first.
    """
    prefix = root / "ks_environment"
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    libs = [str(prefix / "lib" / name) for name in ("libgcc_s.so.1", "libstdc++.so.6")]
    if not all(Path(p).is_file() for p in libs):
        raise FileNotFoundError(f"Check the C++ libraries in {prefix}/lib")
    env.update(
        PATH=f"{prefix}/bin:{env['PATH']}",
        OMP_NUM_THREADS=str(CPUS),
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        CUDA_VISIBLE_DEVICES="",
        LC_ALL="C",
        PYTHONNOUSERSITE="1",
        LD_PRELOAD=":".join(
            dict.fromkeys([*libs, *filter(None, env.get("LD_PRELOAD", "").split(":"))])
        ),
    )
    return env


def screen(*, fast: bool) -> None:
    """Run the installed control or the frozen checkout in a fresh interpreter.

    Args:
        fast: Select the checkout and its opt-in flag.

    Returns:
        None. The upstream command owns parsing and reporting.
    """
    expected = REPO / "kmersutra" if fast else reference()
    if fast:
        sys.path.insert(0, str(REPO))
    from kmersutra.cli import screen_reads_for_clade_kmers as cli

    if Path(cli.__file__).resolve().parents[1] != expected:
        raise RuntimeError("Unexpected KmerSutra import location")
    print(f"Loaded {cli.__file__}", file=sys.stderr, flush=True)
    sys.argv.pop(1)
    if fast:
        sys.argv.append("--fast_exact")
    cli.main()


def measure(*, argv: list[str], env: dict[str, str], folder: Path) -> dict:
    """Measure a single Linux command, excluding separate input checks and comparison.

    Args:
        argv: Full executable path followed by separate arguments.
        env: Explicit runtime environment.
        folder: Private log and telemetry directory.

    Returns:
        Elapsed, CPU and peak RSS measurements for the specific child and status.
    """
    with (folder / "console.log").open("wb") as stream:
        actions = [(os.POSIX_SPAWN_DUP2, stream.fileno(), fd) for fd in (1, 2)]
        start = time.monotonic()
        pid = os.posix_spawn(argv[0], argv, env, file_actions=actions)
        _, status, usage = os.wait4(pid, 0)
        elapsed = time.monotonic() - start
    cpu = usage.ru_utime + usage.ru_stime
    return {
        "exit": os.waitstatus_to_exitcode(status),
        "wall_s": elapsed,
        "user_s": usage.ru_utime,
        "system_s": usage.ru_stime,
        "cpu_s": cpu,
        "peak_rss_mib": usage.ru_maxrss / 1024,
        "mean_cores": cpu / elapsed,
        "worker_utilisation_pct": 100 * cpu / elapsed / CPUS,
        "worker_hours": CPUS * elapsed / 3600,
        "input_blocks": usage.ru_inblock,
        "output_blocks": usage.ru_oublock,
    }


def outputs(*, folder: Path, reads: int) -> dict:
    """Verify that every read was screened and fingerprint all nine result tables.

    Args:
        folder: Output directory of a finished screen.
        reads: Expected number of reads in the archived input.

    Returns:
        Hit count, per-stage timing and hashes of the scientific tables.
    """
    with (folder / "profile_timing.tsv").open(encoding="utf-8") as stream:
        profile = {
            row["stage"]: float(row["seconds"]) for row in csv.DictReader(stream, delimiter="\t")
        }
    if not profile["screen_records"] > 0:
        raise ValueError("Invalid screen time")
    matched = re.findall(
        r"Screened (\d+) records and retained (\d+) hits", (folder / "screen_reads.log").read_text()
    )
    if len(matched) != 1 or int(matched[0][0]) != reads:
        raise ValueError(f"Read count failed in {folder}")
    names = {p.name for p in folder.glob("*.tsv")} - {"profile_timing.tsv"}
    if names != set(TABLES) or any(not (folder / name).stat().st_size for name in TABLES):
        raise ValueError(f"Changed or missing output schema in {folder}")
    return {
        "hits": int(matched[0][1]),
        "profile": profile,
        "tables": {name: digest(path=folder / name) for name in TABLES},
    }


def historical(*, source: Path, sample: str, reads: int) -> dict:
    """Read a completed v7 screen and validate its checksums and invocation.

    Args:
        source: Existing v7 output root.
        sample: Sample accession.
        reads: Expected number of input records.

    Returns:
        Archived wall time, screen duration and hashes. No CPU or memory estimates.
    """
    folder = source / sample / "ks"
    stamp = load(path=folder / "complete.json")
    for name in (
        "species_detection_calls.tsv",
        "sample_species_kmer_evidence.tsv",
        "screen_reads.log",
    ):
        if digest(path=folder / name) != stamp[name]:
            raise ValueError(f"Changed v7 output {folder / name}")
    command = load(path=folder / "screen.command.json")
    if (
        command["exit"] != 0
        or command["seconds"] <= 0
        or command["argv"]
        != ["kmersutra-screen", *options(source=source, sample=sample, folder=folder)]
    ):
        raise ValueError(f"Unexpected archived command in {folder}")
    return {
        "method": "v7",
        "wall_s": command["seconds"],
        "exit": 0,
        **outputs(folder=folder, reads=reads),
    }


def compare(*, records: list[dict]) -> list[dict]:
    """Require equal numbers of hits and byte-identical tables for every method.

    Args:
        records: Complete control, candidate and any available archived results.

    Returns:
        Per-table checks in fixed order, including any detected discrepancy.
    """
    fields = {r["method"]: r for r in records}
    if "fast" not in fields or len(fields) < 2:
        raise ValueError("Need both a comparator and a fast screen")
    rows = []
    for label in (*TABLES, "total_hits"):
        values = {
            k: r["hits"] if label == "total_hits" else r["tables"][label] for k, r in fields.items()
        }
        rows.append(
            {
                "field": label,
                **{m: values.get(m, "") for m in ("original", "fast", "v7")},
                "equal": len(set(values.values())) == 1,
            }
        )
    return rows


def snapshot(*, work: Path, root: Path, mode: str, checkout: Path | None = None) -> dict:
    """Freeze the tracked candidate code and original input manifests on first submission.

    Args:
        work: New mode-specific output root.
        root: Original project directory.
        mode: Paired rerun or historical comparison.
        checkout: Optional clean checkout for an external copy of this launcher.

    Returns:
        Immutable plan for this run, also checked when resuming.
    """
    repo = REPO if checkout is None else checkout.resolve()
    git = ["git", "-C", str(repo)]
    paths = ["kmersutra", str(SCRIPT), str(DESIGN)]
    if subprocess.check_output([*git, "status", "--porcelain", "--", *paths], text=True):
        raise ValueError("Commit source changes or use a clean checkout before submission.")
    commit = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    files = subprocess.check_output([*git, "ls-files", "--", *paths], text=True).splitlines()
    if not {str(SCRIPT), str(DESIGN), "kmersutra/fast_exact.py"}.issubset(files):
        raise ValueError("The proposed run is missing committed code or design files.")
    source = root / "benchmark_results_v7"
    expected = load(path=source / "ks/complete.json")[PANEL]
    if not (source / "ks" / PANEL).is_file() or not re.fullmatch("[0-9a-f]{64}", expected):
        raise ValueError("Expected the v7 panel and its SHA-256.")
    sources = {name: repo / name for name in files}
    if checkout is not None:
        # Freeze the actual driver as well as the unmodified candidate package.
        sources[str(SCRIPT)] = HERE
        LOG.info("Using launcher %s with candidate from %s", HERE, repo)
    with (repo / DESIGN).open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if tuple(row["sample"] for row in rows) != SAMPLES or digest(path=repo / DESIGN) != digest(
        path=source / "protocol/design/runs.tsv"
    ):
        raise ValueError("Design differs from v7.")
    for row in rows:
        reads = source / "inputs" / (row["sample"] + ".fastq.gz")
        if reads.stat().st_size != int(row["bytes"]):
            raise ValueError(f"Wrong input size for {reads}")
    original = reference()
    plan = {
        "schema": 2,
        "root": str(root),
        "mode": mode,
        "commit": commit,
        "code": {name: digest(path=path) for name, path in sources.items()},
        "external_launcher": checkout is not None,
        "original": str(original),
        "original_files": ORIGINAL,
        "panel_sha256": expected,
        "runs": rows,
        "v7_plan_sha256": digest(path=source / "plan.json"),
        "threads": CPUS,
        "memory": MEMORY,
        "wall_limit": WALL,
    }
    if (work / "plan.json").exists():
        if plan != load(path=work / "plan.json"):
            raise ValueError("Code, inputs or location changed. Choose a fresh --name.")
        return plan
    if any(p.name != ".submit.lock" for p in work.iterdir()):
        raise ValueError(f"Refusing to adopt a non-empty directory {work}")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        stage = Path(tmp) / "source"
        for name, sha in plan["code"].items():
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(sources[name], target)
            if digest(path=target) != sha:
                raise ValueError("Checkout changed during submission.")
        stage.rename(work / "source")
    (work / "logs").mkdir()
    save(path=work / "plan.json", record=plan)
    return plan


def verify(*, work: Path, key: str) -> dict:
    """Verify a queued task against the submitted plan and source copy.

    Args:
        work: Run directory.
        key: Fingerprint passed by the submitter.

    Returns:
        Plan after validation of its frozen code and environment.
    """
    if not os.environ.get("SLURM_JOB_ID") or digest(path=work / "plan.json") != key:
        raise ValueError("Expected a Slurm job with the original speed plan.")
    plan = load(path=work / "plan.json")
    if HERE != work / "source" / SCRIPT or str(reference()) != plan["original"]:
        raise ValueError("Wrong snapshot or Python environment.")
    for name, sha in plan["code"].items():
        if digest(path=work / "source" / name) != sha:
            raise ValueError(f"Changed snapshot file {name}")
    return plan


def allocation(*, index: int, count: int) -> dict[str, int | str]:
    """Validate a single-task allocation independently of the application thread count.

    Args:
        index: Zero-based array index.
        count: Number of samples in the frozen plan.

    Returns:
        Slurm counts, observed affinity and the source of the CPU budget.

    Raises:
        ValueError: Invalid index, ambiguous allocation or insufficient CPUs.
    """
    if index not in range(count):
        raise ValueError(f"Invalid array index {index}, expected 0 to {count - 1}")
    per_task = os.environ.get("SLURM_CPUS_PER_TASK")
    on_node = os.environ.get("SLURM_CPUS_ON_NODE")
    tasks = os.environ.get("SLURM_NTASKS", "1")
    nodes = os.environ.get("SLURM_JOB_NUM_NODES", "1")
    affinity = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    detail = (
        f"array index {index}, SLURM_CPUS_PER_TASK={per_task}, SLURM_CPUS_ON_NODE={on_node}, "
        f"tasks={tasks}, nodes={nodes}, affinity={affinity}, screen threads={CPUS}"
    )
    LOG.info("CPU allocation for %s", detail)
    if tasks != "1" or nodes != "1":
        raise ValueError(f"Expected one task on one node. {detail}")
    counts = [value for value in (per_task, on_node) if value is not None]
    if not counts or any(not value.isdecimal() or int(value) < CPUS for value in counts):
        raise ValueError(f"Need a CPU allocation of at least {CPUS}. {detail}")
    if affinity is not None and affinity < CPUS:
        raise ValueError(f"CPU affinity allows fewer than {CPUS} workers. {detail}")
    return {
        "slurm_cpus_per_task": int(per_task) if per_task else "",
        "slurm_cpus_on_node": int(on_node) if on_node else "",
        "allowed_cpus": affinity if affinity is not None else "",
        "budget_cpus": int(on_node or per_task),
        "budget_source": "SLURM_CPUS_ON_NODE" if on_node else "SLURM_CPUS_PER_TASK",
    }


def pair(*, work: Path, plan: dict, index: int) -> None:
    """Measure one sample in a private attempt directory and publish matching results.

    Args:
        work: Benchmark output root for the selected mode.
        plan: Verified snapshot record.
        index: Slurm array index.

    Returns:
        None. A mismatch retains diagnostics and prevents a success marker.
    """
    grant = allocation(index=index, count=len(plan["runs"]))
    root = Path(plan["root"])
    source = root / "benchmark_results_v7"
    row = plan["runs"][index]
    sample, reads = row["sample"], int(row["reads"])
    home = work / sample
    home.mkdir(exist_ok=True)
    with (home / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (home / "pass.json").exists():
            raise ValueError(f"{sample} has a committed result.")
        attempt = Path(tempfile.mkdtemp(prefix=f"job_{os.environ['SLURM_JOB_ID']}_", dir=home))
        save(path=home / "latest.json", record={"attempt": attempt.name})
        previous = None
        if plan["mode"] == "reuse" or (source / sample / "ks/complete.json").is_file():
            # Avoid discovering incomplete archived results after a long timed screen.
            previous = historical(source=source, sample=sample, reads=reads)
        LOG.info("%s verifying input MD5 and panel SHA-256 outside the timed screen", sample)
        if (
            digest(path=source / "plan.json") != plan["v7_plan_sha256"]
            or digest(path=source / "ks" / PANEL) != plan["panel_sha256"]
            or digest(path=source / "inputs" / f"{sample}.fastq.gz", kind="md5") != row["md5"]
        ):
            raise ValueError(f"Input, panel or v7 plan changed for {sample}")
        env = environment(root=root)
        cpu = platform.machine()
        if Path("/proc/cpuinfo").is_file():
            cpu = next(
                (
                    line.partition(":")[2].strip()
                    for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")
                ),
                cpu,
            )
        order = ["fast"]
        if plan["mode"] == "paired":
            order = ["original", "fast"] if index % 2 == 0 else ["fast", "original"]
        measured = []
        for position, method in enumerate(order, 1):
            folder = attempt / method
            folder.mkdir()
            args = options(source=source, sample=sample, folder=folder)
            argv = [
                str(root / "ks_environment/bin/python"),
                "-I",
                "-B",
                str(HERE),
                "--screen-" + method,
                *args,
            ]
            LOG.info(
                "%s starting %s (%d/%d) on %s",
                sample,
                method,
                position,
                len(order),
                socket.gethostname(),
            )
            record = {
                "method": method,
                "order": position,
                "host": socket.gethostname(),
                "job": os.environ["SLURM_JOB_ID"],
                "python": platform.python_version(),
                "numpy": version("numpy"),
                "cpu_model": cpu,
                **grant,
                "kernel": platform.release(),
                "array_id": os.environ.get("SLURM_ARRAY_JOB_ID", ""),
                "array_index": index,
                "pigz": shutil.which("pigz", path=env["PATH"]),
                "argv": argv,
                "screen_arguments": [*args, "--fast_exact"] if method == "fast" else args,
                "start_utc": datetime.now(timezone.utc).isoformat(),
            }
            record.update(measure(argv=argv, env=env, folder=folder))
            budget = int(grant["budget_cpus"])
            record["allocated_core_hours"] = budget * record["wall_s"] / 3600
            record["cpu_efficiency_pct"] = 100 * record["cpu_s"] / record["wall_s"] / budget
            save(path=folder / "metrics.json", record=record)
            if record["exit"]:
                raise RuntimeError(f"Exit {record['exit']}. See {folder / 'console.log'}")
            record.update(outputs(folder=folder, reads=reads))
            record["output_bytes"] = sum(
                p.stat().st_size
                for p in folder.iterdir()
                if p.is_file() and p.name not in {"metrics.json", "console.log"}
            )
            save(path=folder / "metrics.json", record=record)
            measured.append(record)
            LOG.info(
                "%s %s %.2f wall seconds, %.2f CPU seconds, %.1f MiB peak RSS",
                sample,
                method,
                record["wall_s"],
                record["cpu_s"],
                record["peak_rss_mib"],
            )
        if previous is not None:
            measured.append(previous)
        checks = compare(records=measured)
        table(path=attempt / "agreement.tsv", rows=checks)
        if not all(item["equal"] for item in checks):
            raise ValueError(f"Output discrepancy. Inspect {attempt / 'agreement.tsv'}")
        save(
            path=home / "pass.json",
            record={
                "sample": sample,
                "attempt": attempt.name,
                "plan": digest(path=work / "plan.json"),
                "results": measured,
            },
        )
        LOG.info("PASS %s. All nine TSV files and the total hit count match.", sample)


def summarise(*, work: Path, plan: dict) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """Recheck finished outputs and summarise measurements in manifest order.

    Args:
        work: Benchmark root.
        plan: Immutable input record.

    Returns:
        Paired comparisons, individual resource measurements, agreement and profiles.
    """
    comparisons, resources, checks, profiles = [], [], [], []
    key = digest(path=work / "plan.json")
    control = "original" if plan["mode"] == "paired" else "v7"
    for row in plan["runs"]:
        sample, reads, bases = row["sample"], int(row["reads"]), int(row["bases"])
        saved = load(path=work / sample / "pass.json")
        if saved["sample"] != sample or saved["plan"] != key:
            raise ValueError(f"Stale results for {sample}")
        methods = {r["method"]: r for r in saved["results"]}
        if control not in methods or "fast" not in methods:
            raise ValueError(f"Missing screen in {sample}")
        for name, r in methods.items():
            if name != "v7":
                folder = work / sample / saved["attempt"] / name
                if (
                    r != load(path=folder / "metrics.json")
                    or r["exit"] != 0
                    or any(
                        r[k] != value for k, value in outputs(folder=folder, reads=reads).items()
                    )
                ):
                    raise ValueError(f"Changed output for {sample} {name}")
            else:
                source = Path(plan["root"]) / "benchmark_results_v7"
                if r != historical(source=source, sample=sample, reads=reads):
                    raise ValueError(f"Changed historical output for {sample}")
            resources.append(
                {
                    "sample": sample,
                    "method": name,
                    "threads": CPUS,
                    "reads": reads,
                    "bases": bases,
                    **{
                        k: r.get(k, "")
                        for k in (
                            "order",
                            "job",
                            "host",
                            "cpu_model",
                            "allowed_cpus",
                            "slurm_cpus_per_task",
                            "slurm_cpus_on_node",
                            "budget_cpus",
                            "budget_source",
                            "worker_utilisation_pct",
                            "worker_hours",
                            "numpy",
                            "python",
                            "start_utc",
                            "wall_s",
                            "cpu_s",
                            "user_s",
                            "system_s",
                            "mean_cores",
                            "cpu_efficiency_pct",
                            "allocated_core_hours",
                            "peak_rss_mib",
                            "input_blocks",
                            "output_blocks",
                            "output_bytes",
                            "hits",
                        )
                    },
                    "screen_s": r["profile"]["screen_records"],
                    "reads_per_s": reads / r["wall_s"],
                    "mbases_per_s": bases / r["wall_s"] / 1e6,
                }
            )
            profiles.extend(
                {"sample": sample, "method": name, "stage": stage, "seconds": seconds}
                for stage, seconds in r["profile"].items()
            )
        agreement = compare(records=saved["results"])
        if not all(item["equal"] for item in agreement):
            raise ValueError(f"Invalid comparison for {sample}")
        checks.extend({"sample": sample, **item} for item in agreement)
        a, b = methods[control], methods["fast"]
        if control == "original" and (a["host"] != b["host"] or a["job"] != b["job"]):
            raise ValueError("Paired measurements must share an allocation.")
        comparisons.append(
            {
                "sample": sample,
                "platform": row["platform"],
                "comparator": control,
                "v7_checked": "v7" in methods,
                "original_wall_s": a["wall_s"],
                "fast_wall_s": b["wall_s"],
                "wall_speedup": a["wall_s"] / b["wall_s"],
                "screen_speedup": a["profile"]["screen_records"] / b["profile"]["screen_records"],
                "original_cpu_s": a.get("cpu_s", ""),
                "fast_cpu_s": b["cpu_s"],
                "original_peak_mib": a.get("peak_rss_mib", ""),
                "fast_peak_mib": b["peak_rss_mib"],
                "agreement": "PASS",
            }
        )
    return comparisons, resources, checks, profiles


def render(*, plan: dict, rows: list[dict]) -> str:
    """Render a standalone HTML summary with units and explicit comparison labels.

    Args:
        plan: Original speed plan.
        rows: Verified results, one per public run.

    Returns:
        A complete offline report.
    """
    ratio = sum(r["original_wall_s"] for r in rows) / sum(r["fast_wall_s"] for r in rows)
    paired = plan["mode"] == "paired"
    note = (
        "Each pair ran sequentially on the same node. The first method alternated by sample."
        if paired
        else "Historical v7 wall times are shown. Hardware and load may differ. "
        "The original jobs did not measure screen-only CPU time or peak memory."
    )
    body = []
    for row in rows:
        values = [
            html.escape(row["sample"]),
            row["platform"],
            f"{row['original_wall_s'] / 3600:.3f}",
            f"{row['fast_wall_s'] / 3600:.3f}",
            f"{row['wall_speedup']:.2f}×",
            f"{row['original_cpu_s'] / 3600:.3f}" if paired else "—",
            f"{row['fast_cpu_s'] / 3600:.3f}",
            f"{row['original_peak_mib'] / 1024:.2f}" if paired else "—",
            f"{row['fast_peak_mib'] / 1024:.2f}",
            "Yes" if row["v7_checked"] else "—",
        ]
        body.append("<tr>" + "".join(f"<td>{v}</td>" for v in values) + "</tr>")
    return f"""<!doctype html><html lang="en-GB"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>KmerSutra | Exact screening</title><style>
body{{font:16px/1.55 system-ui;color:#132f3e;max-width:1150px;margin:4vw auto;padding:0 20px}}
h1{{line-height:1.1;letter-spacing:-.03em}}h2,small{{color:#10645c}}section{{overflow:auto}}
table{{font-variant-numeric:tabular-nums;border-collapse:collapse;text-align:right;width:100%}}
td,th{{border-bottom:1px solid #cadbdc;padding:10px}}td:first-child,th:first-child{{text-align:left}}
th{{background:#143951;color:white}}tr:nth-child(even){{background:#eff7f6}}
td:nth-child(5){{color:#10645c;font-weight:bold}}code{{overflow-wrap:anywhere}}</style>
<small>KmerSutra · Exact matching · {html.escape(plan["mode"])}</small>
<h1>Full-file screening performance</h1><h2>{ratio:.2f}× ratio of summed elapsed times</h2>
<p>All {len(rows)} comparisons passed. Nine output tables and the total hit count agreed
for each sample. {note}</p><section><table>
<thead><tr><th>Sample</th><th>Platform</th><th>Original<br>hours</th><th>Fast<br>hours</th>
<th>Ratio</th><th>Original<br>CPU h</th><th>Fast<br>CPU h</th><th>Original<br>peak GiB</th>
<th>Fast<br>peak GiB</th><th>Checked<br>against v7</th></tr></thead>
<tbody>{"".join(body)}</tbody></table></section>
<p>Ratios divide original by fast wall time. A value above 1 favours the accelerated
screen. The sum describes separate sample runtimes and excludes queueing and input checks.
Each timed command includes panel loading, reading, screening, aggregation and reporting.</p>
<p>Peak memory is the largest individual process RSS observed by Linux for the command.
Full read-level hit export was disabled in both versions. Agreement covers the saved
scientific tables and total hit count. These timings cannot establish classification accuracy.</p>
<p>Candidate commit <code>{html.escape(plan["commit"])}</code></p></html>"""


def report(*, work: Path, plan: dict) -> None:
    """Release a portable results archive only if all four comparisons succeed.

    Args:
        work: Output root.
        plan: Verified plan for this run.

    Returns:
        None. All summary files become visible together.
    """
    summary, resources, checks, profiles = summarise(work=work, plan=plan)
    target = work / "results"
    with tempfile.TemporaryDirectory(dir=work) as scratch:
        out = Path(scratch) / "results"
        out.mkdir()
        for name, data in (
            ("summary", summary),
            ("resources", resources),
            ("agreement", checks),
            ("profile", profiles),
        ):
            table(path=out / f"{name}.tsv", rows=data)
        (out / "index.html").write_text(render(plan=plan, rows=summary), encoding="utf-8")
        archive = out / "speed_evidence.zip"
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as zipped:
            for item in sorted(out.iterdir()):
                if item != archive:
                    zipped.write(item, item.name)
            zipped.write(work / "plan.json", "plan.json")
            for name in SAMPLES:
                zipped.write(work / name / "pass.json", f"records/{name}.json")
            for name in (
                SCRIPT,
                DESIGN,
                Path("kmersutra/fast_exact.py"),
                Path("kmersutra/screen_reads.py"),
                Path("kmersutra/cli/screen_reads_for_clade_kmers.py"),
            ):
                zipped.write(work / "source" / name, f"source/{name}")
        save(path=out / "complete.json", record={"sha256": digest(path=archive)})
        out.rename(target)
    LOG.info("Verified all samples. Results in %s", target / archive.name)


def active(*, root: Path, work: Path) -> list[str]:
    """Identify any previous array using this location and active v7 screens.

    Args:
        root: Existing project root.
        work: Private directory selected for this benchmark.

    Returns:
        Slurm parent IDs to wait for. Refuses duplicate submissions.
    """
    listing = subprocess.check_output(
        ["squeue", "--noheader", f"--user={os.getuid()}", "--format=%i|%j|%Z"],
        text=True,
        timeout=30,
    )
    waits = set()
    for line in listing.splitlines():
        job, name, cwd = [v.strip() for v in line.split("|", 2)]
        if name in {"KS_match", "KS_metrics"} and Path(cwd).resolve() == work:
            raise RuntimeError(f"{name} {job} already queued. Use --check.")
        if name == "KS_analyse" and Path(cwd).resolve() == root:
            ident = job.split("_")[0]
            if not ident.isdecimal():
                raise ValueError(f"Unexpected job ID {ident}")
            waits.add(ident)
    return sorted(waits)


def submit(
    *, root: Path, work: Path, mode: str, parallel: int, now: bool, checkout: Path | None = None
) -> None:
    """Queue a resumable sample array and a report dependent on its success.

    Args:
        root: Existing project.
        work: Isolated output directory.
        mode: Paired remeasurement or reuse of archived timings.
        parallel: Maximum number of simultaneous samples.
        now: Allow the paired measurement to overlap the original analysis.
        checkout: Optional path to a separate committed candidate checkout.

    Returns:
        None. Saves each accepted ID even if the next submission fails.
    """
    if work.is_symlink() or work.parent.is_symlink():
        raise ValueError("Please use a separate, non-symlink benchmark output directory.")
    work.mkdir(parents=True, exist_ok=True)
    with (work / ".submit.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        waits = active(root=root, work=work)
        if (work / "results").exists():
            raise ValueError("A report already exists. Use --check or choose a new --name.")
        if mode == "reuse" and not waits:
            for sample in SAMPLES:
                if not (root / "benchmark_results_v7" / sample / "ks/complete.json").is_file():
                    raise ValueError(f"No completed v7 comparator for {sample}. Use paired mode.")
        environment(root=root)
        plan = snapshot(work=work, root=root, mode=mode, checkout=checkout)
        key = digest(path=work / "plan.json")
        missing = [
            str(i) for i, name in enumerate(SAMPLES) if not (work / name / "pass.json").exists()
        ]
        jobs = {}
        history = work / "logs" / f"jobs_{time.time_ns()}.json"
        LOG.info("Candidate %s. Speed plan %s", plan["commit"], key)
        LOG.info("Working directory %s", work)
        for step in ["KS_match", "KS_metrics"] if missing else ["KS_metrics"]:
            match = step == "KS_match"
            command = [
                "sbatch",
                "--parsable",
                "--account=barton",
                "--partition=barton",
                f"--chdir={work}",
                f"--job-name={step}",
                "--nodes=1",
                "--ntasks=1",
                f"--cpus-per-task={CPUS if match else 1}",
                f"--mem={MEMORY if match else '4G'}",
                f"--time={WALL if match else '01:00:00'}",
                f"--output={work}/logs/%x_%A_%a.out",
                f"--error={work}/logs/%x_%A_%a.err",
            ]
            if match:
                command.append(f"--array={','.join(missing)}%{parallel}")
                if waits and not now:
                    dep = "afterok" if mode == "reuse" else "afterany"
                    command.extend(
                        [f"--dependency={dep}:" + ":".join(waits), "--kill-on-invalid-dep=yes"]
                    )
                    LOG.info("Waiting for previous analysis %s before timing.", ",".join(waits))
            elif jobs:
                command.extend(
                    ["--dependency=afterok:" + jobs["KS_match"], "--kill-on-invalid-dep=yes"]
                )
            args = [
                str(root / "ks_environment/bin/python"),
                "-I",
                "-B",
                str(work / "source" / SCRIPT),
                "--worker" if match else "--collect",
                "--key",
                key,
            ]
            command.append("--wrap=exec " + shlex.join(args))
            job = subprocess.check_output(command, text=True).strip().split(";")[0]
            if not job.isdecimal():
                raise RuntimeError(f"Unexpected sbatch response {job!r}. Inspect squeue.")
            jobs[step] = job
            save(path=history, record=jobs)
            LOG.info("%s %s", step, job)


def status(*, work: Path) -> None:
    """Show Slurm states, current screening progress and verified final results.

    Args:
        work: Selected speed run.

    Returns:
        None. Does not trigger submissions.
    """
    listing = max((work / "logs").glob("jobs_*.json"), default=None)
    if not listing:
        raise FileNotFoundError(f"No submission in {work}. Check --mode and --name.")
    jobs = load(path=listing)
    LOG.info("Jobs %s", jobs)
    try:
        LOG.info(
            "\n%s",
            subprocess.check_output(
                [
                    "sacct",
                    "-X",
                    "--parsable2",
                    "--jobs=" + ",".join(jobs.values()),
                    "--format=JobID%28,JobName,State%30,ExitCode,Elapsed,ReqCPUS,AllocCPUS,NodeList",
                ],
                text=True,
                timeout=20,
            ).strip(),
        )
    except (OSError, subprocess.SubprocessError) as exc:
        LOG.warning("Accounting unavailable. %s", exc)
    for sample in SAMPLES:
        home = work / sample
        if (home / "pass.json").exists():
            data = load(path=home / "pass.json")
            LOG.info(
                "%s PASS %s",
                sample,
                " | ".join(f"{r['method']} {r['wall_s']:.1f} s" for r in data["results"]),
            )
        elif (home / "latest.json").exists():
            attempt = home / load(path=home / "latest.json")["attempt"]
            for log in sorted(attempt.glob("*/console.log")):
                with log.open("rb") as stream:
                    stream.seek(max(0, log.stat().st_size - 4096))
                    lines = stream.read().decode(errors="replace").splitlines()
                LOG.info(
                    "%s %s %s", sample, log.parent.name, lines[-1][:300] if lines else "Starting"
                )
            LOG.info("Open attempt %s", attempt)
        else:
            LOG.info("%s waiting", sample)
    for name, job in jobs.items():
        for log in sorted((work / "logs").glob(f"{name}_{job}_*.err")):
            tail = log.read_text(errors="replace").strip().splitlines()
            if tail and ("Error" in tail[-1] or "ERROR" in tail[-1]):
                LOG.error("%s | %s", log, tail[-1])
    if "KS_metrics" not in jobs:
        LOG.warning("No report job recorded. Resubmit after the array leaves the queue.")
    stamp = work / "results/complete.json"
    if stamp.is_file():
        archive = stamp.parent / "speed_evidence.zip"
        if digest(path=archive) != load(path=stamp)["sha256"]:
            raise ValueError("Speed archive failed its checksum.")
        LOG.info("Verified speed report %s", archive)
        print((stamp.parent / "summary.tsv").read_text())


def main(*, argv: list[str] | None = None) -> None:
    """Dispatch named submission, progress and Slurm operations.

    Args:
        argv: Named arguments, defaulting to the current command.

    Returns:
        None. Failed checks propagate to the scheduler.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--submit", action="store_true")
    group.add_argument("--check", action="store_true")
    group.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    group.add_argument("--collect", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--key", help=argparse.SUPPRESS)
    parser.add_argument("--mode", choices=("paired", "reuse"), default="paired")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Original project directory")
    parser.add_argument("--checkout", type=Path, help="Use a separate clean candidate Git checkout")
    parser.add_argument("--name", help="Separate run name, defaults to the mode")
    parser.add_argument("--parallel", type=int, choices=range(1, 5), default=4)
    parser.add_argument(
        "--now", action="store_true", help="Allow overlap with ongoing v7 in paired mode"
    )
    args = parser.parse_args(argv)
    if args.worker or args.collect:
        work = Path.cwd().resolve()
        plan = verify(work=work, key=args.key)
        if args.worker:
            pair(work=work, plan=plan, index=int(os.environ["SLURM_ARRAY_TASK_ID"]))
        else:
            report(work=work, plan=plan)
        return
    name = args.name or args.mode
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", name):
        parser.error("Use a simple run name without slashes.")
    root = args.root.resolve()
    work = root / "benchmark_speed" / name
    if args.check:
        status(work=work)
    else:
        if args.now and args.mode != "paired":
            parser.error("--now is for paired runs only.")
        if not sys.platform.startswith("linux"):
            parser.error("Submit on the Linux cluster to measure RSS in Linux units.")
        if Path(sys.prefix).resolve() != (root / "ks_environment").resolve():
            parser.error("Use ks_environment/bin/python -I from the project directory.")
        submit(
            root=root,
            work=work,
            mode=args.mode,
            parallel=args.parallel,
            now=args.now,
            checkout=args.checkout,
        )


if __name__ == "__main__":
    if sys.argv[1:2] in (["--screen-fast"], ["--screen-original"]):
        screen(fast=sys.argv[1] == "--screen-fast")
    else:
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
        main()
