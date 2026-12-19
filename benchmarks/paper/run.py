"""Resume matched public mock comparisons from an isolated checkout on Dundee."""

from __future__ import annotations

import argparse
import fcntl
import json
import logging
import os
import shlex
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "independent"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from indexes import build
from inputs import STUDIES, layout, reference
from outcomes import publish
from screens import KS_FILES, OUTPUTS, analyse, count_input
from support import digest, environments, records, stage

from kmersutra import __version__

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LOG = logging.getLogger("paper")
STEPS = ("build", "analyse", "report")


def configure(*, threads: int) -> None:
    """Keep the original tools and new checkout separate and cap application threads.

    Args:
        threads: Requested application budget, even when Slurm allocates extra cores.

    Returns:
        None. Updates this process and children only.
    """
    if not 1 <= threads <= 8:
        raise ValueError("Use 1 to 8 application threads")
    prefix = Path(sys.prefix)
    os.environ.update(
        KS_ENV=str(prefix),
        PATH=str(prefix / "bin") + os.pathsep + os.environ["PATH"],
        OMP_NUM_THREADS=str(threads),
        OMP_THREAD_LIMIT=str(threads),
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        PYTHONNOUSERSITE="1",
    )
    os.environ.pop("PYTHONPATH", None)


def code_hashes() -> dict:
    """Fingerprint the candidate, fixed manifests, relevant UI resources and adapters.

    Returns:
        Repository-relative names and SHA-256 digests, excluding generated outputs.
    """
    paths = [
        *HERE.glob("*.py"),
        *HERE.glob("*.tsv"),
        *(HERE.parent / "independent").glob("*.py"),
        *(REPO / "kmersutra").rglob("*.py"),
        *(REPO / "kmersutra").glob("*.html"),
        HERE.parent / "atcc_msa1003_hifi/truth_manifest.tsv",
        HERE.parent / "public/ERR5396170/zymo_expected.tsv",
    ]
    return {str(p.relative_to(REPO)): digest(path=p) for p in sorted(paths)}


def request(*, args: argparse.Namespace) -> dict:
    """Validate membership and snapshot the study before submission.

    Args:
        args: Parsed study, filesystem and CPU settings.

    Returns:
        Immutable request. Large read checksums and FASTQ audits run on a compute node.
    """
    if not args.study:
        raise ValueError("Supply --study for a new run or resubmission")
    configure(threads=args.threads)
    plan = layout(
        study=args.study,
        project=args.project.resolve(),
        databases=args.databases.resolve(),
        depths=args.depths,
        panel=args.panel,
        genomes=args.genomes,
        taxonomy=args.taxonomy,
        reads=args.reads,
    )
    refs = reference(plan=plan)
    info = {}
    for path in [
        plan["nodes"],
        plan["names"],
        plan["panel"],
        plan["genomes"],
        *(r["path"] for r in refs + plan["runs"]),
    ]:
        stat = Path(path).stat()
        info[path] = [stat.st_size, stat.st_mtime_ns]
    plan.update(
        threads=args.threads,
        software=dict(**environments(), candidate=__version__),
        source=code_hashes(),
        files=info,
        genome_sha256=digest(path=Path(plan["genomes"])),
        panel_sha256=digest(path=Path(plan["panel"])),
    )
    LOG.info(
        "%s | %d genomes | %d input files | %d workers per sample | %s",
        args.study,
        len(refs),
        len(plan["runs"]),
        args.threads,
        plan["panel"],
    )
    return plan


def write_once(*, path: Path, data: dict) -> None:
    """Freeze a plan or require identical contents at restart.

    Args:
        path: New or previously sealed JSON record.
        data: Stable job definition.

    Returns:
        None. Changed inputs require a new work directory.
    """
    if path.exists():
        if json.loads(path.read_text()) != data:
            raise ValueError(f"{path} changed. Choose a fresh --work location.")
        return
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")
    temp.replace(path)


@contextmanager
def lock(*, path: Path):
    """Prevent concurrent writers on the shared filesystem.

    Args:
        path: Stage-specific local lock file under a managed run directory.

    Yields:
        Control while the caller has exclusive access to this stage.
    """
    with path.open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def package(*, root: Path, plan: dict) -> None:
    """Check every sample before packaging aggregate outputs.

    Args:
        root: Locked comparison directory.
        plan: Frozen configuration with input checksums.

    Returns:
        None. Writes a self-contained audit ZIP without reads, local paths or read IDs.
    """
    target = root / "results"
    rows = []
    files = {}
    for run in plan["runs"]:
        folder = root / run["sample"] / "checked"

        stage(folder=folder.parent / "ks", outputs=KS_FILES, action=None)
        stage(folder=folder, outputs=OUTPUTS, action=None)
        audit = json.loads((folder / "audit.json").read_text())
        if audit["plan"] != digest(path=root / "plan.json") or audit["sample"] != run["sample"]:
            raise ValueError("Mismatched result or study plan")
        rows.extend(records(path=folder / "by_sample.tsv"))
        for name in OUTPUTS:
            files[run["sample"] + "/" + name] = folder / name
        files[run["sample"] + "/profile_timing.tsv"] = folder.parent / "ks/profile_timing.tsv"
    public = {
        k: plan[k]
        for k in (
            "source",
            "software",
            "study",
            "threads",
            "genome_sha256",
            "panel_sha256",
            "taxonomy_sha256",
        )
    }
    public["runs"] = [{k: v for k, v in r.items() if k != "path"} for r in plan["runs"]]
    target.mkdir(exist_ok=True)
    publish(dest=target, rows=rows)
    for name in ("by_sample.tsv", "summary.tsv", "reference.tsv"):
        files[name] = target / name
    files["inventory.tsv"] = root / "shared/inventory.tsv"
    saved = json.loads((root / "shared/complete.json").read_text())
    if digest(path=files["inventory.tsv"]) != saved["inventory.tsv"]:
        raise ValueError("Reference inventory changed before packaging")
    public["members"] = {name: digest(path=p) for name, p in files.items()}
    temp = target / "evidence.tmp"
    with ZipFile(temp, "w", compression=ZIP_DEFLATED) as archive:
        archive.writestr("manifest.json", json.dumps(public, sort_keys=True, indent=2) + "\n")
        for name, file in files.items():
            archive.write(file, name)
    with ZipFile(temp) as archive:
        if archive.testzip() is not None:
            raise ValueError("Damaged output ZIP")
    temp.replace(target / "evidence.zip")
    LOG.info("Complete. Retrieve %s", target / "evidence.zip")


def worker(*, root: Path, step: str, index: int) -> None:
    """Execute a single dependency stage with fail-closed input and CPU checks.

    Args:
        root: Existing isolated study directory.
        step: build, analyse or report.
        index: Zero-based Slurm array element for analysis.

    Returns:
        None. Build records are frozen before native tools run.
    """
    base = json.loads((root / "request.json").read_text())
    threads = base["threads"] if step != "report" else 1
    configure(threads=threads)
    if step not in STEPS or not 0 <= index < len(base["runs"]):
        raise ValueError("Invalid step or array index")
    for name in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"):
        if name in os.environ and int(os.environ[name]) < threads:
            raise ValueError(
                f"Insufficient allocation for {threads} workers: {name}={os.environ[name]}"
            )
    if base["source"] != code_hashes() or base["software"] != dict(
        **environments(), candidate=__version__
    ):
        raise ValueError("Source or environment changed since submission")
    for name, signature in base["files"].items():
        stat = Path(name).stat()
        if [stat.st_size, stat.st_mtime_ns] != signature:
            raise ValueError(f"Input changed since submission: {name}")
    with lock(path=root / f".{step}_{index}.lock"):
        if step == "build":
            plan = json.loads(json.dumps(base))
            for run in plan["runs"]:
                path = Path(run["path"])
                LOG.info("Checking %s before timing", run["sample"])
                run.update(
                    sha256=digest(path=path), bases=count_input(path=path, total=run["reads"])
                )
            plan["taxonomy_sha256"] = {k: digest(path=Path(plan[k])) for k in ("nodes", "names")}
            write_once(path=root / "plan.json", data=plan)
            build(root=root, plan=plan)
            return
        plan = json.loads((root / "plan.json").read_text())
        if (
            any(plan[k] != v for k, v in base.items() if k != "runs")
            or [{k: r[k] for k in ("sample", "path", "reads")} for r in plan["runs"]]
            != base["runs"]
        ):
            raise ValueError("Plan and submission disagree")
        if step == "analyse":
            build(root=root, plan=plan, verify=True)
            analyse(root=root, plan=plan, run=plan["runs"][index])
        else:
            stage(
                folder=root / "results",
                outputs=["evidence.zip", "summary.tsv", "reference.tsv", "by_sample.tsv"],
                action=lambda: package(root=root, plan=plan),
            )


def status(*, root: Path) -> list[str]:
    """Show scheduler states, completion records and last log entries.

    Args:
        root: Existing run directory.

    Returns:
        Job IDs for the latest submission, or an empty list for local runs.
    """
    jobs = sorted((root / "logs").glob("jobs_*.tsv"))
    ids = []
    if jobs:
        ids = [r["job_id"] for r in records(path=jobs[-1])]
        if ids:
            subprocess.run(
                [
                    "sacct",
                    "-X",
                    "-P",
                    "-j",
                    ",".join(ids),
                    "--format=JobID,JobName,State,ExitCode,Elapsed,ReqCPUS,AllocCPUS",
                ],
                check=False,
            )
        for number in ids:
            for log in sorted((root / "logs").glob(f"*_{number}_*.err")):
                with log.open("rb") as handle:
                    handle.seek(max(0, log.stat().st_size - 4096))
                    LOG.info(
                        "%s | %s", log.name, handle.read().decode(errors="replace").strip()[-350:]
                    )
    plan = json.loads((root / "request.json").read_text())
    for r in plan["runs"]:
        folder = root / r["sample"]
        LOG.info(
            "%s | checked=%s | Perseus blocks=%d",
            r["sample"],
            (folder / "checked/complete.json").exists(),
            sum(1 for _ in (folder / "perseus").glob("part_*/complete.json")),
        )
    folder = root / "results"
    if (folder / "complete.json").exists():
        stage(
            folder=folder,
            outputs=["evidence.zip", "summary.tsv", "reference.tsv", "by_sample.tsv"],
            action=None,
        )
        LOG.info("Verified %s", folder / "evidence.zip")
    return ids


def submit(*, root: Path, count: int, args: argparse.Namespace) -> None:
    """Submit the build, bounded sample array and success-dependent report.

    Args:
        root: Absolute work directory with a frozen request.
        count: Number of actual FASTQs for this panel.
        args: Scheduler options and application budget.

    Returns:
        None. The job list is flushed after each acceptance, even on partial failure.
    """
    ids = status(root=root)
    if ids:
        active = subprocess.check_output(
            ["squeue", "-h", "-u", os.environ["USER"], "-o", "%F"], text=True
        )
        if set(ids) & set(active.split()):
            raise ValueError("Earlier jobs are active. Use --check.")
    path = root / "logs" / f"jobs_{time.time_ns()}.tsv"
    prior = ""
    with path.open("x") as handle:
        print("stage\tjob_id", file=handle, flush=True)
        for step in STEPS:
            report = step == "report"
            cmd = [
                "sbatch",
                "--parsable",
                "--export=ALL",
                "--ntasks=1",
                f"--account={args.account}",
                f"--partition={args.partition}",
                f"--cpus-per-task={1 if report else args.threads}",
                "--mem=4G" if report else "--mem=192G",
                "--time=01:00:00" if report else "--time=72:00:00",
                f"--job-name=KP_{step}",
                f"--output={root}/logs/%x_%A_%a.out",
                f"--error={root}/logs/%x_%A_%a.err",
            ]
            if prior:
                cmd.extend([f"--dependency=afterok:{prior}", "--kill-on-invalid-dep=yes"])
            if step == "analyse":
                cmd.append(f"--array=0-{count - 1}%{min(count, args.parallel)}")
            child = [
                sys.executable,
                "-I",
                str(HERE / "run.py"),
                "--work",
                str(root),
                "--stage",
                step,
            ]
            cmd.append("--wrap=exec " + shlex.join(child))
            prior = subprocess.check_output(cmd, text=True).strip().split(";")[0]
            if not prior.isdecimal():
                raise ValueError(f"Unexpected Slurm response {prior}")
            print(step, prior, sep="\t", file=handle, flush=True)
            LOG.info("%s %s", step, prior)


def main(*, argv: list[str] | None = None) -> None:
    """Check, submit, resume or run a matched comparison.

    Args:
        argv: Named options or None for the current command line.

    Returns:
        None. Historical work areas and the existing tool environment are read-only.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    for action in ("preflight", "submit", "local", "check"):
        actions.add_argument("--" + action, action="store_true")
    actions.add_argument("--stage", choices=STEPS, help=argparse.SUPPRESS)
    parser.add_argument("--study", choices=STUDIES)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--project", type=Path, default=Path.cwd().parent)
    parser.add_argument(
        "--databases", type=Path, default=Path.home() / "data/databases/kmersutra_db"
    )
    for name in ("reads", "panel", "genomes", "taxonomy"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--depths", action="store_true")
    parser.add_argument("--account", default="barton")
    parser.add_argument("--partition", default="barton")
    parser.add_argument("--parallel", type=int, choices=range(1, 5), default=2)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    root = args.work.resolve()
    if args.check:
        status(root=root)
        return
    if args.stage:
        worker(root=root, step=args.stage, index=int(os.environ.get("SLURM_ARRAY_TASK_ID", "0")))
        return
    plan = request(args=args)
    if root.is_relative_to(REPO):
        raise ValueError("Keep --work outside the source checkout")
    if root.exists() and not (root / "request.json").is_file() and any(root.iterdir()):
        raise FileExistsError(f"Refusing to use unrelated directory {root}")
    if args.preflight:
        LOG.info("Preflight passed. No submission or output changes.")
        return
    root.mkdir(parents=True, exist_ok=True)
    with lock(path=root / ".submit.lock"):
        write_once(path=root / "request.json", data=plan)
        (root / "logs").mkdir(exist_ok=True)
        if (root / "results/complete.json").exists():
            status(root=root)
            return
        if args.submit:
            submit(root=root, count=len(plan["runs"]), args=args)
        else:
            for step in STEPS:
                for i in range(len(plan["runs"]) if step == "analyse" else 1):
                    worker(root=root, step=step, index=i)


if __name__ == "__main__":
    main()
