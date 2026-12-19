"""File checks, reproducible downloads and restartable benchmark steps."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Iterator, Sequence
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = HERE / "design"
LOG = logging.getLogger("independent")
Row = dict[str, str]


def records(*, path: Path, required: Sequence[str] = ()) -> Iterator[Row]:
    """Read a TSV file without silently discarding malformed data.

    Args:
        path: File with a unique header.
        required: Names that must be present.

    Yields:
        One dictionary of strings per record.
    """
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if not header or set(required) - set(header) or len(header) != len(set(header)):
            raise ValueError(f"Invalid header in {path}. Need {required}, found {header}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Incomplete record in {path} at line {reader.line_num}")
            yield row


def table(*, path: Path, rows: list[dict], fields: Sequence[str] = ()) -> None:
    """Write a UTF-8 TSV by atomic replacement.

    Args:
        path: Output location.
        rows: Records with a consistent schema.
        fields: Explicit header, required if there are no rows.

    Returns:
        None. The complete table is visible after a successful rename.
    """
    columns = list(fields or rows[0])
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            if row.keys() != set(columns):
                raise ValueError(f"Inconsistent columns in {path}")
            writer.writerow(row)
    temp.replace(path)


def digest(*, path: Path, algorithm: str = "sha256") -> str:
    """Hash a file in bounded memory.

    Args:
        path: Input file.
        algorithm: SHA-256, or MD5 for archive checksums.

    Returns:
        Hexadecimal file digest.
    """
    checksum = hashlib.new(algorithm, usedforsecurity=False)
    with path.open("rb") as handle:
        while block := handle.read(4 * 1024 * 1024):
            checksum.update(block)
    return checksum.hexdigest()


def download(*, entry: Row, dest: Path) -> None:
    """Resume a public archive download and verify the compressed bytes.

    Args:
        entry: Locked HTTPS URL, MD5 and optional byte count.
        dest: Permanent path for the verified file.

    Returns:
        None. Unverified transfers cannot become inputs.
    """
    url = entry["url"]
    if not url.startswith(("https://ftp.ncbi.nlm.nih.gov/", "https://ftp.sra.ebi.ac.uk/")):
        raise ValueError(f"Unrecognised archive site for {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(2):
        candidate = dest if dest.exists() else partial
        if candidate == partial:
            LOG.info("Fetching %s", dest.name)
            args = [
                "curl",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--proto",
                "=https",
                "--retry-all-errors",
                "--retry",
                "5",
                "--connect-timeout",
                "45",
                "--speed-limit",
                "1024",
                "--speed-time",
                "180",
                "--continue-at",
                "-",
                "--output",
                str(partial),
                url,
            ]
            result = subprocess.run(args, check=False)
            if result.returncode in {33, 36} and not attempt:
                partial.unlink(missing_ok=True)
                continue
            result.check_returncode()
        size_ok = not entry.get("bytes") or candidate.stat().st_size == int(entry["bytes"])
        if size_ok and digest(path=candidate, algorithm="md5") == entry["md5"]:
            if candidate != dest:
                partial.replace(dest)
            return
        if candidate == dest or attempt:
            raise ValueError(f"Checksum mismatch in {candidate}. Move it aside and fetch again.")
        partial.unlink()


def execute(*, argv: Sequence, folder: Path, name: str) -> None:
    """Run one tool without a shell and save its invocation and timing.

    Args:
        argv: Executable and separate command arguments.
        folder: Step directory for logs and working files.
        name: Unique prefix within this directory.

    Returns:
        None. Failed commands raise an exception with the log location.
    """
    args = list(map(str, argv))
    LOG.info("%s • %s", folder.name, " ".join(args))
    log = folder / f"{name}.log"
    start = time.monotonic()
    child_env = os.environ.copy()
    if (
        Path(args[0]).name == "perseus"
        and sys.platform.startswith("linux")
        and child_env.get("KS_ENV")
    ):
        # Some Linux nodes load an older system libstdc++ before ETE imports SQLite.
        # Restrict the Conda runtime adjustment to the independent Perseus child.
        lib = Path(child_env["KS_ENV"]).resolve() / "lib"
        runtime = [lib / "libgcc_s.so.1", lib / "libstdc++.so.6"]
        if all(path.is_file() for path in runtime):
            previous = child_env.get("LD_PRELOAD", "").split(":")
            child_env["LD_PRELOAD"] = ":".join(
                dict.fromkeys([*map(str, runtime), *filter(None, previous)])
            )
    with log.open("wb") as handle:
        code = subprocess.call(args, cwd=folder, stdout=handle, stderr=handle, env=child_env)
    elapsed = time.monotonic() - start
    (folder / f"{name}.command.json").write_text(
        json.dumps({"argv": args, "seconds": round(elapsed, 3), "exit": code}, indent=2) + "\n"
    )
    if code:
        with log.open("rb") as handle:
            handle.seek(max(0, log.stat().st_size - 1200))
            raise RuntimeError(f"Exit {code}. See {log}\n{handle.read().decode(errors='replace')}")


def stage(*, folder: Path, outputs: Sequence[str], action: Callable[[], None] | None) -> None:
    """Validate a completed step or run it again after an interruption.

    Args:
        folder: Directory owned solely by this workflow.
        outputs: Relative paths to the non-empty files needed downstream.
        action: Producer, or None when an upstream step must already exist.

    Returns:
        None. A completion marker is committed only after all outputs exist.
    """
    stamp = folder / "complete.json"
    if stamp.exists():
        saved = json.loads(stamp.read_text())
        if set(saved) != set(outputs) or any(digest(path=folder / x) != saved[x] for x in outputs):
            raise ValueError(f"Finished files changed in {folder}. Use a fresh work directory.")
        LOG.info("Verified %s", folder)
        return
    if action is None:
        raise FileNotFoundError(f"Missing successful step {folder}")
    folder.mkdir(exist_ok=True, parents=True)
    if any(folder.iterdir()):
        if not (folder / ".incomplete").is_file():
            raise FileExistsError(f"Will not overwrite an unmanaged directory {folder}")
        LOG.warning("Restarting incomplete step %s", folder)
        shutil.rmtree(folder)
        folder.mkdir()
    marker = folder / ".incomplete"
    marker.touch()
    action()
    for rel in outputs:
        if (folder / rel).stat().st_size == 0:
            raise ValueError(f"Empty output {folder / rel}")
    temp = folder / "commit.tmp"
    temp.write_text(json.dumps({rel: digest(path=folder / rel) for rel in outputs}, indent=2))
    temp.replace(stamp)
    marker.unlink()


def environments() -> dict[str, str]:
    """Check software versions and CPU prerequisites.

    Returns:
        Version strings for the four methods, database builder and Python runtime.
    """
    import platform
    from importlib.metadata import version

    versions = {"python": platform.python_version()}
    for tool in [
        "curl",
        "kraken2-build",
        "krakenuniq-build",
        "kmersutra-build-panel",
        "kmersutra-screen",
        "perseus",
        "kraken2",
        "krakenuniq",
        "jellyfish",
    ]:
        if shutil.which(tool) is None:
            raise FileNotFoundError(f"Missing {tool}. Run install.sh and activate its environment.")
    for name, target in {
        "kmersutra": "0.52.0",
        "perseus-metagenomics": "1.2.0",
        "kraken2": "2.1.3",
        "krakenuniq": "1.0.4",
        "jellyfish": "1.1.12",
    }.items():
        if name in {"kmersutra", "perseus-metagenomics"}:
            actual = version(name)
        else:
            text = subprocess.check_output([name, "--version"], stderr=subprocess.STDOUT, text=True)
            actual = text.splitlines()[0].split()[-1]
        if actual != target:
            raise ValueError(f"Need {name} {target}, found {actual}")
        versions[name] = actual
    for dep in ("pandas", "torch", "numpy", "pyarrow", "ete3", "scikit-learn"):
        versions[dep] = version(dep)
    return versions


def freeze(*, root: Path, smoke: bool) -> str:
    """Bind one work directory to its exact inputs, code and software.

    Args:
        root: Independent benchmark directory.
        smoke: Whether this is the synthetic installation check.

    Returns:
        SHA-256 fingerprint of the immutable plan.
    """
    files = sorted(
        [
            *DESIGN.glob("*"),
            *HERE.glob("*.py"),
            *HERE.glob("*.sh"),
            HERE / "environment.yml",
            HERE / "linux-64.lock",
            HERE / "style.css",
        ]
    )
    checksums = {str(p.relative_to(HERE)): digest(path=p) for p in files if p.is_file()}
    expected = json.loads((HERE / "release.json").read_text())
    if expected != checksums:
        raise ValueError("Code or design changed relative to release.json")
    plan = {
        "files": checksums,
        "versions": environments(),
        "smoke": smoke,
        "root": str(root),
        "schema": 1,
    }
    path = root / "plan.json"
    blob = json.dumps(plan, indent=2, sort_keys=True) + "\n"
    if path.exists():
        if path.read_text() != blob:
            raise ValueError("Plan, location or environment changed. Use a fresh directory.")
    else:
        temp = root / "plan.tmp"
        temp.write_text(blob)
        temp.replace(path)
    os.environ.update(
        {
            "CUDA_VISIBLE_DEVICES": "",
            "LC_ALL": "C",
            "MKL_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
        }
    )
    return digest(path=path)
