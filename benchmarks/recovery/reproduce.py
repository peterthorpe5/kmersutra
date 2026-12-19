"""Replay the fixed reporting comparison on archived public mock summaries."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

LOG = logging.getLogger(__name__)
V7 = {"SRR13128014", "ERR3152366", "SRR13128013", "SRR13128012"}
FULL = "SRR9328980"
DEPTHS = (1, 5, 10, 25)
SINGLE = {f"{FULL}_single_k_{k}" for k in (51, 77, 101, 151)}
SUBSETS = {
    f"{FULL}_depth_p{pct * 10000:06d}_seed_{seed}" for pct in DEPTHS for seed in (1001, 1002, 1003)
}
MULTI = V7 | {FULL} | SUBSETS
RULES = {
    "lineage_aware",
    "conservative",
    "legacy",
    "strict",
    "genus_review",
    "initial",
    "marker_count",
    "length_control",
}


def read(*, path: Path) -> list[dict[str, str]]:
    """Read a non-empty UTF-8 TSV or gzip TSV.

    Args:
        path: Requested file in the benchmark or result directory.

    Returns:
        Complete rows keyed by the unique column labels.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t", strict=True)
        rows = list(table)
        keys = table.fieldnames or []
    if (
        not rows
        or len(keys) != len(set(keys))
        or any(None in r or None in r.values() for r in rows)
    ):
        raise ValueError(f"Malformed table {path}")
    return rows


def check_files(*, data: Path) -> None:
    """Check fixed inputs against the digest list supplied with the code.

    Args:
        data: Directory of aggregate tables. No sequence files are needed.

    Returns:
        None. A different release or a changed file raises ValueError.
    """
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / "inputs.json").read_text(encoding="utf-8"))
    for name, digest in manifest.items():
        if name != Path(name).name or not name:
            raise ValueError("Invalid path in input manifest")
        path = (root if name == "plan.json" else data) / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected contents for {name}")


def verify(*, data: Path, result: Path) -> dict:
    """Check the original decisions and all fixed v7 control memberships.

    Args:
        data: Directory of verified inputs and reference decisions.
        result: Temporary comparison from kmersutra-review.

    Returns:
        Counts of verified primary rows, libraries and reported sets.
    """
    records = read(path=result / "decisions.tsv")
    by_pair = {(r["sample_id"], r["species_name"]): r for r in records}
    if (
        len(by_pair) != 6897
        or len(records) != len(by_pair)
        or {s for s, n in by_pair} != MULTI | SINGLE
    ):
        raise ValueError("Missing, duplicate or unexpected species rows")
    checks = read(path=data / "original.tsv.gz")
    checked = set()
    for row in checks:
        key = (row["sample_id"], row["species_name"])
        if key in checked or key not in by_pair or any(row[k] != by_pair[key][k] for k in row):
            raise ValueError(f"Original decision differs for {key}")
        checked.add(key)
    if len(checked) != 5375 or checked != {key for key in by_pair if key[0] in MULTI}:
        raise ValueError("Incomplete archive comparison")
    sets = set()
    for row in read(path=data / "controls.tsv"):
        sample, rule = row["sample_id"], row["rule"]
        covered = sorted(n for (s, n), r in by_pair.items() if s == sample and r[rule] == "1")
        if "|".join(covered) != row["reported_names"] or (sample, rule) in sets:
            raise ValueError(f"Changed control set for {sample} and {rule}")
        sets.add((sample, rule))
    if sets != {(s, r) for s in V7 for r in ("lineage_aware", "conservative", "strict")}:
        raise ValueError("Incomplete v7 controls")
    return {
        "original_decisions": len(checked),
        "v7_controls": len(sets),
        "library_tables": len(MULTI | SINGLE),
        "input_rows": len(records),
        "single_length_rows_excluded_from_parity": len(records) - len(checked),
    }


def summarise(*, result: Path) -> None:
    """Save the depth study and common single-length comparison separately.

    Args:
        result: Temporary report directory that passed the original call checks.

    Returns:
        None. Writes depth.tsv and lengths.tsv without pooling biological replicates.
    """
    summaries = read(path=result / "summary.tsv")
    by_pair = {(r["sample_id"], r["rule"]): r for r in summaries}
    if len(summaries) != len(by_pair) or set(by_pair) != {
        (s, r) for s in MULTI | SINGLE for r in RULES
    }:
        raise ValueError("Expected eight rules for every complete library or subset")
    with (result / "depth.tsv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "depth_pct",
                "rule",
                "subsets",
                "recovered_median",
                "recovered_min",
                "recovered_max",
                "additional_median",
                "additional_min",
                "additional_max",
            ]
        )
        for pct in (*DEPTHS, 100):
            names = (
                [FULL] if pct == 100 else sorted(s for s in SUBSETS if f"p{pct * 10000:06d}_" in s)
            )
            for rule in sorted(RULES):
                row = [pct, rule, len(names)]
                for col in ("recovered", "additional"):
                    vals = [int(by_pair[s, rule][col]) for s in names]
                    row.extend([median(vals), min(vals), max(vals)])
                writer.writerow(row)
    with (result / "lengths.tsv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "length", "rule", "panel_species", "recovered", "additional"])
        for name in [FULL, *sorted(SINGLE, key=lambda n: int(n.rsplit("_", 1)[1]))]:
            entry = by_pair[name, "length_control"]
            writer.writerow(
                [
                    name,
                    "all" if name == FULL else name.rsplit("_", 1)[1],
                    "length_control",
                    entry["panel_species"],
                    entry["recovered"],
                    entry["additional"],
                ]
            )


def main(*, argv: list[str] | None = None) -> None:
    """Execute a fully offline benchmark from immutable summaries.

    Args:
        argv: Named flags, or None to parse the command line.

    Returns:
        None. The output is published only if all parity checks pass.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument(
        "--launcher",
        type=Path,
        help="Optional portable KS_review.pyz instead of the installed command",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(format="%(levelname)s %(message)s", level=logging.INFO)
    out = args.out_dir
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"Choose a fresh directory instead of {out}")
    check_files(data=args.data)
    cmd = [sys.executable, "-I"]
    if args.launcher is not None:
        cmd.append(str(args.launcher.resolve(strict=True)))
    else:
        cmd.extend(["-m", "kmersutra.cli.review"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as folder:
        result = Path(folder) / "review"
        subprocess.run(
            [
                *cmd,
                "--evidence",
                str(args.data / "evidence.tsv.gz"),
                "--truth",
                str(args.data / "truth.tsv"),
                "--out-dir",
                str(result),
            ],
            check=True,
        )
        check_files(data=args.data)
        counts = verify(data=args.data, result=result)
        summarise(result=result)
        counts["sha256"] = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(result.iterdir())
        }
        (result / "verified.json").write_text(
            json.dumps(counts, sort_keys=True, indent=2) + "\n", encoding="utf-8"
        )
        if out.exists() or out.is_symlink():
            raise FileExistsError(f"Output appeared during the study at {out}")
        result.rename(out)
    LOG.info(
        "Verified %d original decisions and %d v7 controls. Open %s",
        counts["original_decisions"],
        counts["v7_controls"],
        out / "index.html",
    )


if __name__ == "__main__":
    main()
