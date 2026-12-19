"""Re-evaluate the fixed December paper inputs without sequences or new fitting."""

from __future__ import annotations

import argparse
import gzip
import io
import logging
import sys
import tempfile
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "independent"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "recovery"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import reproduce
from compare import PRIMARY
from outcomes import classifiers, publish, reports, score
from support import digest, records

from kmersutra import rescore, review

HERE = Path(__file__).resolve().parent
LOG = logging.getLogger("paper")
INPUTS = {
    "supplement": "cf5e7bc051c6419ec1f73eea28d655c89d9b165edc4c9ea4281e4ff767f48042",
    "pcr": "5812a9cd50d13c062dceb0be58f9e219eccf1b274705087f7208398a57895b2a",
    "v7": "9846f9447ff0d26f749871eff093f191e59b30a939a0bb5f3e13b7a6de3c88d7",
}


def member(*, archive: ZipFile, suffix: str) -> list[dict]:
    """Read a unique TSV member from a previously verified supplement.

    Args:
        archive: Open, hash-checked archive.
        suffix: Unique filename including any gzip extension.

    Returns:
        TSV records as text, without extracting paths from the ZIP.
    """
    (name,) = [n for n in archive.namelist() if n.endswith("/" + suffix) or n == suffix]
    blob = archive.read(name)
    if suffix.endswith(".gz"):
        blob = gzip.decompress(blob)
    return rescore._parse(data=blob, label=suffix, required=())


def panels(*, rows: list[dict], size: int) -> dict[str, rescore.Sample]:
    """Recover only the seven original counts and the panel labels.

    Args:
        rows: Frozen long-form results with complete evidence including zeros.
        size: Expected number of original labels per sample.

    Returns:
        Validated panels. Decimal export values must be exactly integral.
    """
    stream = io.StringIO()
    fields = ("sample_id", "species_name", "clade", *rescore.COUNTS)
    stream.write("\t".join(fields) + "\n")
    for row in rows:
        values = [Decimal(row[k]) for k in rescore.COUNTS]
        if any(not v.is_finite() or int(v) != v for v in values):
            raise ValueError("Non-integral evidence")
        stream.write(
            "\t".join([*(row[k] for k in fields[:3]), *(str(int(v)) for v in values)]) + "\n"
        )
    data = rescore._evidence(data=stream.getvalue().encode())
    labels = {frozenset(r["species_name"] for r in block) for block in data.values()}
    if len(labels) != 1 or len(next(iter(labels))) != size:
        raise ValueError("Incomplete or inconsistent panel")
    return {s: rescore.Sample(name=s, evidence=block) for s, block in data.items()}


def internal(*, archive: ZipFile, pcr: Path) -> list[dict]:
    """Audit the 532 planned spike controls and 11 original ONT libraries.

    Args:
        archive: Fixed supplementary data package.
        pcr: Complete 44-label exact count and decision export for each ONT sample.

    Returns:
        Pseudonymised results. All extra labels are counted, including background names.
    """
    samples = panels(
        rows=member(archive=archive, suffix="final_kmersutra_evidence_long.tsv.gz"), size=44
    )
    prior = defaultdict(set)
    for row in member(archive=archive, suffix="final_kmersutra_detection_calls_long.tsv.gz"):
        if row["is_positive_call"] == "True":
            prior[row["sample_id"]].add(row["species_name"])
    rows = []
    for i, info in enumerate(member(archive=archive, suffix="final_sample_status.tsv"), 1):
        name = info["sample_id"]
        expected = (
            set() if info["is_negative"] == "True" else set(info["expected_targets"].split("; "))
        )
        group = (
            "spike_positive"
            if expected
            else ("shuffled" if info["is_shuffled_control"] == "True" else "unspiked")
        )
        missing = info["screen_status"] == "missing_calls"
        if missing:
            choices = {("KmerSutra", r): set() for r in review.RULES}
        else:
            choices = reports(sample=samples.pop(name))
        choices["KmerSutra", "archived"] = prior[name]
        rows.extend(
            score(
                group=group,
                sample_id=f"S{i:03d}",
                expected=expected,
                calls=choices,
                missing=missing,
            )
        )
    if samples:
        raise ValueError("Orphan spike evidence")
    with gzip.open(pcr, "rb") as source:
        original = rescore._parse(data=source.read(), label="PCR", required=("report_layer",))
    samples = panels(rows=original, size=44)
    for i, info in enumerate(
        member(archive=archive, suffix="dundee_real_reads_v2_20260810.pcr_truth.tsv"), 1
    ):
        name = info["sample_id"]
        expected = None
        if info["include_in_primary_comparison"] == "true":
            expected = {v.replace("P. ", "Plasmodium ") for v in info["pcr_species"].split("; ")}
        choices = reports(sample=samples.pop(name))
        actual = {
            r["species_name"]
            for r in original
            if r["sample_id"] == name and r["report_layer"] == "reportable_species"
        }
        if choices["KmerSutra", "lineage_aware"] != actual:
            raise ValueError("PCR primary reconstruction differs from archive")
        choices["KmerSutra", "archived"] = actual
        rows.extend(score(group="pcr", sample_id=f"P{i:02d}", expected=expected, calls=choices))
    if samples:
        raise ValueError("Orphan PCR evidence")
    return rows


def public(*, archive: ZipFile, v7: Path, recovery: Path) -> list[dict]:
    """Review public samples, keeping the two Zymo designs separate.

    Args:
        archive: Paper supplement with the alternative-label feature table.
        v7: Four-run archive with classifiers and species-level controls.
        recovery: Frozen compact input directory from the reporting study.

    Returns:
        Scores for the original mock libraries, depth subsets and marker-length checks.
        The expanded panel cannot be reconstructed from the ten summary rows.
    """
    reproduce.check_files(data=recovery)
    samples, _ = rescore.load_source(source=recovery / "evidence.tsv.gz")
    expected = defaultdict(set)
    for r in records(path=recovery / "truth.tsv"):
        expected[r["sample_id"]].add(r["species_name"])
    with ZipFile(v7) as data:
        support = member(archive=data, suffix="species.tsv")
    locked, _ = rescore.load_source(source=v7)
    controls = {s.name: s for s in locked}
    rows = []
    for sample in samples:
        name = sample.name
        if name in reproduce.V7:
            group = "v7"
            choices = reports(sample=controls.pop(name))
            if choices != reports(sample=sample):
                raise ValueError("v7 control mismatch")
            native = [r for r in support if r["sample"] == name]
            if {r["species"] for r in native if r["expected"] == "1"} != expected[name]:
                raise ValueError("v7 species mismatch")
            tools = classifiers(support=native)
            for method in ("Kraken2", "KrakenUniq", "Perseus"):
                actual = {r["species"] for r in native if r["main_" + method] == "1"}
                if actual != tools[method, PRIMARY[method]]:
                    raise ValueError(f"Native rule mismatch for {method}")
            choices.update(tools)
        else:
            group = name.split("_seed_")[0]
            choices = reports(sample=sample)
            if name in reproduce.SINGLE:
                choices = {k: v for k, v in choices.items() if k[1] == "length_control"}
        rows.extend(score(group=group, sample_id=name, expected=expected.pop(name), calls=choices))
    if expected or controls:
        raise ValueError("Unmatched public controls")
    features = member(archive=archive, suffix="external_zymo_feature_table.tsv.gz")
    zymo = panels(rows=features, size=216)["ERR5396170"]
    aliases = {r["species_name"]: r["zymo_species_name"] for r in features}
    targets = {
        r["expected_label"]
        for r in records(path=HERE.parent / "public/ERR5396170/zymo_expected.tsv")
    }
    if set(aliases.values()) != targets:
        raise ValueError("Zymo label crosswalk changed")
    rows.extend(
        score(
            group="zymo_labels_exploratory",
            sample_id=zymo.name,
            expected=targets,
            calls=reports(sample=zymo, aliases=aliases),
        )
    )
    return rows


def main(*, argv: list[str] | None = None) -> None:
    """Run the exact frozen retrospective analysis in a new output directory.

    Args:
        argv: Named arguments, or None to read the command line.

    Returns:
        None. Files become visible together after all membership checks pass.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (*INPUTS, "recovery", "out-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if args.out_dir.exists():
        raise FileExistsError(args.out_dir)
    for name, sha in INPUTS.items():
        if digest(path=getattr(args, name)) != sha:
            raise ValueError(f"Source differs from the archived {name} input")
    with ZipFile(args.supplement) as archive:
        rows = internal(archive=archive, pcr=args.pcr)
        rows.extend(public(archive=archive, v7=args.v7, recovery=args.recovery))
    args.out_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out_dir.parent) as tmp:
        dest = Path(tmp) / "report"
        dest.mkdir()
        publish(dest=dest, rows=rows)
        dest.rename(args.out_dir)


if __name__ == "__main__":
    main()
