"""Generate auditable TSV results and a portable, offline comparison."""

from __future__ import annotations

import json
import zipfile
from collections import Counter
from html import escape
from pathlib import Path

from compare import PRIMARY, compare
from panel import DUMMY
from support import DESIGN, HERE, Row, digest, stage, table


def html_table(*, rows: list[dict], columns: dict[str, str]) -> str:
    """Render a small, escaped table with explicit row and column headings.

    Args:
        rows: Results in display order.
        columns: Mapping from field names to human-readable labels.

    Returns:
        HTML that fits inside a horizontally scrollable container.
    """
    heads = "".join(f'<th scope="col">{escape(v)}</th>' for v in columns.values())
    lines = []
    for row in rows:
        cells = [escape(str(row[k])) for k in columns]
        values = "".join(f"<td>{v}</td>" for v in cells[1:])
        lines.append(f'<tr><th scope="row">{cells[0]}</th>{values}</tr>')
    return (
        f'<div class="scroll"><table><thead><tr>{heads}</tr></thead>'
        f"<tbody>{''.join(lines)}</tbody></table></div>"
    )


def figure(*, summary: list[dict]) -> str:
    """Plot the two prespecified outcomes for each method without picking a best setting.

    Args:
        summary: Long table of benchmark results with fixed-rule flags.

    Returns:
        A standalone SVG with editable labels, percentages and absolute counts.
    """
    main = [r for r in summary if r["main_rule"]]
    samples = list(dict.fromkeys(r["sample"] for r in main))
    maximum = max(1, max(r["additional"] for r in main))
    height = 80 + 180 * len(samples)
    items = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 {height}" '
            f'width="940" height="{height}" role="img" '
            'aria-label="Fixed reporting rules by sample">'
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="DejaVu Sans, sans-serif" font-size="16" fill="#173648">',
        '<text x="18" y="31" font-weight="bold">Fixed rules</text>',
        '<text x="218" y="31" font-weight="bold">Expected species recovered</text>',
        '<text x="610" y="31" font-weight="bold">Additional species</text>',
        '<text x="218" y="52" font-size="13">Bar length shows the fraction recovered</text>',
        f'<text x="610" y="52" font-size="13">Scale from 0 to {maximum} species</text>',
    ]
    for i, sample in enumerate(samples):
        rows = [r for r in main if r["sample"] == sample]
        first = rows[0]
        top = 69 + i * 180
        label = " · ".join(
            [sample, first["platform"], first["community"], first["role"].replace("_", " ")]
        )
        items.append(f'<rect x="12" y="{top}" width="914" height="30" fill="#e7f1f4"/>')
        items.append(f'<text x="20" y="{top + 21}" font-weight="bold">{escape(label)}</text>')
        for index, row in enumerate(rows):
            y = top + 56 + index * 32
            hits, expected, extra = row["recovered"], row["expected"], row["additional"]
            items.append(f'<text x="20" y="{y}">{escape(row["method"])}</text>')
            for x, width, value, fraction, text_colour in [
                (218, 274, f"{hits} / {expected}", hits / expected, "#00796c"),
                (610, 248, str(extra), extra / maximum, "#bb542a"),
            ]:
                items.append(
                    f'<rect x="{x}" y="{y - 14}" width="{width}" height="14" fill="#eff3f4"/>'
                )
                items.append(
                    f'<rect x="{x}" y="{y - 14}" width="{width * fraction:.3f}" '
                    f'height="14" fill="{text_colour}"/>'
                )
                items.append(f'<text x="{x + width + 12}" y="{y}">{value}</text>')
    return "".join(items) + "</g></svg>"


def render(*, summary: list[dict], species: list[dict], fingerprint: str) -> str:
    """Build an offline report with fixed primary outcomes and disclosure of all settings.

    Args:
        summary: Scores across all runs and prespecified settings.
        species: One record per run and candidate taxon.
        fingerprint: Input and environment lock digest.

    Returns:
        Complete self-contained HTML with no external scripts or services.
    """
    style = (HERE / "style.css").read_text()
    label = (
        "Synthetic software check"
        if summary[0]["sample"] == DUMMY
        else "Long-read mock communities"
    )
    parts = [
        f"""<!doctype html><html lang="en-GB"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>KmerSutra | {label}</title><style>{style}</style>
<main><header><span>KmerSutra &nbsp; / &nbsp; Independent benchmark v1.0.1</span>
<h1>{label}</h1><p>Species recovered and additional labels on the same reference collection.</p>
</header>
<p>Each method has one fixed rule. Recovery is the fraction of expected species found.
Precision is the fraction of reported species on the list. NA means no species was reported.
An additional label may reflect a taxonomic difference, contamination or misclassification.</p>"""
    ]
    if summary[0]["sample"] == DUMMY:
        parts.append(
            "<aside>Random sequence strings only. These values have no biological "
            "interpretation.</aside>"
        )
    else:
        parts.append(
            "<aside>SRR13128014 is the primary test. The two lower-input libraries share "
            "the same standard. ERR3152366 is a separate ONT comparison. Keep the four "
            "estimates separate.</aside>"
        )
    parts.append('<section class="chart">' + figure(summary=summary) + "</section>")
    metrics = {
        "method": "Method",
        "recovered": "Recovered",
        "expected": "Expected",
        "additional": "Additional",
        "missed": "Missed",
        "recall": "Recovery",
        "precision": "Precision",
        "f1": "F1",
    }
    for run in (r for r in summary if r["method"] == "KmerSutra" and r["main_rule"]):
        sample = run["sample"]
        scores = [r for r in summary if r["sample"] == sample]
        rows = [r for r in species if r["sample"] == sample]
        expected = [r for r in rows if r["expected"]]
        hits = sum(int(r["ks_exact_hits"]) > 0 for r in expected)
        parts.append(
            f"<section><span>{escape(run['platform'])} · {escape(run['community'])} · "
            f"{escape(run['role'].replace('_', ' '))}</span><h2>{escape(sample)}</h2>"
        )
        parts.append(html_table(rows=[r for r in scores if r["main_rule"]], columns=metrics))
        parts.append(
            f"<p>KmerSutra found exact markers for <b>{hits} of {len(expected)}</b> "
            "expected species. "
            f"It reported <b>{run['recovered']}</b> under the primary rule.</p>"
        )
        view = []
        for row in rows:
            if row["expected"] or any(row["main_" + m] for m in PRIMARY):
                view.append(
                    dict(
                        species=row["species"],
                        status="Expected" if row["expected"] else "Additional",
                        **{m: "Yes" if row["main_" + m] else "–" for m in PRIMARY},
                    )
                )
        parts.append("<details><summary>Which species did each method report?</summary>")
        parts.append(
            html_table(
                rows=sorted(view, key=lambda r: (r["status"] != "Expected", r["species"])),
                columns={"species": "Species", "status": "Membership", **{m: m for m in PRIMARY}},
            )
        )
        parts.append("</details><details><summary>All prespecified settings</summary>")
        parts.append(
            html_table(rows=scores, columns={"method": "Method", "setting": "Rule", **metrics})
        )
        parts.append("</details></section>")
    parts.append("<h2>How the rules differ</h2><ul>")
    for method, setting in PRIMARY.items():
        parts.append(f"<li><strong>{method}</strong> &nbsp; {escape(setting)}</li>")
    parts.append(f"""</ul><p>Read thresholds use direct species assignments.
Perseus refines the original Kraken2 classifications. KrakenUniq estimates distinct k-mers.
KmerSutra applies its own sample-level rules.
See matched_recovery.tsv for all ties, including differences in species identity.</p>
<footer>Frozen plan SHA-256 &nbsp; {escape(fingerprint)}</footer></main></html>""")
    return "\n".join(parts)


def collate(
    *, root: Path, folder: Path, refs: list[Row], runs: list[Row], truth: list[Row]
) -> None:
    """Score complete study runs and collect compact evidence for review.

    Args:
        root: Study directory with verified tool outputs.
        folder: New result directory.
        refs: Shared candidate species.
        runs: Full list of datasets in the study.
        truth: Fixed expected species by community.

    Returns:
        None. The operation fails closed on missing or inconsistent input.
    """
    fingerprint = digest(path=root / "plan.json")
    summary, species, pairs, audit, resolution = [], [], [], [], []
    for run in runs:
        sample = run["sample"]
        place = root / sample / "checked"
        stage(folder=place, outputs=["data.json"], action=None)
        data = json.loads((place / "data.json").read_text())
        if (
            data["plan"] != fingerprint
            or data["reads"] != int(run["reads"])
            or sum(data["ranks"].values()) != data["reads"]
            or data["ranks"].get("species", 0) != sum(data["refined"].values())
            or "0" in data["refined"]
        ):
            raise ValueError(f"Invalid provenance for {sample}")
        resolved = data["ranks"].get("species", 0)
        zeros = data["ranks"].get("species_taxid_zero", 0)
        resolution.append(
            {
                "sample": sample,
                "total_reads": data["reads"],
                "chosen_species_rank": resolved + zeros,
                "resolved_species_reads": resolved,
                "species_taxid_zero": zeros,
                "other_ranks_or_withheld": data["reads"] - resolved - zeros,
            }
        )
        result = compare(
            run=run,
            refs=refs,
            truth=truth,
            evidence=data["evidence"],
            calls=data["calls"],
            ku=Counter(data["ku"]),
            distinct=Counter(data["distinct"]),
            k2={k: Counter(v) for k, v in data["k2"].items()},
            refined=Counter(data["refined"]),
        )
        summary.extend(result[0])
        species.extend(result[1])
        pairs.extend(result[2])
        audit.extend(
            {
                "sample": sample,
                "reads": data["reads"],
                "bases": data["bases"],
                "perseus_rank": k,
                "perseus_reads": v,
            }
            for k, v in data["ranks"].items()
        )
    table(path=folder / "primary.tsv", rows=[r for r in summary if r["main_rule"]])
    table(path=folder / "settings.tsv", rows=summary)
    table(path=folder / "species.tsv", rows=species)
    table(path=folder / "matched_recovery.tsv", rows=pairs)
    table(path=folder / "read_audit.tsv", rows=audit)
    table(path=folder / "perseus_resolution.tsv", rows=resolution)
    html = render(summary=summary, species=species, fingerprint=fingerprint)
    note = (
        "<h2>Perseus identification checks</h2><p>Perseus can select species rank "
        "and return taxid 0. These reads remain in the total and contribute no species "
        "assignment. The original Kraken2 ID is never substituted.</p>"
    )
    note += html_table(
        rows=resolution,
        columns={
            "sample": "Sample",
            "total_reads": "All reads",
            "chosen_species_rank": "Species rank selected",
            "resolved_species_reads": "Species ID resolved",
            "species_taxid_zero": "Species rank with taxid 0",
            "other_ranks_or_withheld": "Other ranks or withheld",
        },
    )
    (folder / "summary.html").write_text(
        html.replace("<footer>", note + "<footer>"), encoding="utf-8"
    )
    (folder / "comparison.svg").write_text(figure(summary=summary), encoding="utf-8")
    source = [root / "plan.json", root / "shared" / "inventory.tsv", root / "shared" / "seq.map"]
    if (root / "amendment.json").is_file():
        source.extend(root / name for name in ("amendment.json", "original_plan.json", "resume.py"))
    for job in ["k2", "ku", "ete", "ks", "shared", *(r["sample"] for r in runs)]:
        source.extend((root / job).rglob("*.command.json"))
        source.extend((root / job).rglob("complete.json"))
    for run in runs:
        work = root / run["sample"]
        source.extend(work.glob("*/report.tsv"))
        source.extend(
            [
                work / "ks" / "sample_species_kmer_evidence.tsv",
                work / "ks" / "species_detection_calls.tsv",
                work / "checked" / "data.json",
            ]
        )
        source.extend((work / "perseus").glob("*/counts.json"))
    with zipfile.ZipFile(folder / "evidence.zip", "w", compression=zipfile.ZIP_DEFLATED) as package:
        for p in sorted(source):
            package.write(p, p.relative_to(root))
        for p in sorted(
            [
                *DESIGN.glob("*"),
                *HERE.glob("*.py"),
                HERE / "release.json",
                HERE / "style.css",
                HERE / "README.md",
                HERE / "environment.yml",
                *HERE.glob("*.sh"),
                HERE / "linux-64.lock",
                HERE / ".coveragerc",
                *(HERE / "tests").glob("*.py"),
            ]
        ):
            package.write(p, "protocol/" + str(p.relative_to(HERE)))
        for p in sorted(folder.iterdir()):
            if p.suffix in {".html", ".tsv", ".svg"}:
                package.write(p, p.name)


def report(*, root: Path, refs: list[Row], runs: list[Row], truth: list[Row]) -> Path:
    """Export an archive after validating all completed steps.

    Args:
        root: Study work directory.
        refs: Shared reference species.
        runs: Complete list of study runs.
        truth: Membership of each mock.

    Returns:
        Path to the portable evidence ZIP.
    """
    from functools import partial

    folder = root / "results"
    outputs = [
        "primary.tsv",
        "settings.tsv",
        "species.tsv",
        "matched_recovery.tsv",
        "read_audit.tsv",
        "perseus_resolution.tsv",
        "summary.html",
        "comparison.svg",
        "evidence.zip",
    ]
    stage(
        folder=folder,
        outputs=outputs,
        action=partial(collate, root=root, folder=folder, refs=refs, runs=runs, truth=truth),
    )
    return folder / "evidence.zip"
