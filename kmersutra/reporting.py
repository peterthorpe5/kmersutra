"""Accessible, offline reports for screening, panel construction and benchmarking."""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from html import escape
from pathlib import Path

from kmersutra import __version__
from kmersutra.call_consolidation import is_reportable_species_call

LOGGER = logging.getLogger(__name__)
_STYLE = """
:root{--ink:#142f42;--muted:#455e70;--blue:#13536f;--teal:#006e63;--edge:#d3e0e5}
*{box-sizing:border-box}body{margin:0;background:#f3f7f8;color:var(--ink);
font:16px/1.5 system-ui,sans-serif;font-variant-numeric:tabular-nums}
header{background:#103449;color:white;border-top:5px solid #37c6b1}
main,.inner{max-width:1460px;margin:auto;padding:1.5rem clamp(1rem,4vw,4rem)}
.inner{padding-bottom:2rem}.brand{display:flex;justify-content:space-between;
font-size:.85rem;letter-spacing:.05em;color:#a9eee3;font-weight:650}
h1{font-size:clamp(1.55rem,3vw,2.5rem);line-height:1.18;margin:1rem 0}
p{max-width:85ch;margin:.55rem 0}header p{color:#def1f6}
h1,header p{overflow-wrap:anywhere}
h2{font-size:1.24rem;margin:0 0 .6rem}a{color:var(--blue);text-underline-offset:3px}
nav{display:flex;flex-wrap:wrap;gap:.5rem 1.25rem;font-size:.92rem}
dl{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,13rem),1fr));
margin:0 0 1.25rem;gap:.85rem}
dl div,section{background:white;border:1px solid var(--edge);border-radius:10px;padding:1.1rem;
min-width:0;overflow-wrap:anywhere}dl div{border-top:3px solid var(--teal)}
dt,.hint,label{color:var(--muted);font-size:.9rem}
dd{margin:.25rem 0 0;font-size:1.25rem;font-weight:650;line-height:1.3}
section{margin:1.4rem 0;scroll-margin:1rem}
.table-wrap{overflow:auto;max-height:65vh;border:1px solid var(--edge);border-radius:5px}
.table-wrap>p{margin:.75rem .85rem}table{border-collapse:separate;border-spacing:0;width:100%;font-size:.86rem;text-align:left}
th,td{padding:.65rem .85rem;border:0;border-bottom:1px solid #e1ebed;vertical-align:top;
white-space:nowrap}th{background:#17465d;color:white;position:sticky;top:0;z-index:2}
td:first-child{font-weight:600}tr:nth-child(even){background:#f3f8fa}tbody tr:hover{background:#e0f6f2}
th:first-child,td:first-child{position:sticky;left:0}
th:first-child{z-index:3}td:first-child{background:white;box-shadow:1px 0 var(--edge)}
@media(max-width:760px),print{th:first-child,td:first-child{position:static;box-shadow:none}}
td.good,td.context{font-weight:650;color:#006153;background:#e0f6ee}
td.context{background:#fff1da;color:#82420b}
.controls{display:flex;flex-wrap:wrap;align-items:center;gap:1rem;margin:.8rem 0}
input,button{font:inherit}input{max-width:100%;padding:.46rem;border:1px solid #7896a6;
border-radius:5px}button{border:none;background:none;color:inherit;cursor:pointer;padding:0}
th button:after{content:" ↕";color:#aed8df}th[aria-sort=ascending] button:after{content:" ↑"}
th[aria-sort=descending] button:after{content:" ↓"}
:focus-visible{outline:3px solid #e89929;outline-offset:2px}
footer{color:var(--muted);padding-bottom:1rem;font-size:.87rem}
@media print{header,body,th{background:white;color:black}.brand,header p{color:black}
nav,.controls,footer,th button:after{display:none}.table-wrap{max-height:none;overflow:visible}
main,.inner,section{padding:0}table{font-size:8pt}td,th{position:static;white-space:normal;
overflow-wrap:anywhere;padding:2pt}tr{break-inside:avoid}}
"""
_SCRIPT = """
"use strict";
for (const table of document.querySelectorAll("section table")) {
  const section = table.closest("section");
  const name = section.querySelector("h2").textContent;
  const body = table.tBodies[0];
  const rows = Array.from(body.rows);
  const bar = document.createElement("div");
  bar.className = "controls";
  const input = document.createElement("input");
  input.type = "search";
  input.placeholder = "Filter this table";
  input.setAttribute("aria-label", "Filter " + name);
  const count = document.createElement("span");
  count.className = "hint";
  count.setAttribute("role", "status");
  const update = () => {
    const term = input.value.trim().toLowerCase();
    let visible = 0;
    for (const row of rows) {
      row.hidden = term !== "" && !Array.from(row.cells).some(
        cell => cell.textContent.toLowerCase().includes(term));
      if (!row.hidden) visible++;
    }
    count.textContent = visible + " of " + rows.length + " rows shown";
  };
  input.addEventListener("input", update);
  bar.append(input, count);
  section.querySelector(".table-wrap").before(bar);
  update();
  const headers = Array.from(table.tHead.rows[0].cells);
  headers.forEach((header, index) => {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = header.textContent;
    button.title = "Sort by " + header.textContent;
    button.addEventListener("click", () => {
      const ascending = header.getAttribute("aria-sort") !== "ascending";
      headers.forEach(item => item.removeAttribute("aria-sort"));
      header.setAttribute("aria-sort", ascending ? "ascending" : "descending");
      rows.sort((a, b) => {
        const x = a.cells[index].textContent.trim(), y = b.cells[index].textContent.trim();
        if (!x || !y) return Number(!x) - Number(!y);
        const order = Number.isFinite(+x) && Number.isFinite(+y)
          ? +x - +y : x.localeCompare(y, "en", {numeric:true});
        return ascending ? order : -order;
      });
      for (const row of rows) body.append(row);
    });
    header.replaceChildren(button);
  });
}
"""

Rows = Sequence[Mapping[str, object]]


def table_fragment(*, records: Rows, total: int | None = None) -> str:
    """Render all supplied rows, retaining columns introduced by later records.

    Args:
        records: Display rows in the order used in the source table.
        total: Full row count before taking a preview.

    Returns:
        An escaped table or an explicit empty state, with a preview warning if needed.
    """
    warning = ""
    if total is not None and total > len(records):
        warning = (
            f'<p class="hint">Preview of {len(records):,} of {total:,} rows. '
            "Filtering and sorting apply only to this preview. See the full results table.</p>"
        )
    if not records:
        return warning + "<p>No rows available.</p>"
    fields = dict.fromkeys(key for row in records for key in row)
    headings = "".join(f'<th scope="col">{escape(str(field))}</th>' for field in fields)
    parts = [warning, f"<table><thead><tr>{headings}</tr></thead><tbody>"]
    for row in records:
        parts.append("<tr>")
        for field in fields:
            value = row.get(field)
            style = ""
            if field == "call" and value:
                style = (
                    ' class="good"'
                    if is_reportable_species_call(call=value)
                    else ' class="context"'
                )
            parts.append(f"<td{style}>{escape('' if value is None else str(value))}</td>")
        parts.append("</tr>")
    return "".join(parts) + "</tbody></table>"


def report_page(
    *, title: str, guide: str, metrics: Mapping[str, object], sections: Sequence[tuple[str, str]]
) -> str:
    """Compose one self-contained report with keyboard-accessible navigation.

    Args:
        title: Text shown in the browser tab and page heading.
        guide: Plain-language interpretation of this report.
        metrics: Summary labels and unformatted values.
        sections: Heading and trusted HTML from the table renderer for each section.

    Returns:
        Complete HTML with escaped metadata and no network dependencies.
    """
    cards = "".join(
        f"<div><dt>{escape(str(key))}</dt><dd>{escape(str(value))}</dd></div>"
        for key, value in metrics.items()
    )
    links = []
    panels = []
    for number, (label, fragment) in enumerate(sections, start=1):
        heading = escape(label)
        links.append(f'<a href="#table-{number}">{heading}</a>')
        panels.append(
            f'<section id="table-{number}"><h2 id="heading-{number}">{heading}</h2>'
            f'<div class="table-wrap" role="region" aria-labelledby="heading-{number}" '
            f'tabindex="0">{fragment}</div></section>'
        )
    return (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>{escape(title)}</title><style>{_STYLE}</style></head>"
        '<body id="top"><header><div class="inner"><div class="brand">'
        f"<span>KmerSutra</span><span>v{__version__}</span></div>"
        f"<h1>{escape(title)}</h1><p>{escape(guide)}</p></div></header>"
        f'<main><dl>{cards}</dl><nav aria-label="Report tables">{"".join(links)}</nav>'
        f'{"".join(panels)}<footer><a href="#top">Back to top</a></footer></main>'
        f"<script>{_SCRIPT}</script></body></html>"
    )


def build_html_report(
    *,
    title: str,
    panel_summary: list[dict[str, object]] | None = None,
    hit_summary: list[dict[str, object]] | None = None,
    detection_calls: list[dict[str, object]] | None = None,
) -> str:
    """Summarise a panel build or a screen without recomputing calls.

    Args:
        title: Descriptive report heading.
        panel_summary: Per-rank panel records, if a panel was built.
        hit_summary: Aggregated marker hits before reporting.
        detection_calls: Final call rows, including subthreshold evidence.

    Returns:
        A standalone report with a compact decision table and the original evidence.
    """
    sections = []
    metrics: dict[str, object] = {}
    guide = (
        "The panel lists markers retained for each taxon and length. Specificity depends "
        "on the references included. Check the intended taxa and ranks before screening."
    )
    if detection_calls is not None or hit_summary is not None:
        calls = detection_calls or []
        passed = [row for row in calls if is_reportable_species_call(call=row.get("call"))]
        metrics["Reportable call rows"] = len(passed)
        metrics["Other call rows"] = len(calls) - len(passed)
        metrics["Hit summary rows"] = len(hit_summary or [])
        guide = (
            "Start with the final calls. Several species can pass in a mixed sample. "
            "A hit alone does not establish presence. A missing call cannot establish absence. "
            "Scores summarise support and are not probabilities of infection."
        )
        flagged = sum(
            r.get("consolidation_reason") == "same_genus_dominance_flagged" for r in passed
        )
        if flagged:
            metrics["Dominance warnings"] = flagged
            guide += (
                " Exploratory reporting retained species that passed both fraction checks "
                "despite a stronger species in the same genus. Review flagged rows before use."
            )
        if calls and not passed:
            guide = (
                "No species passed the reporting rules. Check the marker and read counts "
                "below to distinguish sparse matches from a lack of signal. "
                "This result cannot establish absence."
            )
        if not calls:
            guide = "No call rows were supplied. Check the input and run log before interpreting the result."
        fields = (
            "sample_id",
            "species_name",
            "call",
            "n_unique_kmers",
            "n_positive_sequences",
            "n_k_values_positive",
            "best_k",
            "consolidation_reason",
        )
        if passed:
            compact = [{key: row[key] for key in fields if key in row} for row in passed]
            sections.append(("Reportable calls", table_fragment(records=compact)))
        summary = [
            {
                "Species": row.get("species_name", ""),
                "Sample": row.get("sample_id", ""),
                "Decision": (
                    "Below sample-wide relative minimum"
                    if row.get("pre_consolidation_call", row.get("call"))
                    == "neighbour_lineage_evidence"
                    else "Below same-genus criteria"
                    if row.get("call") == "neighbour_lineage_evidence"
                    else str(row.get("call", "")).replace("_", " ")
                ),
                "Distinct markers": row.get("n_unique_kmers"),
                "Reads at one length": row.get("n_positive_sequences"),
                "Lengths": row.get("n_k_values_positive"),
                "Longest match": row.get("best_k"),
            }
            for row in calls
            if row.get("call") != "not_detected"
            and not is_reportable_species_call(call=row.get("call"))
        ]
        if summary:
            sections.append(
                ("Evidence below the reporting criteria", table_fragment(records=summary))
            )
        guide_text = (
            "<p>Open <code>evidence_explorer.html</code> alongside this report when available "
            "to compare reporting rules or adjust the thresholds. This table keeps the "
            "original decisions.</p>"
            "<p>Compare distinct markers with the largest number of supporting reads at "
            "one marker length. Repeated hits on one read can give a large hit count. "
            "Check <code>pre_consolidation_call</code> and <code>consolidation_reason</code> "
            "when available to see why a label changed.</p>"
            "<p>Scores summarise support on a scale of 0 to 1. They do not estimate the "
            "probability of infection. The output TSV contains the original field names.</p>"
        )
        sections.append(("Detection calls", guide_text + table_fragment(records=calls)))
        if hit_summary is not None:
            sections.append(("Hit summary", table_fragment(records=hit_summary)))
    if panel_summary is not None:
        metrics["Panel summary rows"] = len(panel_summary)
        sections.append(("Panel summary", table_fragment(records=panel_summary)))
    if not sections:
        guide = "No report data were supplied. Check the run log and input tables."
    return report_page(title=title, guide=guide, metrics=metrics, sections=sections)


def write_html_report(
    *,
    output_path: str | Path,
    title: str,
    panel_summary: list[dict[str, object]] | None = None,
    hit_summary: list[dict[str, object]] | None = None,
    detection_calls: list[dict[str, object]] | None = None,
) -> None:
    """Write a UTF-8 report, creating its directory if needed.

    Args:
        output_path: Destination HTML file.
        title: Report heading.
        panel_summary: Panel composition rows.
        hit_summary: Aggregated matches.
        detection_calls: Final decisions for the sample.

    Returns:
        None. The report is saved at output_path.
    """
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        build_html_report(
            title=title,
            panel_summary=panel_summary,
            hit_summary=hit_summary,
            detection_calls=detection_calls,
        ),
        encoding="utf-8",
    )
    LOGGER.info("Wrote HTML report to %s", path)
