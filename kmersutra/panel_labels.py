"""Consistent species keys for panel loading, zero-hit rows and optional locus capture."""

from __future__ import annotations

import logging
from collections.abc import Iterable, Iterator

LOG = logging.getLogger(__name__)


def species_rows(*, records: Iterable[dict[str, str]]) -> Iterator[dict[str, str]]:
    """Resolve an empty species field only with explicit, consistent species metadata.

    Existing labels and wider taxonomic evidence pass through unchanged. An empty
    species label never promotes a generic clade to a species. A validated fallback
    must have the same name as the recorded species and its own clade, a positive
    non-root taxid and no contradictory source taxids. The returned record is a
    copy whenever its fields change. A conflict stops the reader before publication.

    Args:
        records: Original panel rows in stored order.

    Yields:
        Records in the same order, retaining unresolved hits as species_unassigned.

    Raises:
        ValueError: A recovered key would conflate two taxids or a named row.
    """
    named: set[tuple[str, str]] = set()
    recovered: dict[tuple[str, str], str] = {}
    resolved = excluded = 0
    for row in records:
        if row.get("panel_type") != "species_unique":
            yield row
            continue
        name = row.get("species_name", "")
        clade = row.get("clade", "")
        if name.strip():
            if (name, clade) in recovered:
                raise ValueError(f"Named label collides with recovered species key {name!r}")
            named.add((name, clade))
            yield row
            continue
        taxid = row.get("evidence_taxid", "")
        sources = row.get("source_taxids", "")
        if (
            not clade
            or clade.strip() != clade
            or row.get("evidence_name") != clade
            or row.get("evidence_rank") != "species"
            or not taxid.isascii()
            or not taxid.isdecimal()
            or taxid.startswith("0")
            or taxid == "1"
            or (sources and set(sources.split(";")) != {taxid})
        ):
            excluded += 1
            yield dict(row, panel_type="species_unassigned", species_name="")
            continue
        key = (clade, clade)
        if key in named or recovered.setdefault(key, taxid) != taxid:
            raise ValueError(f"Conflicting identities for recovered species key {clade!r}")
        resolved += 1
        yield dict(row, species_name=clade)
    if resolved or excluded:
        LOG.warning(
            "Blank species labels across panel rows | %d resolved to %d species keys | "
            "%d retained as species_unassigned",
            resolved,
            len(recovered),
            excluded,
        )
