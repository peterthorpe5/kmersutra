"""Lossless candidate selection for exact KmerSutra panels with k >= 48.

The four 12-character words at offsets 0, 12, 24 and 36 are necessary
conditions for a match. Each must occur at its own offset in some oriented
panel key. The conditions may be satisfied by different keys, so every
candidate still needs a full-length lookup in the original dictionaries.
"""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Iterator, Sequence
from itertools import islice

import numpy as np

from kmersutra.build_panel import DiagnosticKmer
from kmersutra.fasta import SequenceRecord
from kmersutra.kmers import VALID_BASES
from kmersutra.screen_reads import EXACT_FILTER_MIN_K, KmerHit

# One byte per 12-mer, one membership bit per offset. Other characters
# deliberately collide with A. An exact lookup and alphabet check are final.
_CODES = bytes({65: 0, 67: 1, 71: 2, 84: 3}.get(i, 0) for i in range(256))
_WIDTH = EXACT_FILTER_MIN_K
_BLOCK = 262_144
Panel = dict[int, dict[str, list[DiagnosticKmer]]]


def _words(*, text: str) -> np.ndarray:
    """Encode all overlapping words of length twelve in one block.

    Args:
        text: At least twelve characters in the original coordinate system.

    Returns:
        One unsigned 24-bit value in a uint32 for each possible start.
    """
    raw = text.encode("ascii", errors="replace").translate(_CODES)
    codes = np.frombuffer(raw, dtype=np.uint8)
    pairs = (codes[:-1] << 2) | codes[1:]
    groups = ((pairs[:-2] << 4) | pairs[2:]).astype(np.uint32)
    return (groups[:-8] << 16) | (groups[4:-4] << 8) | groups[8:]


def _batches(*, records: Sequence[SequenceRecord]) -> Iterator[Sequence[SequenceRecord]]:
    """Group adjacent records to amortise array creation.

    Args:
        records: Normalised sequences in an existing work chunk.

    Yields:
        Bounded groups of records. A single long record can exceed the limit.
    """
    start = size = 0
    for i, record in enumerate(records):
        size += len(record.sequence)
        if size >= _BLOCK:
            yield records[start : i + 1]
            start = i + 1
            size = 0
    if start < len(records):
        yield records[start:]


class ExactFilter:
    """Share a read-only membership table across the existing screening threads."""

    def __init__(self, *, oriented: Panel) -> None:
        """Index every marker length and both orientations supplied by KmerSutra.

        Args:
            oriented: Original orientation-aware panel grouped by marker length.

        Returns:
            None. Retains the panel and allocates one 16 MiB lookup table.
        """
        if any(k < _WIDTH for k in oriented):
            raise ValueError("Fast exact matching requires every k to be at least 48")
        self.oriented = oriented
        flags = np.zeros(1 << 24, dtype=np.uint8)
        for k, items in oriented.items():
            keys = iter(items)
            while batch := list(islice(keys, 4096)):
                if any(len(key) != k for key in batch):
                    raise ValueError("Panel key length disagrees with its k value")
                words = _words(text="".join(key[:_WIDTH] for key in batch))
                for offset in range(4):
                    # Repeated indices in one update all set exactly the same bit.
                    flags[words[12 * offset :: _WIDTH]] |= 1 << offset
        flags.setflags(write=False)
        self.flags = flags

    def _starts(self, *, text: str) -> Iterator[int]:
        """Locate all possible matches, including overlaps and block boundaries.

        Args:
            text: Concatenated record sequences. Starts crossing a read boundary
                are checked against the corresponding individual record later.

        Yields:
            Candidate offsets in increasing order, once per possible start.
        """
        for start in range(0, len(text) - _WIDTH + 1, _BLOCK):
            window = text[start : start + _BLOCK + _WIDTH - 1]
            tags = self.flags[_words(text=window)]
            matches = tags[:-36] & (tags[12:-24] >> 1) & (tags[24:-12] >> 2) & (tags[36:] >> 3) & 1
            for index in np.flatnonzero(matches):
                yield start + int(index)

    def scan(
        self,
        *,
        records: Sequence[SequenceRecord],
        sample_id: str,
        sequence_type: str,
    ) -> list[KmerHit]:
        """Verify every candidate against each original full-length dictionary.

        Args:
            records: Chunk from the unchanged FASTA or FASTQ reader.
            sample_id: Original sample label.
            sequence_type: Original read or contig label.

        Returns:
            All original hit fields, including repeated diagnostics. The caller
            applies KmerSutra's standard global sort after collecting the chunks.
        """
        hits: list[KmerHit] = []
        for group in _batches(records=records):
            ends: list[int] = []
            lengths = [len(record.sequence) for record in group]
            end = 0
            for length in lengths:
                end += length
                ends.append(end)
            text = "".join(record.sequence for record in group)
            for offset in self._starts(text=text):
                row = bisect_right(ends, offset)
                record = group[row]
                position = offset - (ends[row - 1] if row else 0)
                for k, lookup in self.oriented.items():
                    if offset + k > ends[row]:
                        continue
                    query = record.sequence[position : position + k]
                    diagnostics = lookup.get(query)
                    if not diagnostics or not VALID_BASES.issuperset(query):
                        continue
                    for diagnostic in diagnostics:
                        hits.append(
                            KmerHit(
                                sample_id=sample_id,
                                sequence_id=record.identifier,
                                sequence_type=sequence_type,
                                k=k,
                                query_position=position,
                                query_length=lengths[row],
                                matched_kmer=diagnostic.kmer,
                                query_kmer=query,
                                mismatches=0,
                                panel_type=diagnostic.panel_type,
                                species_name=diagnostic.species_name,
                                clade=diagnostic.clade,
                                evidence_taxid=diagnostic.evidence_taxid,
                                evidence_name=diagnostic.evidence_name,
                                evidence_rank=diagnostic.evidence_rank,
                            )
                        )
        return hits
