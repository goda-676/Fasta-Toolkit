"""Sequence statistics, complements and motif search.

Owner: Analysis developer.

Conventions (also written in the README so the team can check by hand)
----------------------------------------------------------------------
* GC %  = (G + C) / total length * 100   (N and other symbols stay in the length)
* N %   = N / total length * 100
* Motif positions are 0-based start positions, the same convention as the
  course book (NAIVE-MATCH reports s starting from 0). Overlapping hits count.
* Reverse-strand hits: we look for the reverse complement of the motif in the
  forward string. The reported position is the start in forward coordinates.
  A palindromic motif such as GAATTC therefore gives identical hits on both
  strands.
* Motif letters are matched literally. IUPAC wildcards (N, R, Y, ...) in the
  motif are not supported and are rejected.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .fasta_reader import FastaRecord
from .validation import (
    ERROR,
    Issue,
    find_invalid_characters,
    record_status,
)

BASES = "ACGTN"
_COMPLEMENT_TABLE = str.maketrans("ACGTN", "TGCAN")
MOTIF_ALPHABET = frozenset("ACGT")


# --------------------------------------------------------------------------
# Basic sequence operations
# --------------------------------------------------------------------------
def count_bases(sequence: str) -> dict[str, int]:
    """Counts of A, C, G, T, N plus ``other`` for every other symbol."""
    counts = {base: sequence.count(base) for base in BASES}
    counts["other"] = len(sequence) - sum(counts.values())
    return counts


def gc_percent(sequence: str) -> float | None:
    """(G + C) / length * 100, or ``None`` for an empty sequence."""
    if not sequence:
        return None
    return (sequence.count("G") + sequence.count("C")) / len(sequence) * 100


def n_percent(sequence: str) -> float | None:
    """N / length * 100, or ``None`` for an empty sequence."""
    if not sequence:
        return None
    return sequence.count("N") / len(sequence) * 100


def complement(sequence: str, strict: bool = True) -> str:
    """Base-by-base complement (A<->T, C<->G, N stays N).

    The sequence must already be normalized (uppercase). With ``strict=True``
    any character outside A, C, G, T, N raises ``ValueError``. With
    ``strict=False`` such characters are copied unchanged.
    """
    if strict:
        bad = find_invalid_characters(sequence)
        if bad:
            pos, ch = bad[0]
            raise ValueError(f"cannot complement invalid character {ch!r} at position {pos}")
    return sequence.translate(_COMPLEMENT_TABLE)


def reverse_complement(sequence: str, strict: bool = True) -> str:
    """Complement read in the opposite direction (5' to 3' of the other strand)."""
    return complement(sequence, strict)[::-1]


# --------------------------------------------------------------------------
# Motif search
# --------------------------------------------------------------------------
def normalize_motif(motif: str) -> str:
    """Clean and validate a user supplied motif. Raises ``ValueError``."""
    cleaned = "".join(ch for ch in motif if not ch.isspace()).upper()
    if not cleaned:
        raise ValueError("the motif is empty")
    bad = sorted({ch for ch in cleaned if ch not in MOTIF_ALPHABET})
    if bad:
        raise ValueError(
            "the motif may only contain A, C, G and T "
            f"(found {', '.join(repr(c) for c in bad)}); wildcards are not supported"
        )
    return cleaned


def find_motif(sequence: str, motif: str) -> list[int]:
    """All 0-based start positions of ``motif`` in ``sequence`` (overlaps included)."""
    if not motif:
        raise ValueError("the motif is empty")
    hits = []
    start = sequence.find(motif)
    while start != -1:
        hits.append(start)
        start = sequence.find(motif, start + 1)
    return hits


def search_both_strands(sequence: str, motif: str) -> tuple[list[int], list[int]]:
    """Return ``(forward_hits, reverse_hits)`` for a normalized motif."""
    forward = find_motif(sequence, motif)
    reverse = find_motif(sequence, reverse_complement(motif))
    return forward, reverse


# --------------------------------------------------------------------------
# Per-record analysis
# --------------------------------------------------------------------------
@dataclass
class RecordStats:
    """Result for one record. Statistic fields are ``None`` when not analyzed."""

    index: int
    seq_id: str
    description: str
    status: str
    issues: list[Issue]
    analyzed: bool
    length: int | None = None
    counts: dict[str, int] | None = None
    gc_percent: float | None = None
    n_percent: float | None = None
    complement: str | None = None
    reverse_complement: str | None = None
    forward_hits: list[int] | None = None
    reverse_hits: list[int] | None = None


def analyze_records(
    records: list[FastaRecord],
    issues_by_index: dict[int, list[Issue]],
    motif: str | None = None,
    lenient: bool = False,
) -> list[RecordStats]:
    """Analyze every record, in file order.

    Strict mode (default): a record with any ERROR is rejected (not analyzed).
    Lenient mode: records with invalid characters are analyzed anyway (invalid
    symbols are counted under ``other`` and copied unchanged into the
    complement), but empty records are always rejected.
    """
    results: list[RecordStats] = []
    for rec in records:
        issues = issues_by_index.get(rec.index, [])
        status = record_status(issues)
        has_error = any(i.severity == ERROR for i in issues)
        reject = (has_error and not lenient) or not rec.sequence

        stats = RecordStats(
            index=rec.index,
            seq_id=rec.seq_id,
            description=rec.description,
            status=status,
            issues=issues,
            analyzed=not reject,
        )
        if not reject:
            seq = rec.sequence
            keep_unknown = lenient and has_error
            stats.length = len(seq)
            stats.counts = count_bases(seq)
            stats.gc_percent = gc_percent(seq)
            stats.n_percent = n_percent(seq)
            stats.complement = complement(seq, strict=not keep_unknown)
            stats.reverse_complement = reverse_complement(seq, strict=not keep_unknown)
            if motif is not None:
                stats.forward_hits, stats.reverse_hits = search_both_strands(seq, motif)
        results.append(stats)
    return results


# --------------------------------------------------------------------------
# File-level summary
# --------------------------------------------------------------------------
@dataclass
class Summary:
    records_total: int
    analyzed: int
    rejected: int
    with_errors: int
    total_length: int = 0
    mean_length: float | None = None
    overall_gc_percent: float | None = None
    longest_length: int | None = None
    longest_ids: list[str] = field(default_factory=list)
    longest_indexes: list[int] = field(default_factory=list)
    shortest_length: int | None = None
    shortest_ids: list[str] = field(default_factory=list)
    shortest_indexes: list[int] = field(default_factory=list)


def summarize(results: list[RecordStats]) -> Summary:
    """Totals plus the longest and shortest analyzed record(s). Ties are all listed."""
    analyzed = [r for r in results if r.analyzed]
    summary = Summary(
        records_total=len(results),
        analyzed=len(analyzed),
        rejected=len(results) - len(analyzed),
        with_errors=sum(1 for r in results if any(i.severity == ERROR for i in r.issues)),
    )
    if analyzed:
        lengths = [r.length for r in analyzed]
        summary.total_length = sum(lengths)
        summary.mean_length = summary.total_length / len(analyzed)
        gc_bases = sum(r.counts["G"] + r.counts["C"] for r in analyzed)
        summary.overall_gc_percent = gc_bases / summary.total_length * 100
        summary.longest_length = max(lengths)
        summary.shortest_length = min(lengths)
        longest = [r for r in analyzed if r.length == summary.longest_length]
        shortest = [r for r in analyzed if r.length == summary.shortest_length]
        summary.longest_ids = [r.seq_id for r in longest]
        summary.longest_indexes = [r.index for r in longest]
        summary.shortest_ids = [r.seq_id for r in shortest]
        summary.shortest_indexes = [r.index for r in shortest]
    return summary
