"""Validation rules for FASTA records.

Owner: Sequence data lead.

Rules
-----
A normalized DNA sequence may contain only the symbols A, C, G, T and N.
Anything else is *reported*, never silently removed.

Severity levels
~~~~~~~~~~~~~~~
ERROR    the record cannot be trusted (empty sequence, invalid characters).
WARNING  suspicious but analyzable (duplicate id, missing id).
INFO     a harmless cleaning step that was applied (lowercase, whitespace).

Record status: INVALID if it has any ERROR, WARNING if it has any WARNING,
otherwise OK. INFO notes never change the status.
"""

from __future__ import annotations

from dataclasses import dataclass

from .fasta_reader import FastaRecord

VALID_BASES = frozenset("ACGTN")
# IUPAC ambiguity codes other than N. Real, but not supported by this toolkit.
IUPAC_AMBIGUOUS = frozenset("RYKMSWBDHV")

ERROR = "ERROR"
WARNING = "WARNING"
INFO = "INFO"

STATUS_OK = "OK"
STATUS_WARNING = "WARNING"
STATUS_INVALID = "INVALID"

_MAX_POSITIONS_SHOWN = 5


@dataclass(frozen=True)
class Issue:
    severity: str
    code: str
    message: str


def find_invalid_characters(sequence: str) -> list[tuple[int, str]]:
    """Return ``(position, character)`` for every invalid character.

    Positions are 1-based, as biologists count them. The sequence is expected
    to be normalized (uppercase) already.
    """
    return [(pos, ch) for pos, ch in enumerate(sequence, start=1) if ch not in VALID_BASES]


def _describe_invalid(bad: list[tuple[int, str]]) -> str:
    by_char: dict[str, list[int]] = {}
    for pos, ch in bad:
        by_char.setdefault(ch, []).append(pos)
    parts = []
    for ch, positions in by_char.items():
        shown = ", ".join(str(p) for p in positions[:_MAX_POSITIONS_SHOWN])
        extra = len(positions) - _MAX_POSITIONS_SHOWN
        more = f" +{extra} more" if extra > 0 else ""
        parts.append(f"{ch!r} x{len(positions)} (position {shown}{more})")
    return "; ".join(parts)


def validate_records(records: list[FastaRecord]) -> dict[int, list[Issue]]:
    """Check every record. Returns ``{record.index: [Issue, ...]}``."""
    issues_by_index: dict[int, list[Issue]] = {}
    first_seen: dict[str, int] = {}

    for rec in records:
        issues: list[Issue] = []

        if not rec.has_header_id:
            issues.append(Issue(WARNING, "MISSING_ID",
                                f"header has no identifier; using '{rec.seq_id}'"))
        elif rec.seq_id in first_seen:
            issues.append(Issue(WARNING, "DUPLICATE_ID",
                                f"id '{rec.seq_id}' already used by record #{first_seen[rec.seq_id]}"))
        else:
            first_seen[rec.seq_id] = rec.index

        if not rec.sequence:
            issues.append(Issue(ERROR, "EMPTY_SEQUENCE",
                                "sequence is empty (no bases after cleaning)"))
        else:
            bad = find_invalid_characters(rec.sequence)
            if bad:
                message = f"{len(bad)} invalid character(s): {_describe_invalid(bad)}"
                if any(ch in IUPAC_AMBIGUOUS for _, ch in bad):
                    message += ". IUPAC ambiguity codes other than N are not supported"
                issues.append(Issue(ERROR, "INVALID_CHARS", message))

        if rec.lowercase_count:
            issues.append(Issue(INFO, "LOWERCASE",
                                f"converted {rec.lowercase_count} lowercase base(s) to uppercase"))
        if rec.whitespace_removed:
            issues.append(Issue(INFO, "WHITESPACE",
                                f"removed {rec.whitespace_removed} whitespace character(s) inside the sequence"))

        issues_by_index[rec.index] = issues
    return issues_by_index


def record_status(issues: list[Issue]) -> str:
    """Overall status of one record: INVALID, WARNING or OK."""
    severities = {issue.severity for issue in issues}
    if ERROR in severities:
        return STATUS_INVALID
    if WARNING in severities:
        return STATUS_WARNING
    return STATUS_OK
