"""Text report and CSV output.

Owner: Reporting developer.
"""

from __future__ import annotations

import csv
from pathlib import Path

from .analysis import RecordStats, Summary, reverse_complement
from .validation import ERROR, INFO

_PREVIEW_LENGTH = 60
_MAX_HITS_SHOWN = 20
_LINE = "=" * 64
_THIN = "-" * 64

CSV_COLUMNS = [
    "record", "id", "status", "analyzed", "length",
    "A", "C", "G", "T", "N", "other",
    "gc_percent", "n_percent",
    "motif", "motif_forward_count", "motif_forward_positions",
    "motif_reverse_count", "motif_reverse_positions",
    "complement", "reverse_complement", "issues",
]


def _pct(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.2f}"


def _labels(ids: list[str], indexes: list[int]) -> str:
    """'seq4 [#4]' - the record number tells apart records that share an id."""
    return ", ".join(f"{seq_id} [#{index}]" for seq_id, index in zip(ids, indexes))


def _preview(sequence: str, full: bool) -> str:
    if full or len(sequence) <= _PREVIEW_LENGTH:
        return sequence
    return f"{sequence[:_PREVIEW_LENGTH]}... (+{len(sequence) - _PREVIEW_LENGTH} more)"


def _hits_text(hits: list[int]) -> str:
    if not hits:
        return "0 hits"
    shown = ", ".join(str(h) for h in hits[:_MAX_HITS_SHOWN])
    if len(hits) > _MAX_HITS_SHOWN:
        shown += f", ... (+{len(hits) - _MAX_HITS_SHOWN} more)"
    noun = "hit" if len(hits) == 1 else "hits"
    return f"{len(hits)} {noun} at {shown}"


def build_text_report(
    results: list[RecordStats],
    summary: Summary,
    *,
    source: str,
    motif: str | None,
    lenient: bool,
    file_notes: list[str],
    full_sequences: bool = False,
) -> str:
    """Build the whole human readable report as one string."""
    out: list[str] = []
    add = out.append

    add(_LINE)
    add("FASTA SEQUENCE QUALITY AND STATISTICS REPORT")
    add(_LINE)
    add(f"Input file     : {source}")
    mode = ("lenient (records with invalid characters are analyzed anyway)"
            if lenient else "strict (records with errors are rejected)")
    add(f"Mode           : {mode}")
    if motif:
        add(f"Motif searched : {motif}  (reverse complement: {reverse_complement(motif)})")
    add("")

    # ---- 1. summary ------------------------------------------------------
    add("1. FILE SUMMARY")
    add(_THIN)
    add(f"Records in file   : {summary.records_total}")
    add(f"Analyzed          : {summary.analyzed}")
    add(f"Rejected          : {summary.rejected}")
    add(f"Records w/ errors : {summary.with_errors}")
    if summary.analyzed:
        add(f"Total bases       : {summary.total_length}")
        add(f"Mean length       : {summary.mean_length:.2f}")
        add(f"Overall GC (%)    : {_pct(summary.overall_gc_percent)}")
        add(f"Longest record    : {_labels(summary.longest_ids, summary.longest_indexes)} "
            f"({summary.longest_length} bp)")
        add(f"Shortest record   : {_labels(summary.shortest_ids, summary.shortest_indexes)} "
            f"({summary.shortest_length} bp)")
    else:
        add("No record could be analyzed.")
    add("")

    # ---- 2. quality check ------------------------------------------------
    add("2. QUALITY CHECK")
    add(_THIN)
    flagged = [r for r in results if r.issues]
    if file_notes:
        for note in file_notes:
            add(f"[FILE] {note}")
        add("")
    if not flagged and not file_notes:
        add("No issues found.")
    for rec in flagged:
        verdict = "" if rec.analyzed else "  -> REJECTED, not analyzed"
        add(f"Record #{rec.index} '{rec.seq_id}': {rec.status}{verdict}")
        for issue in rec.issues:
            add(f"    {issue.severity:<7} {issue.code}: {issue.message}")
    add("")

    # ---- 3. per record statistics ---------------------------------------
    add("3. PER-RECORD STATISTICS")
    add(_THIN)
    analyzed = [r for r in results if r.analyzed]
    if not analyzed:
        add("Nothing to show.")
    for rec in analyzed:
        flag = "" if rec.status == "OK" else f"  [{rec.status}]"
        add(f">{rec.seq_id}  (record #{rec.index}){flag}")
        if rec.description:
            add(f"  Description      : {rec.description}")
        c = rec.counts
        add(f"  Length           : {rec.length}")
        add(f"  Base counts      : A={c['A']}  C={c['C']}  G={c['G']}  T={c['T']}  "
            f"N={c['N']}  other={c['other']}")
        add(f"  GC content (%)   : {_pct(rec.gc_percent)}")
        add(f"  N content (%)    : {_pct(rec.n_percent)}")
        add(f"  Complement       : {_preview(rec.complement, full_sequences)}")
        add(f"  Rev. complement  : {_preview(rec.reverse_complement, full_sequences)}")
        if motif:
            add(f"  Motif forward    : {_hits_text(rec.forward_hits)}")
            add(f"  Motif reverse    : {_hits_text(rec.reverse_hits)}")
        add("")

    if motif:
        add("Motif positions are 0-based start positions in the forward sequence.")
        add("Reverse-strand hits are where the reverse complement of the motif occurs.")
    add(_LINE)
    return "\n".join(out) + "\n"


def _csv_row(rec: RecordStats, motif: str | None) -> dict[str, object]:
    row: dict[str, object] = {col: "" for col in CSV_COLUMNS}
    row.update(
        record=rec.index,
        id=rec.seq_id,
        status=rec.status,
        analyzed="yes" if rec.analyzed else "no",
        issues=" | ".join(
            f"{i.code}: {i.message}" for i in rec.issues if i.severity != INFO
        ),
    )
    if rec.analyzed:
        row.update(
            length=rec.length,
            gc_percent=f"{rec.gc_percent:.2f}",
            n_percent=f"{rec.n_percent:.2f}",
            complement=rec.complement,
            reverse_complement=rec.reverse_complement,
            **{base: rec.counts[base] for base in "ACGTN"},
            other=rec.counts["other"],
        )
        if motif:
            row.update(
                motif=motif,
                motif_forward_count=len(rec.forward_hits),
                motif_forward_positions=";".join(map(str, rec.forward_hits)),
                motif_reverse_count=len(rec.reverse_hits),
                motif_reverse_positions=";".join(map(str, rec.reverse_hits)),
            )
    return row


def write_csv(path: str | Path, results: list[RecordStats], motif: str | None = None) -> None:
    """Write one CSV row per record (rejected records get empty statistic cells)."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for rec in results:
            writer.writerow(_csv_row(rec, motif))


def has_errors(results: list[RecordStats]) -> bool:
    """True if any record carries an ERROR-level issue."""
    return any(i.severity == ERROR for r in results for i in r.issues)
