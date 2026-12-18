"""Command line interface.

Owner: Reporting developer.

Exit codes
----------
0  every record was clean enough (INFO / WARNING notes are allowed)
1  at least one record had an ERROR (invalid characters or empty sequence)
2  fatal problem: bad file, bad motif, bad command line
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .analysis import analyze_records, normalize_motif, summarize
from .fasta_reader import FastaError, read_fasta
from .report import build_text_report, has_errors, write_csv
from .validation import validate_records


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fasta_toolkit",
        description="Quality control and basic statistics for DNA FASTA files.",
    )
    parser.add_argument("input", help="path to a FASTA file (one or more records)")
    parser.add_argument("-m", "--motif",
                        help="DNA motif (letters A, C, G, T) to search on both strands")
    parser.add_argument("-o", "--outdir", default="output",
                        help="folder for the report and CSV (default: output)")
    parser.add_argument("--lenient", action="store_true",
                        help="analyze records that contain invalid characters instead of rejecting them")
    parser.add_argument("--full-sequences", action="store_true",
                        help="print complete complement sequences in the text report")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="do not print the report to the screen")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    # Avoid crashes on consoles that cannot display some header characters.
    try:
        sys.stdout.reconfigure(errors="replace")
        sys.stderr.reconfigure(errors="replace")
    except (AttributeError, ValueError):
        pass

    motif = None
    if args.motif is not None:
        try:
            motif = normalize_motif(args.motif)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2

    try:
        parsed = read_fasta(args.input)
    except FastaError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    issues = validate_records(parsed.records)
    results = analyze_records(parsed.records, issues, motif=motif, lenient=args.lenient)
    summary = summarize(results)
    report = build_text_report(
        results, summary,
        source=args.input, motif=motif, lenient=args.lenient,
        file_notes=parsed.file_notes, full_sequences=args.full_sequences,
    )

    outdir = Path(args.outdir)
    try:
        outdir.mkdir(parents=True, exist_ok=True)
        stem = Path(args.input).stem
        report_path = outdir / f"{stem}_report.txt"
        csv_path = outdir / f"{stem}_stats.csv"
        report_path.write_text(report, encoding="utf-8")
        write_csv(csv_path, results, motif)
    except OSError as exc:
        print(f"error: cannot write output files: {exc}", file=sys.stderr)
        return 2

    if not args.quiet:
        print(report)
    print(f"Report written to: {report_path}")
    print(f"CSV written to   : {csv_path}")

    return 1 if has_errors(results) else 0
