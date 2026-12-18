"""FASTA reading and normalization.

Owner: FASTA developer.

Responsibilities
----------------
* Read a FASTA file that contains one or more records.
* Normalize every sequence: remove whitespace and convert a-z to A-Z.
* Never silently throw information away: the number of lowercase letters
  converted and whitespace characters removed is stored on each record so the
  validation step can report it.
* Never delete invalid characters (digits, X, ...). They stay in the cleaned
  sequence and are reported by ``validation.py``.
"""

from __future__ import annotations

import string
from dataclasses import dataclass, field
from pathlib import Path

# ASCII-only case conversion on purpose: str.upper() would turn some non-ASCII
# letters (for example the German sharp s) into valid-looking bases.
_TO_UPPER = str.maketrans(string.ascii_lowercase, string.ascii_uppercase)


class FastaError(Exception):
    """A fatal problem with the input file (missing, unreadable, empty, no records)."""


@dataclass
class FastaRecord:
    """One FASTA record after parsing and normalization."""

    index: int               # 1-based position of the record in the file
    header: str              # text after '>' (stripped)
    seq_id: str              # first word of the header, or "record_N" if missing
    description: str         # rest of the header after the id
    line_number: int         # line number of the header in the file
    raw_sequence: str        # sequence lines joined, exactly as written
    sequence: str            # normalized: no whitespace, uppercase
    lowercase_count: int     # lowercase letters converted to uppercase
    whitespace_removed: int  # whitespace characters removed inside the sequence
    has_header_id: bool      # False when the header line was empty


@dataclass
class ParseResult:
    """Everything read from one FASTA file."""

    records: list[FastaRecord] = field(default_factory=list)
    file_notes: list[str] = field(default_factory=list)  # file-level warnings


def normalize_sequence(raw: str) -> tuple[str, int, int]:
    """Return ``(clean_sequence, lowercase_count, whitespace_removed)``.

    Cleaning only removes whitespace and fixes letter case. Any other
    character is kept so that it can be reported later.
    """
    without_ws = "".join(ch for ch in raw if not ch.isspace())
    whitespace_removed = len(raw) - len(without_ws)
    lowercase_count = sum(1 for ch in without_ws if "a" <= ch <= "z")
    return without_ws.translate(_TO_UPPER), lowercase_count, whitespace_removed


def _build_record(index: int, header: str, line_number: int, parts: list[str]) -> FastaRecord:
    raw = "".join(parts)
    clean, lowercase_count, whitespace_removed = normalize_sequence(raw)
    if header:
        pieces = header.split(None, 1)
        seq_id = pieces[0]
        description = pieces[1] if len(pieces) > 1 else ""
        has_id = True
    else:
        seq_id = f"record_{index}"
        description = ""
        has_id = False
    return FastaRecord(
        index=index,
        header=header,
        seq_id=seq_id,
        description=description,
        line_number=line_number,
        raw_sequence=raw,
        sequence=clean,
        lowercase_count=lowercase_count,
        whitespace_removed=whitespace_removed,
        has_header_id=has_id,
    )


def parse_fasta(text: str) -> ParseResult:
    """Parse FASTA text into records.

    Raises ``FastaError`` if the text is empty or contains no ``>`` header.
    Sequence lines that appear before the first header are ignored and
    mentioned in ``ParseResult.file_notes``.
    """
    if not text.strip():
        raise FastaError("the file is empty")

    result = ParseResult()
    orphan_lines: list[int] = []
    current: dict | None = None

    def close_current() -> None:
        if current is not None:
            result.records.append(
                _build_record(
                    len(result.records) + 1,
                    current["header"],
                    current["line"],
                    current["parts"],
                )
            )

    for line_number, line in enumerate(text.splitlines(), start=1):
        if line.startswith(">"):
            close_current()
            current = {"header": line[1:].strip(), "line": line_number, "parts": []}
        elif not line.strip():
            continue  # blank lines are harmless
        elif current is None:
            orphan_lines.append(line_number)
        else:
            current["parts"].append(line)
    close_current()

    if orphan_lines:
        result.file_notes.append(
            f"{len(orphan_lines)} line(s) of sequence data before the first '>' header "
            f"were ignored (first one at line {orphan_lines[0]})."
        )
    if not result.records:
        raise FastaError("no FASTA records found (no line starts with '>')")
    return result


def read_fasta(path: str | Path) -> ParseResult:
    """Read and parse a FASTA file. Raises ``FastaError`` on any file problem."""
    try:
        text = Path(path).read_text(encoding="utf-8-sig")
    except FileNotFoundError:
        raise FastaError(f"file not found: {path}") from None
    except IsADirectoryError:
        raise FastaError(f"this is a folder, not a file: {path}") from None
    except PermissionError:
        raise FastaError(f"permission denied: {path}") from None
    except UnicodeDecodeError:
        raise FastaError(f"not a readable text file (is it binary?): {path}") from None
    except OSError as exc:
        raise FastaError(f"cannot read {path}: {exc}") from None
    return parse_fasta(text)
