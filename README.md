# FASTA Sequence Quality and Statistics Toolkit

A command-line tool that reads a FASTA file with one or more DNA records, cleans
and validates every sequence, computes basic statistics, searches for a motif on
both strands, and writes a text report and a CSV file.

* Level: Foundational (Python strings only)
* Requirements: Python 3.9 or newer, **standard library only** (no `pip install`)

## Quick start

Run everything from the project folder (the one that contains `fasta_toolkit/`).

```bash
# Clean file, search for the EcoRI site GAATTC on both strands
python -m fasta_toolkit data/sample_valid.fasta -m GAATTC

# Messy file: invalid records are reported and rejected (exit code 1)
python -m fasta_toolkit data/sample_messy.fasta

# Same file, but analyze records with invalid characters anyway
python -m fasta_toolkit data/sample_messy.fasta --lenient

# Run all unit tests
python -m unittest discover -v
```

Options

| Option | Meaning |
|---|---|
| `input` | FASTA file to read |
| `-m`, `--motif` | motif made of A, C, G, T to search on both strands |
| `-o`, `--outdir` | output folder (default `output`) |
| `--lenient` | analyze records that contain invalid characters instead of rejecting them |
| `--full-sequences` | print complete complement sequences in the text report (CSV always has them in full) |
| `-q`, `--quiet` | do not print the report on screen |

Outputs, written to the output folder: `<name>_report.txt` and `<name>_stats.csv`.

Exit codes: `0` all good, `1` at least one record had an error, `2` fatal problem
(missing or empty file, no `>` header, bad motif, cannot write output).

## What the program does

1. **Reads** the file (UTF-8, Windows or Linux line endings, blank lines allowed,
   sequences may span many lines).
2. **Cleans**: removes whitespace and converts lowercase to uppercase. It counts
   both actions and reports them as INFO. It never deletes any other character.
3. **Validates**. Allowed symbols are `A C G T N`. It reports, per record:

   | Severity | Code | Meaning |
   |---|---|---|
   | ERROR | `INVALID_CHARS` | symbols outside A, C, G, T, N, with positions (1-based) |
   | ERROR | `EMPTY_SEQUENCE` | header with no bases |
   | WARNING | `DUPLICATE_ID` | id already used by an earlier record |
   | WARNING | `MISSING_ID` | empty header, id becomes `record_N` |
   | INFO | `LOWERCASE`, `WHITESPACE` | cleaning that was applied |

   Also reported at file level: sequence lines before the first `>` header
   (ignored). Status per record: `INVALID` (has an ERROR), `WARNING`, or `OK`.
4. **Analyzes** each accepted record: length, counts of A, C, G, T, N and
   `other`, GC %, N %, complement, reverse complement, motif hits on both strands.
5. **Summarizes** the file: total and mean length, overall GC %, longest and
   shortest record (ties are all listed).

Strict mode (default) rejects any record with an ERROR. `--lenient` analyzes
records with invalid characters (they are counted as `other` and copied
unchanged into the complement) but still rejects empty records.

## Definitions (use these for hand calculation)

* GC % = (G + C) / total length x 100. `N` and other symbols stay in the length.
* N % = N / total length x 100.
* Complement: A<->T, C<->G, N stays N. Reverse complement = complement read backwards.
* Motif positions are **0-based** start positions (same as `NAIVE-MATCH` in the book),
  and overlapping hits are counted (`AA` in `AAAA` gives 0, 1, 2).
* Reverse strand: the program looks for the reverse complement of the motif in the
  forward string and reports the start in forward coordinates. A palindromic motif
  such as `GAATTC` gives identical hits on both strands.
* Motif letters must be A, C, G, T. Wildcards such as `N` are rejected.

## Hand check for `data/sample_valid.fasta`

| id | sequence | length | A C G T N | GC % | N % |
|---|---|---|---|---|---|
| seq1 | ATGCGTAC | 8 | 2 2 2 2 0 | 50.00 | 0.00 |
| seq2 | ATGNNCGTAA | 10 | 3 1 2 2 2 | 30.00 | 20.00 |
| seq3 | GGCCGGCCGGCCAT | 14 | 1 6 6 1 0 | 85.71 | 0.00 |
| seq4 | TTGAATTCAAGATGAATTCCATGG | 24 | 8 3 5 8 0 | 33.33 | 0.00 |

* seq1 complement `TACGCATG`, reverse complement `GTACGCAT`.
* seq4 contains `GAATTC` at positions 2 and 13 (both strands).
* Whole file: 56 bases, mean length 14.00, GC = 27/56 = 48.21 %.
  Longest = seq4 (24), shortest = seq1 (8).

## Project layout

```
fasta_toolkit_project/
  fasta_toolkit/
    fasta_reader.py   reading, parsing, normalization        (FASTA developer)
    validation.py     alphabet rules, issues, status          (Sequence data lead)
    analysis.py       statistics, complement, motif search    (Analysis developer)
    report.py         text report and CSV                     (Reporting developer)
    cli.py            command line, exit codes                (Reporting developer)
    __main__.py       python -m fasta_toolkit                 (Integration lead)
  tests/              75 unit tests                           (Testing and integration lead)
  data/               sample FASTA files, including bad ones
```

## Team roles (5 members)

| Role | Owns | Deliverables |
|---|---|---|
| Sequence data lead | `validation.py`, `data/` | validation rules (alphabet, severity levels, status); sample FASTA files: clean, messy, empty, header-only, no-header; `tests/test_validation.py` |
| FASTA developer | `fasta_reader.py` | multi-record parser, normalization (case and whitespace), file-level errors; `tests/test_reader.py` |
| Analysis developer | `analysis.py` | counts, GC %, N %, complement, reverse complement, both-strand motif search, summary, longest and shortest; `tests/test_analysis.py` |
| Reporting developer | `report.py`, `cli.py` | text report, CSV, command-line options, exit codes |
| Testing and integration lead | `tests/test_cli.py`, `__main__.py`, this README | end-to-end tests, hand-calculation check, merging the modules, final run of all tests |

Suggested order: the Sequence data lead agrees on the validation rules and sample
files first; the FASTA and Analysis developers work in parallel; the Reporting
developer joins the pieces in the CLI; the Testing lead runs the full suite
and the hand check last.

## Limits

* DNA only (A, C, G, T, N). RNA (`U`), protein sequences and IUPAC codes other
  than `N` are reported as invalid characters.
* The whole file is read into memory, which is fine for course-size data.
