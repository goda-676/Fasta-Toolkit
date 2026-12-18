# FASTA Sequence Quality and Statistics Toolkit

Command-line tool for DNA FASTA files: cleans and validates each record, computes
statistics, searches a motif on both strands, and writes a text report and a CSV.
Python 3.9+, standard library only.

## Usage

Run from the project folder.

```bash
python -m fasta_toolkit data/sample_valid.fasta -m GAATTC   # clean file + motif
python -m fasta_toolkit data/sample_messy.fasta             # invalid records are rejected
python -m fasta_toolkit data/sample_messy.fasta --lenient   # analyze them anyway
python -m unittest discover -v                              # run the 75 tests
```

| Option | Meaning |
|---|---|
| `-m`, `--motif` | motif of A, C, G, T to search on both strands |
| `-o`, `--outdir` | output folder (default `output`) |
| `--lenient` | analyze records with invalid characters |
| `--full-sequences` | print full complements in the report |
| `-q`, `--quiet` | do not print the report on screen |

Output: `<name>_report.txt` and `<name>_stats.csv`.
Exit codes: `0` ok, `1` a record had an error, `2` fatal (bad file or motif).

## What it does

1. **Reads** multi-record FASTA files.
2. **Cleans**: removes whitespace, converts to uppercase (counted and reported).
3. **Validates** (allowed: `A C G T N`). Invalid characters are reported with their
   position, never deleted. Also flags empty sequences, duplicate and missing ids.
4. **Analyzes**: length, base counts, GC %, N %, complement, reverse complement,
   motif hits, longest and shortest record.

Definitions: GC % = (G+C) / length x 100. N % = N / length x 100. Motif positions
are 0-based and overlaps count. Reverse-strand hits are where the reverse
complement of the motif occurs.

## Hand check (`data/sample_valid.fasta`)

| id | length | A C G T N | GC % | N % |
|---|---|---|---|---|
| seq1 | 8 | 2 2 2 2 0 | 50.00 | 0.00 |
| seq2 | 10 | 3 1 2 2 2 | 30.00 | 20.00 |
| seq3 | 14 | 1 6 6 1 0 | 85.71 | 0.00 |
| seq4 | 24 | 8 3 5 8 0 | 33.33 | 0.00 |

Whole file: 56 bases, GC 48.21 %. Longest seq4, shortest seq1. GAATTC in seq4 at 2 and 13.

## Team (6 members)

| Role | Files |
|---|---|
| Sequence data lead | `validation.py`, `data/`, `tests/test_validation.py` |
| FASTA developer | `fasta_reader.py`, `tests/test_reader.py` |
| Analysis developer | `analysis.py`, `tests/test_analysis.py` |
| Report developer | `report.py` |
| CLI developer | `cli.py` |
| Team leader: testing, integration, documentation | `tests/test_cli.py`, `__main__.py`, `README.md` |

## Limits

DNA only. RNA (`U`), proteins and IUPAC codes other than `N` count as invalid.
The whole file is read into memory.
