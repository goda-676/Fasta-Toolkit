"""End-to-end tests for report.py and cli.py (Testing and integration lead)."""

import contextlib
import csv
import io
import os
import tempfile
import unittest

from fasta_toolkit.cli import main

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def run_cli(*args):
    """Run main() and return (exit_code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(list(args))
    return code, out.getvalue(), err.getvalue()


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


class CleanFileTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.code, self.out, self.err = run_cli(
            os.path.join(DATA, "sample_valid.fasta"), "-m", "GAATTC", "-o", self.tmp.name)

    def test_exit_code_zero(self):
        self.assertEqual(self.code, 0)

    def test_files_are_created(self):
        self.assertTrue(os.path.exists(os.path.join(self.tmp.name, "sample_valid_report.txt")))
        self.assertTrue(os.path.exists(os.path.join(self.tmp.name, "sample_valid_stats.csv")))

    def test_report_is_printed_and_has_key_numbers(self):
        self.assertIn("Records in file   : 4", self.out)
        self.assertIn("Longest record    : seq4 [#4] (24 bp)", self.out)
        self.assertIn("Shortest record   : seq1 [#1] (8 bp)", self.out)
        self.assertIn("Overall GC (%)    : 48.21", self.out)
        self.assertIn("2 hits at 2, 13", self.out)
        self.assertIn("No issues found.", self.out)

    def test_csv_matches_hand_calculation(self):
        rows = read_csv(os.path.join(self.tmp.name, "sample_valid_stats.csv"))
        self.assertEqual(len(rows), 4)
        by_id = {r["id"]: r for r in rows}
        self.assertEqual(by_id["seq1"]["length"], "8")
        self.assertEqual(by_id["seq1"]["gc_percent"], "50.00")
        self.assertEqual(by_id["seq1"]["complement"], "TACGCATG")
        self.assertEqual(by_id["seq1"]["reverse_complement"], "GTACGCAT")
        self.assertEqual(by_id["seq2"]["N"], "2")
        self.assertEqual(by_id["seq2"]["n_percent"], "20.00")
        self.assertEqual(by_id["seq2"]["gc_percent"], "30.00")
        self.assertEqual(by_id["seq3"]["gc_percent"], "85.71")
        self.assertEqual(by_id["seq4"]["length"], "24")
        self.assertEqual(by_id["seq4"]["gc_percent"], "33.33")
        self.assertEqual(by_id["seq4"]["motif_forward_positions"], "2;13")
        self.assertEqual(by_id["seq4"]["motif_reverse_count"], "2")
        self.assertEqual(by_id["seq1"]["motif_forward_count"], "0")

    def test_quiet_flag_hides_report(self):
        with tempfile.TemporaryDirectory() as folder:
            _, out, _ = run_cli(os.path.join(DATA, "sample_valid.fasta"), "-q", "-o", folder)
            self.assertNotIn("FASTA SEQUENCE QUALITY", out)
            self.assertIn("Report written to", out)


class MessyFileTests(unittest.TestCase):
    def test_strict_mode_flags_and_rejects(self):
        with tempfile.TemporaryDirectory() as folder:
            code, out, _ = run_cli(os.path.join(DATA, "sample_messy.fasta"), "-o", folder)
            self.assertEqual(code, 1)
            self.assertIn("Records in file   : 7", out)
            self.assertIn("Analyzed          : 4", out)
            self.assertIn("Rejected          : 3", out)
            self.assertIn("Shortest record   : good1 [#1], good1 [#5], record_6 [#6] (8 bp)", out)
            self.assertIn("INVALID_CHARS", out)
            self.assertIn("EMPTY_SEQUENCE", out)
            self.assertIn("DUPLICATE_ID", out)
            self.assertIn("MISSING_ID", out)
            self.assertIn("before the first '>' header", out)
            self.assertIn("REJECTED", out)
            rows = read_csv(os.path.join(folder, "sample_messy_stats.csv"))
            self.assertEqual(len(rows), 7)
            self.assertEqual([r["analyzed"] for r in rows],
                             ["yes", "yes", "no", "no", "yes", "yes", "no"])
            self.assertEqual(rows[2]["length"], "")
            self.assertIn("INVALID_CHARS", rows[2]["issues"])
            # cleaned lowercase record: atgc atgc + GGTT -> ATGCATGCGGTT
            self.assertEqual(rows[1]["length"], "12")

    def test_invalid_characters_are_not_silently_deleted(self):
        with tempfile.TemporaryDirectory() as folder:
            _, out, _ = run_cli(os.path.join(DATA, "sample_messy.fasta"), "-o", folder)
            self.assertIn("'X' x2 (position 4, 5)", out)
            self.assertIn("'1' x1 (position 7)", out)

    def test_lenient_mode_analyzes_invalid_records(self):
        with tempfile.TemporaryDirectory() as folder:
            code, out, _ = run_cli(os.path.join(DATA, "sample_messy.fasta"), "--lenient", "-o", folder)
            self.assertEqual(code, 1)  # errors are still reported
            self.assertIn("Analyzed          : 6", out)
            self.assertIn("Rejected          : 1", out)
            rows = read_csv(os.path.join(folder, "sample_messy_stats.csv"))
            self.assertEqual(rows[2]["other"], "3")  # X, X and 1


class FatalErrorTests(unittest.TestCase):
    def test_missing_file(self):
        code, _, err = run_cli("no_such_file.fasta", "-o", tempfile.gettempdir())
        self.assertEqual(code, 2)
        self.assertIn("file not found", err)

    def test_empty_file(self):
        code, _, err = run_cli(os.path.join(DATA, "empty.fasta"))
        self.assertEqual(code, 2)
        self.assertIn("empty", err)

    def test_file_without_header(self):
        code, _, err = run_cli(os.path.join(DATA, "no_header.fasta"))
        self.assertEqual(code, 2)
        self.assertIn("no FASTA records", err)

    def test_header_only_file_is_reported_not_crashed(self):
        with tempfile.TemporaryDirectory() as folder:
            code, out, _ = run_cli(os.path.join(DATA, "header_only.fasta"), "-o", folder)
            self.assertEqual(code, 1)
            self.assertIn("No record could be analyzed.", out)

    def test_bad_motif(self):
        for motif in ("GAXTC", "GANTC", "", "123"):
            with self.subTest(motif=motif):
                code, _, err = run_cli(os.path.join(DATA, "sample_valid.fasta"), "-m", motif)
                self.assertEqual(code, 2)
                self.assertIn("motif", err)

    def test_unwritable_output_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            blocker = os.path.join(folder, "blocker")
            open(blocker, "w").close()  # a file where a folder is needed
            code, _, err = run_cli(os.path.join(DATA, "sample_valid.fasta"),
                                   "-o", os.path.join(blocker, "sub"))
            self.assertEqual(code, 2)
            self.assertIn("cannot write", err)


if __name__ == "__main__":
    unittest.main()
