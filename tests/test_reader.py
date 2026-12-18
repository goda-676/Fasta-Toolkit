"""Tests for fasta_reader.py (FASTA developer)."""

import os
import tempfile
import unittest

from fasta_toolkit.fasta_reader import FastaError, normalize_sequence, parse_fasta, read_fasta


class NormalizeTests(unittest.TestCase):
    def test_uppercase_and_whitespace(self):
        clean, lower, ws = normalize_sequence("ac gt\tAC")
        self.assertEqual(clean, "ACGTAC")
        self.assertEqual(lower, 4)
        self.assertEqual(ws, 2)

    def test_invalid_characters_are_kept(self):
        clean, _, _ = normalize_sequence("AC1x*T")
        self.assertEqual(clean, "AC1X*T")

    def test_non_ascii_letter_is_not_turned_into_bases(self):
        # str.upper() would turn the German sharp s into "SS"; we must not.
        clean, _, _ = normalize_sequence("A\u00dfC")
        self.assertEqual(clean, "A\u00dfC")

    def test_empty_string(self):
        self.assertEqual(normalize_sequence(""), ("", 0, 0))


class ParseTests(unittest.TestCase):
    def test_multiple_records_and_multiline_sequences(self):
        result = parse_fasta(">a first\nACGT\nTTAA\n>b\nGGCC\n")
        self.assertEqual(len(result.records), 2)
        a, b = result.records
        self.assertEqual((a.seq_id, a.description, a.sequence), ("a", "first", "ACGTTTAA"))
        self.assertEqual((b.seq_id, b.sequence), ("b", "GGCC"))
        self.assertEqual((a.index, b.index), (1, 2))

    def test_windows_line_endings(self):
        result = parse_fasta(">a\r\nACGT\r\nAC\r\n")
        self.assertEqual(result.records[0].sequence, "ACGTAC")

    def test_blank_lines_are_ignored(self):
        result = parse_fasta(">a\n\nAC\n\n\nGT\n\n>b\nTT\n")
        self.assertEqual([r.sequence for r in result.records], ["ACGT", "TT"])

    def test_lowercase_and_whitespace_counts_are_stored(self):
        rec = parse_fasta(">a\nac gt\n").records[0]
        self.assertEqual(rec.sequence, "ACGT")
        self.assertEqual(rec.lowercase_count, 4)
        self.assertEqual(rec.whitespace_removed, 1)

    def test_header_without_id_gets_generated_id(self):
        result = parse_fasta(">a\nAC\n>\nGT\n")
        rec = result.records[1]
        self.assertFalse(rec.has_header_id)
        self.assertEqual(rec.seq_id, "record_2")

    def test_header_only_record_has_empty_sequence(self):
        result = parse_fasta(">a\n>b\nAC\n")
        self.assertEqual(result.records[0].sequence, "")
        self.assertEqual(result.records[1].sequence, "AC")

    def test_data_before_first_header_is_ignored_with_note(self):
        result = parse_fasta("ACGT\n>a\nGG\n")
        self.assertEqual(len(result.records), 1)
        self.assertEqual(len(result.file_notes), 1)
        self.assertIn("line 1", result.file_notes[0])

    def test_empty_text_raises(self):
        for text in ("", "   \n\n \t\n"):
            with self.subTest(text=text):
                with self.assertRaises(FastaError):
                    parse_fasta(text)

    def test_text_without_header_raises(self):
        with self.assertRaises(FastaError):
            parse_fasta("ACGT\nGGCC\n")


class ReadFileTests(unittest.TestCase):
    def test_missing_file_raises(self):
        with self.assertRaises(FastaError):
            read_fasta("this_file_does_not_exist.fasta")

    def test_folder_raises(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(FastaError):
                read_fasta(folder)

    def test_binary_file_raises(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "binary.fasta")
            with open(path, "wb") as handle:
                handle.write(b"\xff\xfe\x00\x80\x81")
            with self.assertRaises(FastaError):
                read_fasta(path)

    def test_zero_byte_file_raises(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "empty.fasta")
            open(path, "w").close()
            with self.assertRaises(FastaError):
                read_fasta(path)

    def test_utf8_bom_is_handled(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "bom.fasta")
            with open(path, "wb") as handle:
                handle.write(b"\xef\xbb\xbf>a\nACGT\n")
            self.assertEqual(read_fasta(path).records[0].seq_id, "a")


if __name__ == "__main__":
    unittest.main()
