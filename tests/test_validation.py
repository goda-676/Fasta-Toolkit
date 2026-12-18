"""Tests for validation.py (Sequence data lead)."""

import unittest

from fasta_toolkit.fasta_reader import parse_fasta
from fasta_toolkit.validation import (
    STATUS_INVALID,
    STATUS_OK,
    STATUS_WARNING,
    find_invalid_characters,
    record_status,
    validate_records,
)


def codes(issues):
    return [i.code for i in issues]


def validate(text):
    records = parse_fasta(text).records
    return validate_records(records)


class InvalidCharacterTests(unittest.TestCase):
    def test_valid_sequence_has_none(self):
        self.assertEqual(find_invalid_characters("ACGTNACGT"), [])

    def test_positions_are_one_based(self):
        self.assertEqual(find_invalid_characters("ACXGT1"), [(3, "X"), (6, "1")])

    def test_lowercase_is_invalid_before_normalization(self):
        self.assertEqual(find_invalid_characters("acgt")[0], (1, "a"))

    def test_empty_sequence_has_none(self):
        self.assertEqual(find_invalid_characters(""), [])


class RecordValidationTests(unittest.TestCase):
    def test_clean_record_is_ok(self):
        issues = validate(">a\nACGTN\n")[1]
        self.assertEqual(issues, [])
        self.assertEqual(record_status(issues), STATUS_OK)

    def test_invalid_characters_make_record_invalid(self):
        issues = validate(">a\nACXGT1\n")[1]
        self.assertEqual(codes(issues), ["INVALID_CHARS"])
        self.assertEqual(record_status(issues), STATUS_INVALID)
        self.assertIn("'X'", issues[0].message)
        self.assertIn("position 3", issues[0].message)

    def test_iupac_code_is_reported_with_hint(self):
        issues = validate(">a\nACGRT\n")[1]
        self.assertIn("IUPAC", issues[0].message)

    def test_empty_sequence_is_an_error(self):
        issues = validate(">a\n>b\nAC\n")[1]
        self.assertEqual(codes(issues), ["EMPTY_SEQUENCE"])
        self.assertEqual(record_status(issues), STATUS_INVALID)

    def test_duplicate_id_is_a_warning_on_the_later_record_only(self):
        result = validate(">x\nAC\n>y\nGT\n>x\nTT\n")
        self.assertEqual(result[1], [])
        self.assertEqual(result[2], [])
        self.assertEqual(codes(result[3]), ["DUPLICATE_ID"])
        self.assertEqual(record_status(result[3]), STATUS_WARNING)
        self.assertIn("#1", result[3][0].message)

    def test_missing_id_is_a_warning(self):
        issues = validate(">a\nAC\n>\nGT\n")[2]
        self.assertEqual(codes(issues), ["MISSING_ID"])
        self.assertEqual(record_status(issues), STATUS_WARNING)

    def test_lowercase_and_whitespace_are_info_only(self):
        issues = validate(">a\nac gt\n")[1]
        self.assertEqual(sorted(codes(issues)), ["LOWERCASE", "WHITESPACE"])
        self.assertEqual(record_status(issues), STATUS_OK)

    def test_many_invalid_positions_are_shortened(self):
        issues = validate(">a\n" + "X" * 20 + "\n")[1]
        self.assertIn("+15 more", issues[0].message)

    def test_error_wins_over_warning(self):
        result = validate(">x\nAC\n>x\nAZ\n")
        self.assertEqual(record_status(result[2]), STATUS_INVALID)


if __name__ == "__main__":
    unittest.main()
