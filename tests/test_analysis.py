"""Tests for analysis.py (Analysis developer).

Expected values were calculated by hand, not by the program.
"""

import unittest

from fasta_toolkit.analysis import (
    analyze_records,
    complement,
    count_bases,
    find_motif,
    gc_percent,
    n_percent,
    normalize_motif,
    reverse_complement,
    search_both_strands,
    summarize,
)
from fasta_toolkit.fasta_reader import parse_fasta
from fasta_toolkit.validation import validate_records


def run(text, motif=None, lenient=False):
    records = parse_fasta(text).records
    return analyze_records(records, validate_records(records), motif=motif, lenient=lenient)


class CountTests(unittest.TestCase):
    def test_counts(self):
        # ATGNNCGTAA -> A3 C1 G2 T2 N2
        self.assertEqual(count_bases("ATGNNCGTAA"),
                         {"A": 3, "C": 1, "G": 2, "T": 2, "N": 2, "other": 0})

    def test_other_symbols_are_counted(self):
        self.assertEqual(count_bases("ACXX")["other"], 2)

    def test_gc_percent(self):
        self.assertAlmostEqual(gc_percent("ATGCGTAC"), 50.0)
        self.assertAlmostEqual(gc_percent("ATGNNCGTAA"), 30.0)       # 3 of 10
        self.assertAlmostEqual(gc_percent("GGCCGGCCGGCCAT"), 12 / 14 * 100)
        self.assertEqual(gc_percent("AATT"), 0.0)
        self.assertEqual(gc_percent("GGCC"), 100.0)

    def test_n_percent(self):
        self.assertAlmostEqual(n_percent("ATGNNCGTAA"), 20.0)
        self.assertEqual(n_percent("ACGT"), 0.0)
        self.assertEqual(n_percent("NNNN"), 100.0)

    def test_empty_sequence_percentages_are_none(self):
        self.assertIsNone(gc_percent(""))
        self.assertIsNone(n_percent(""))


class ComplementTests(unittest.TestCase):
    def test_complement(self):
        self.assertEqual(complement("ATGCGTAC"), "TACGCATG")

    def test_n_stays_n(self):
        self.assertEqual(complement("ATGNNCGTAA"), "TACNNGCATT")

    def test_reverse_complement_book_example(self):
        # The book: 5' ATGTC 3'  ->  reverse complement GACAT
        self.assertEqual(reverse_complement("ATGTC"), "GACAT")

    def test_reverse_complement_review_question(self):
        # Chapter 2 review question: AACGT -> ACGTT
        self.assertEqual(reverse_complement("AACGT"), "ACGTT")

    def test_reverse_complement_twice_gives_original(self):
        seq = "ATGNNCGTAAGGCC"
        self.assertEqual(reverse_complement(reverse_complement(seq)), seq)

    def test_empty(self):
        self.assertEqual(complement(""), "")
        self.assertEqual(reverse_complement(""), "")

    def test_strict_rejects_invalid(self):
        with self.assertRaises(ValueError):
            complement("ACXT")
        with self.assertRaises(ValueError):
            reverse_complement("AC1T")

    def test_lenient_keeps_unknown_characters(self):
        self.assertEqual(complement("ACXT", strict=False), "TGXA")


class MotifTests(unittest.TestCase):
    def test_single_and_multiple_hits(self):
        self.assertEqual(find_motif("ATGCATG", "ATG"), [0, 4])
        self.assertEqual(find_motif("ACGT", "GGG"), [])

    def test_overlapping_hits_are_found(self):
        self.assertEqual(find_motif("AAAA", "AA"), [0, 1, 2])
        self.assertEqual(find_motif("ATATAT", "ATA"), [0, 2])

    def test_motif_longer_than_sequence(self):
        self.assertEqual(find_motif("AC", "ACGT"), [])

    def test_empty_motif_raises(self):
        with self.assertRaises(ValueError):
            find_motif("ACGT", "")

    def test_both_strands_non_palindromic(self):
        # forward ATG at 0; CAT (reverse complement of ATG) never occurs
        self.assertEqual(search_both_strands("ATGCGTAC", "ATG"), ([0], []))
        # GGCCGGCCGGCCAT: CAT at 11 only
        self.assertEqual(search_both_strands("GGCCGGCCGGCCAT", "ATG"), ([], [11]))

    def test_palindromic_motif_hits_both_strands_equally(self):
        seq = "TTGAATTCAAGATGAATTCCATGG"
        self.assertEqual(search_both_strands(seq, "GAATTC"), ([2, 13], [2, 13]))

    def test_normalize_motif(self):
        self.assertEqual(normalize_motif(" gaa ttc "), "GAATTC")

    def test_normalize_motif_rejects_bad_input(self):
        for bad in ("", "   ", "GAXTC", "GANTC", "123"):
            with self.subTest(motif=bad):
                with self.assertRaises(ValueError):
                    normalize_motif(bad)


class RecordAnalysisTests(unittest.TestCase):
    def test_valid_record_statistics(self):
        (rec,) = run(">a\nATGNNCGTAA\n", motif="ATG")
        self.assertTrue(rec.analyzed)
        self.assertEqual(rec.length, 10)
        self.assertAlmostEqual(rec.gc_percent, 30.0)
        self.assertAlmostEqual(rec.n_percent, 20.0)
        self.assertEqual(rec.complement, "TACNNGCATT")
        self.assertEqual(rec.reverse_complement, "TTACGNNCAT")
        self.assertEqual(rec.forward_hits, [0])
        self.assertEqual(rec.reverse_hits, [])

    def test_no_motif_means_no_hits(self):
        (rec,) = run(">a\nACGT\n")
        self.assertIsNone(rec.forward_hits)

    def test_strict_mode_rejects_invalid_records(self):
        good, bad = run(">a\nACGT\n>b\nACXT\n")
        self.assertTrue(good.analyzed)
        self.assertFalse(bad.analyzed)
        self.assertEqual(bad.status, "INVALID")
        self.assertIsNone(bad.length)

    def test_lenient_mode_analyzes_invalid_records(self):
        _, bad = run(">a\nACGT\n>b\nACXT\n", lenient=True)
        self.assertTrue(bad.analyzed)
        self.assertEqual(bad.status, "INVALID")
        self.assertEqual(bad.counts["other"], 1)
        self.assertEqual(bad.complement, "TGXA")

    def test_empty_records_are_rejected_even_in_lenient_mode(self):
        results = run(">a\n>b\nAC\n", lenient=True)
        self.assertFalse(results[0].analyzed)
        self.assertTrue(results[1].analyzed)


class SummaryTests(unittest.TestCase):
    SAMPLE = (">seq1\nATGCGTAC\n>seq2\nATGNNCGTAA\n>seq3\nGGCCGGCC\nGGCCAT\n"
              ">seq4\nTTGAATTCAAGATGAATTCCATGG\n")

    def test_summary_of_sample_file(self):
        summary = summarize(run(self.SAMPLE))
        self.assertEqual(summary.records_total, 4)
        self.assertEqual(summary.analyzed, 4)
        self.assertEqual(summary.total_length, 8 + 10 + 14 + 24)
        self.assertAlmostEqual(summary.mean_length, 14.0)
        # GC bases: 4 + 3 + 12 + 8 = 27 of 56
        self.assertAlmostEqual(summary.overall_gc_percent, 27 / 56 * 100)
        self.assertEqual((summary.longest_ids, summary.longest_length), (["seq4"], 24))
        self.assertEqual((summary.shortest_ids, summary.shortest_length), (["seq1"], 8))

    def test_ties_are_all_reported(self):
        summary = summarize(run(">a\nACGT\n>b\nGGGG\n>c\nAC\n"))
        self.assertEqual(summary.longest_ids, ["a", "b"])
        self.assertEqual(summary.shortest_ids, ["c"])

    def test_rejected_records_are_excluded_from_longest_and_shortest(self):
        summary = summarize(run(">a\nACGT\n>b\nACGTXXXXXXXXXX\n>c\n"))
        self.assertEqual(summary.longest_ids, ["a"])
        self.assertEqual(summary.rejected, 2)
        self.assertEqual(summary.with_errors, 2)

    def test_nothing_analyzed(self):
        summary = summarize(run(">a\n>b\n"))
        self.assertEqual(summary.analyzed, 0)
        self.assertIsNone(summary.mean_length)
        self.assertEqual(summary.longest_ids, [])


if __name__ == "__main__":
    unittest.main()
