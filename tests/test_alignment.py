import unittest

from stage1.alignment import align_sequences, is_probable_gc


class AlignmentTests(unittest.TestCase):
    def test_internal_insertion_is_not_trimmed_with_terminal_matches(self):
        alignment = align_sequences("ACVDEWG", "ACDEFG")

        self.assertFalse(alignment.ambiguous)
        self.assertEqual(alignment.mapping, {0: 0, 1: 1, 3: 2, 4: 3, 5: 4, 6: 5})
        self.assertEqual(alignment.reference_coverage, 1.0)
        self.assertTrue(is_probable_gc(alignment))

    def test_equal_score_reference_projections_are_flagged(self):
        alignment = align_sequences("AAAA", "AA")

        self.assertTrue(alignment.ambiguous)
        self.assertFalse(is_probable_gc(alignment))

    def test_unrelated_sequence_is_not_gc(self):
        alignment = align_sequences("MMMMMM", "ACDEFG")

        self.assertFalse(is_probable_gc(alignment))


if __name__ == "__main__":
    unittest.main()
