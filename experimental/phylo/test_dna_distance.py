import tempfile
from pathlib import Path
import unittest

import numpy as np

from dna_distance import from_counts, pairwise_p_distance, read_alignment


class TestDNADistance(unittest.TestCase):
    def assert_literal(self, sequences):
        distances, m, n, info = pairwise_p_distance(sequences)
        for i, left in enumerate(sequences):
            for j, right in enumerate(sequences):
                columns = [(a, b) for a, b in zip(left.upper(), right.upper()) if a in 'ACGT' and b in 'ACGT']
                expected_n = len(columns)
                expected_m = sum(a != b for a, b in columns)
                self.assertEqual(n[i, j], expected_n)
                self.assertEqual(m[i, j], expected_m)
                if i == j:
                    self.assertEqual(distances[i, j], 0)
                elif expected_n:
                    self.assertEqual(distances[i, j], expected_m / expected_n)
                else:
                    self.assertTrue(np.isnan(distances[i, j]))
        return info

    def test_ambiguous_gap_case_and_duplicates(self):
        info = self.assert_literal(['ACgt-N?.RY', 'ACGT-.NNNN', 'AGctNNNNNN', '----------', 'NNNNNNNNNN'])
        self.assertEqual(info['unique_evidence_patterns'], 3)

    def test_random_lengths_across_bit_boundaries(self):
        rng = np.random.default_rng(6)
        alphabet = np.array(list('ACGTRYSWKMBDHVN-?.'))
        for width in [1, 7, 8, 9, 30, 31, 32, 63, 64, 65, 129, 1848]:
            sequences = [''.join(rng.choice(alphabet, width)) for _ in range(12)]
            self.assert_literal(sequences)

    def test_identical_rows_have_distance_zero_only_when_observed(self):
        d, _, n, info = pairwise_p_distance(['A---', 'A---', '----', 'NNNN'])
        self.assertEqual(info['unique_evidence_patterns'], 2)
        self.assertEqual(d[0, 1], 0)
        self.assertEqual(n[0, 1], 1)
        self.assertTrue(np.isnan(d[2, 3]))

    def test_bad_alignment(self):
        for seqs in [[], [''], ['AC', 'A'], ['APE'], ['AC U'], ['ß']]:
            with self.assertRaises(ValueError):
                pairwise_p_distance(seqs)

    def test_invalid_counts(self):
        for m, n in [(np.array([[1]]), np.array([[0]])),
                     (np.array([[-1]]), np.array([[0]])),
                     (np.array([[0]]), np.array([[np.nan]])),
                     (np.zeros((2, 1)), np.zeros((2, 1)))]:
            with self.assertRaises(ValueError):
                from_counts(m, n)

    def test_multiline_fasta_and_duplicate_names(self):
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / 'input.fna'
            source.write_text('>a description\nAC\ngt\n>b\nA-GT\n')
            self.assertEqual(read_alignment(source), (['a', 'b'], ['ACgt', 'A-GT']))
            source.write_text('>a\nAC\n>a\nGT\n')
            with self.assertRaises(ValueError):
                read_alignment(source)


if __name__ == '__main__':
    unittest.main()
