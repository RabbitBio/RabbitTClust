import tempfile
from pathlib import Path
import unittest

from marker_columns import partial_hits, read_stockholm, supported_columns, add_columns


class MarkerColumnTests(unittest.TestCase):
    def test_gap_insertion_uncertainty_and_partial_coordinates(self):
        mapping = supported_columns('ggA-CtGTaa', '**9.9*8***', '..xxx.xx..', 'GGACTGTAA', 5)
        self.assertEqual(mapping, {0: 2, 2: 3, 4: 6})
        self.assertEqual(add_columns('-----', 'GGACTGTAA', mapping), 'A-C-T')
        with self.assertRaises(ValueError):
            add_columns('A----', 'GGACTGTAA', mapping)
        with self.assertRaises(ValueError):
            supported_columns('AC', '**', 'xx', 'AG', 2)

    def test_coordinate_range_and_ambiguity(self):
        self.assertEqual(supported_columns('ACNG', '****', 'xxxx', 'ACNG', 4, 1, 4), {1: 1, 3: 3})
        with self.assertRaises(ValueError):
            supported_columns('AC', '**', 'xx', 'ACG', 2)

    def test_interleaved_stockholm(self):
        text = '# STOCKHOLM 1.0\nq AC\n#=GR q PP 9*\n#=GC RF xx\n\nq gT\n#=GR q PP *8\n#=GC RF .x\n//\n'
        with tempfile.TemporaryDirectory() as directory:
            file = Path(directory)/'x.sto'
            file.write_text(text)
            self.assertEqual(read_stockholm(file), ({'q': 'ACgT'}, {'q': '9**8'}, 'xx.x'))

    def test_coverage_rejection_only_and_old_calls_preserved(self):
        h = dict(gene='g', contig='c', start=10, end=110, strand='+', coverage=.6, evalue=1e-20, score=100.)
        chosen, skipped = partial_hits([h], {})
        self.assertEqual(chosen, {'g': h})
        self.assertEqual(partial_hits([h], {'g': h})[0], {})
        self.assertEqual(partial_hits([dict(h, coverage=.9)], {})[1]['g'], 'not_a_coverage_only_rejection')
        self.assertEqual(partial_hits([h, dict(h, start=200, end=300)], {})[1]['g'], 'multiple_segments_unresolved')
        self.assertEqual(partial_hits([h], {'other': dict(h)})[1]['g'], 'existing_marker_overlap')
        self.assertEqual(partial_hits([h, dict(h, start=15, end=105, score=90)], {})[0], {'g': h})


if __name__ == '__main__':
    unittest.main()
