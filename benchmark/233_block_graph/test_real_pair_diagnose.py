"""Pure interval and CIGAR arithmetic checks, not biological simulations."""
import pathlib
import tempfile
import unittest
from real_pair_diagnose import subtract, union, delta_segments, multiple_targets
from real_pair_trace_analysis import event_alignment


def points(segments):
    return {(x,s*x+off) for lo,hi,s,off in segments for x in range(lo,hi)}


class PairArithmetic(unittest.TestCase):
    def test_multiple_partners_excludes_single_crossing(self):
        self.assertEqual(points(multiple_targets([[0,5,1,0],[0,5,-1,4]])), {(0,0),(1,1),(3,3),(4,4)})

    def test_subtraction_with_reverse_crossing_and_repeats(self):
        a = union([[0,10,1,0],[2,7,-1,10],[3,11,1,20]])
        b = union([[1,4,1,0],[2,6,-1,6],[6,12,1,20]])
        self.assertEqual(points(subtract(a,b)), points(a)-points(b))

    def test_event_alignment_reverse_node_and_indels(self):
        row = dict(strand='-',qb='2',qe='7',rb='10',cigar='1=1I2=1D1X')
        self.assertEqual(points(event_alignment(row,1,100)), {(106,10),(104,11),(103,12),(102,14)})
        self.assertEqual(points(event_alignment(row,-1,200)), {(194,10),(196,11),(197,12),(198,14)})

    def test_delta_deletion_insertion_and_reverse(self):
        # ACGT / ACT: delete reference G. Reverse query AGT has rc ACT.
        for query, coords in [('ACT','1 3'),('AGT','3 1')]:
            with tempfile.TemporaryDirectory() as d:
                path = pathlib.Path(d)/'tiny.delta'
                path.write_text(f'r q\nNUCMER\n>r q 4 3\n1 4 {coords} 1 1 0\n3\n0\n')
                segments, _ = delta_segments(path,('ACGT',query))
                expected = {(0,0),(1,1),(3,2)} if coords == '1 3' else {(0,2),(1,1),(3,0)}
                self.assertEqual(points(segments),expected)
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d)/'tiny.delta'
            path.write_text('r q\nNUCMER\n>r q 3 4\n1 3 1 4 1 1 0\n-3\n0\n')
            segments,_ = delta_segments(path,('ACT','ACGT'))
            self.assertEqual(points(segments),{(0,0),(1,1),(2,3)})


if __name__ == '__main__': unittest.main()
