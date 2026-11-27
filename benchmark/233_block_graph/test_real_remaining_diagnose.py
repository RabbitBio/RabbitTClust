"""Small coordinate/delta arithmetic tests; no biological simulation."""
import pathlib
import tempfile
import unittest
from real_remaining_diagnose import alignment_blocks,monotone_groups,mask_pairs,near_boundaries
from real_bridge_diagnose import points
from real_pair_diagnose import union


class RemainingArithmetic(unittest.TestCase):
    def test_monotone_indels_keep_context_but_split_copy_return(self):
        rows=[[0,5,1,10],[7,10,1,9],[12,17,1,-12],[20,23,-1,100],[24,27,-1,98]]
        groups=monotone_groups(rows)
        self.assertEqual(groups,[rows[:2],rows[2:3],rows[3:]])
        self.assertEqual(set().union(*(points(g) for g in groups)),points(rows))

    def test_ambiguity_on_either_endpoint(self):
        relation=union([[0,10,1,20],[0,10,-1,40]])
        am=[[2,4,1,0]];bm=[[24,26,1,0]]
        expected={(x,y) for x,y in points(relation) if 2<=x<4 or 24<=y<26}
        self.assertEqual(points(mask_pairs(relation,am,bm)),expected)

    def test_boundary_mask_counts_bases_not_entire_run(self):
        self.assertEqual(points(near_boundaries([0,10,20],20,2)),
                         {(i,i) for i in [0,1,8,9,10,11,18,19]})

    def test_delta_consecutive_indels_and_reverse(self):
        with tempfile.TemporaryDirectory(prefix='remaining-arithmetic-') as d:
            p=pathlib.Path(d)/'small.delta'
            p.write_text('r q\nNUCMER\n>r q 9 7\n1 9 7 1 3 3 0\n4\n1\n0\n')
            blocks=alignment_blocks(p,[dict(edit_distance=3)])
        self.assertEqual(blocks[0]['segments'],[[0,3,-1,6],[5,9,-1,8]])
        self.assertEqual(blocks[0]['max_gap'],2)
        self.assertEqual(blocks[0]['min_span'],7)
        self.assertAlmostEqual(blocks[0]['unit_identity'],2/3)


if __name__=='__main__':unittest.main()
