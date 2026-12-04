import copy
from pathlib import Path
import tempfile
import unittest
import numpy as np

from marker_pipeline import complete_missing, read_hits, select_hits, restore_hit, MemoryBudget


def hit(gene='a',start=100,end=400,score=100,strand='+',coverage=1):
    return dict(gene=gene,contig='c',start=start,end=end,score=score,strand=strand,
        coverage=coverage,evalue=1e-20)


class PipelineTest(unittest.TestCase):
    def test_restoration_does_not_mutate_shared_hit(self):
        h=dict(hit(),envelope_from=90,envelope_to=410,target_length=500)
        before=dict(h)
        i,a,edge=restore_hit(h,(3,'c3',1000,1500,5000,'A'*500))
        j,b,_=restore_hit(h,(4,'c4',2000,2500,6000,'A'*500))
        self.assertEqual((i,j,a['start'],b['start']),(3,4,1100,2100))
        self.assertEqual(h,before)
        self.assertFalse(edge)
        self.assertEqual((a['envelope_from'],b['target_length']),(1090,6000))

    def test_memory_budget_invalid(self):
        for x in (0,-1,float('nan'),float('inf')):
            with self.assertRaises(ValueError): MemoryBudget(x)

    def test_duplicate_window_is_not_duplicate_copy(self):
        self.assertEqual(set(select_hits([hit(),hit(start=101,end=399,score=99)])),{'a'})
        self.assertEqual(select_hits([hit(),hit(start=500,end=800)]),{})

    def test_opposite_strands_are_distinct_loci(self):
        self.assertEqual(select_hits([hit(),hit(strand='-')]),{})

    def test_profile_and_overlap_gates_unchanged(self):
        self.assertEqual(select_hits([hit(coverage=.69)]),{})
        self.assertEqual(select_hits([hit(),hit(gene='b',start=350,end=650)]),{})
        self.assertEqual(set(select_hits([hit(),hit(gene='b',start=390,end=650)])),{'a','b'})

    def test_missing_completion_keeps_observed_and_zero_edges(self):
        raw=np.array([[0,0,np.nan],[0,0,.2],[np.nan,.2,0.]])
        result,count=complete_missing(raw)
        self.assertEqual(count,1)
        self.assertEqual(result[0,2],.2)
        np.testing.assert_array_equal(result[np.isfinite(raw)],raw[np.isfinite(raw)])
        with self.assertRaises(ValueError): complete_missing(np.array([[0,np.nan],[np.nan,0.]]))

    def test_hit_coordinates_both_strands(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'hits.tbl'
            path.write_text('c - gene - 2 99 51 150 40 160 500 + 1e-20 80 0 x\n'
                'c - gene - 2 99 450 351 460 340 500 - 1e-20 80 0 x\n')
            a,b=read_hits(path,{'gene':100})
            self.assertEqual((a['start'],a['end'],b['start'],b['end']),(50,150,350,450))
            self.assertEqual(a['coverage'],.98)


if __name__=='__main__': unittest.main()
