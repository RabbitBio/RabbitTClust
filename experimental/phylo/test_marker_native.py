"""Exact native kernels checked against independent Python implementations."""
from pathlib import Path
import random
import sys
import unittest
import numpy as np

from dna_distance import pairwise_p_distance
from marker_columns import supported_columns
sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _marker_seed import pairwise_counts, project_columns


class NativeTest(unittest.TestCase):
    def test_counts_all_bit_and_tile_boundaries(self):
        rng=random.Random(713)
        for width in (1,63,64,65,129,1848):
            sequences=[''.join(rng.choices('ACGTacgt-RYSWKMBDHVN?.',k=width)) for _ in range(67)]
            sequences.extend([sequences[0],'-'*width,'N'*width])
            _,m,n,_=pairwise_p_distance(sequences)
            for threads in (1,4):
                actual_m,actual_n=pairwise_counts(sequences,threads)
                np.testing.assert_array_equal(m,actual_m)
                np.testing.assert_array_equal(n,actual_n)

    def test_bad_alignment(self):
        for rows in ([],[''],['AC','A'],['APE'],['A C'],['ß']):
            with self.assertRaises(ValueError): pairwise_counts(rows,1)
        with self.assertRaises(ValueError): pairwise_counts(['AC'],0)

    def test_columns_against_literal_path(self):
        rng=random.Random(718)
        for _ in range(200):
            rf=''.join(rng.choices('x..',k=200))
            aligned=''.join(rng.choices('ACGTacgtN.-',k=200))
            posterior=''.join(rng.choices('0123456789*.',k=200))
            original=''.join(c for c in aligned if c not in '.-').upper()
            width=rf.count('x'); start=width//4; end=3*width//4
            mapping=supported_columns(aligned,posterior,rf,original,width,start,end)
            expected=['-']*width
            for col,pos in mapping.items(): expected[col]=original[pos]
            self.assertEqual(project_columns(aligned,posterior,rf,original,width,start,end,True),''.join(expected))
            complete=''.join(c.upper() if c not in '.-' else '-' for c,s in zip(aligned,rf) if s== 'x')
            self.assertEqual(project_columns(aligned,posterior,rf,original,width,start,end,False),complete)

    def test_column_reconstruction_errors(self):
        for values in [('AC','**','xx','AG',2,0,2),('AC','*','xx','AC',2,0,2),
                       ('AC','**','xx','AC',3,0,3),('AC','**','xx','AC',2,0,3)]:
            with self.assertRaises(ValueError): project_columns(*values,True)


if __name__=='__main__': unittest.main()
