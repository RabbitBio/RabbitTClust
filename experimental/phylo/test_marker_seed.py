"""Sequence-only coordinate/strand/fallback-contract tests; no biological scores."""
import gzip
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent/'_build'))
from _marker_seed import Index, extract_regions

def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

class SeedTest(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.path=Path(self.temp.name)/'input.fna'
        rng=random.Random(712)
        self.ref=''.join(rng.choices('ACGT',k=450))
        self.index=Index([('a',self.ref)],8,32,3,32)

    def tearDown(self): self.temp.cleanup()

    def test_both_strands_and_original_coordinates(self):
        sequence='N'*300+self.ref+'N'*500+rc(self.ref)+'N'*300
        self.path.write_text('>ctg\n'+sequence+'\n')
        a=self.index.scan([str(self.path)],1)[0]
        b=self.index.scan([str(self.path)],2)[0]
        self.assertEqual(a['windows'],b['windows'])
        self.assertEqual(len(a['windows']),2)
        for w in a['windows']:
            self.assertEqual(w[5],sequence[w[2]:w[3]])
            self.assertEqual(w[4],len(sequence))

    def test_indel_and_ambiguous_breaks(self):
        sequence='N'*100+self.ref[:220]+'NNNNNNNNNNN'+self.ref[220:]+'N'*100
        self.path.write_text('>ctg\n'+sequence+'\n')
        w=self.index.scan([str(self.path)],1)[0]['windows']
        self.assertEqual(len(w),1)
        self.assertLessEqual(w[0][2],100)
        self.assertGreaterEqual(w[0][3],561)

    def test_duplicate_references_do_not_multiply_support(self):
        index=Index([('a',self.ref),('a',self.ref)],8,32,3,32)
        self.assertEqual(index.stats()['reference_sequences'],1)

    def test_no_hit_does_not_manufacture_locus(self):
        self.path.write_text('>ctg\n'+'N'*1000+'\n')
        self.assertEqual(self.index.scan([str(self.path)],1)[0]['windows'],[])

    def test_second_pass_only_searches_requested_genes(self):
        index=Index([('a',self.ref),('b',self.ref)],8,32,3,32)
        self.path.write_text('>c\n'+self.ref+'\n')
        result=index.scan([str(self.path)],2,[['b']])
        self.assertEqual({w[0] for w in result[0]['windows']},{'b'})
        self.assertEqual(index.scan([str(self.path)],1,[[]])[0]['windows'],[])

    def test_palindromic_seeds_preserve_both_orientations(self):
        ref=list(self.ref);masked=['N']*len(ref)
        for pos,half in ((30,'AAGC'),(120,'CTAG'),(230,'GACA')):
            seed=half+rc(half);ref[pos:pos+8]=seed;masked[pos:pos+8]=seed
        index=Index([('a',''.join(ref))],8,32,3,32)
        self.path.write_text('>c\n'+'N'*300+rc(''.join(masked))+'N'*300+'\n')
        windows=index.scan([str(self.path)],1)[0]['windows']
        self.assertEqual(len(windows),1)
        self.assertLessEqual(windows[0][2],300)
        self.assertGreaterEqual(windows[0][3],750)

    def test_gzip_extraction_and_range_check(self):
        path=self.path.with_suffix('.gz')
        with gzip.open(path,'wt') as stream: stream.write('>ctg\n'+self.ref+'\n')
        result=extract_regions([str(path)],[[('ctg',5,50,450,False),('ctg',5,50,450,True)]],2)
        self.assertEqual(result,[[self.ref[5:50],rc(self.ref[5:50])]])
        with self.assertRaises(RuntimeError): extract_regions([str(path)],[[('ctg',5,500,450,False)]],1)

    def test_duplicate_contig_rejected(self):
        self.path.write_text('>ctg\n'+self.ref+'\n>ctg\n'+self.ref+'\n')
        with self.assertRaises(RuntimeError): self.index.scan([str(self.path)],1)

if __name__=='__main__': unittest.main()
