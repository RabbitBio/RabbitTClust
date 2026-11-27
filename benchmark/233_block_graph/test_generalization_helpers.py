"""Coordinate and bounded-interval interface tests, not biological stress tests."""
import csv
import pathlib
import subprocess
import sys
import tempfile
import unittest
from generalization_ablation import exact_union,unambiguous_pairs
from real_pair_diagnose import delta_segments
from real_bridge_diagnose import points,count

BINARY=sys.argv.pop(1) if len(sys.argv)>1 and not sys.argv[1].startswith('-') else None


class GeneralizationHelpers(unittest.TestCase):
    def test_ambiguity_mask_both_strands(self):
        runs=exact_union([[0,6,1,0],[0,6,-1,5]])
        a,b='ACNTGT','ACGTNG'
        expected={(x,y) for x,y in points(runs) if a[x] in 'ACGT' and b[y] in 'ACGT'}
        result=unambiguous_pairs(runs,a,b)
        self.assertEqual(points(result),expected)
        self.assertEqual(count(result),len(expected))

    def test_delta_ambiguity_is_bounded_not_ignored(self):
        with tempfile.TemporaryDirectory(prefix='delta-arithmetic-') as d:
            p=pathlib.Path(d)/'a.delta'
            p.write_text('a b\nNUCMER\n>a b 4 4\n1 4 1 4 0 0 0\n0\n')
            with self.assertRaises(ValueError):delta_segments(p,('ANCT','ATCT'))
            runs,stats=delta_segments(p,('ANCT','ATCT'),allow_ambiguous=True)
            self.assertEqual(stats[0]['ambiguous_aligned_columns'],1)
            self.assertEqual(count(unambiguous_pairs(runs,'ANCT','ATCT')),3)
            # An unexplained ACGT mismatch is still an error.
            with self.assertRaises(ValueError):delta_segments(p,('ANCT','ATCA'),allow_ambiguous=True)
            p.write_text('a b\nNUCMER\n>a b 4 4\n1 4 1 4 2 2 0\n0\n')
            with self.assertRaises(ValueError):delta_segments(p,('ANCT','ATCT'),allow_ambiguous=True)

    def test_cross_diagonal_pair_deduplication(self):
        runs=[[0,9,1,0],[0,9,-1,8],[2,6,1,0],[4,9,1,30]]
        normalized=exact_union(runs)
        self.assertEqual(points(normalized),points(runs))
        self.assertEqual(count(normalized),len(points(runs)))

    def test_bounded_direct_control_interface(self):
        if not BINARY:self.skipTest('no interval probe')
        with tempfile.TemporaryDirectory(prefix='interval-arithmetic-') as d:
            p=pathlib.Path(d)
            (p/'panel.fa').write_text('>q\nACGTACGA\n>r\nTCGTACGT\n>bad\nAAAAAAAA\n')
            (p/'requests.tsv').write_text('id\tquery\treference\tqb\tqe\trb\tre\treverse\n'
                'reverse\tq\tr\t0\t8\t0\t8\t1\n'
                'short\tq\tr\t0\t3\t5\t8\t1\n'
                'reject\tq\tbad\t0\t8\t0\t8\t0\n')
            command=[BINARY,'--panel',str(p/'panel.fa'),'--requests',str(p/'requests.tsv'),
                     '--output',str(p/'out.tsv'),'--k','3','--min-match','4','--max-edits','128',
                     '--identity','.95','--terminal-window','4','--terminal-identity','.8']
            result=subprocess.run(command,text=True,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr)
            with (p/'out.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual([r['status'] for r in rows],['aligned','interval_short','alignment_rejected'])
            self.assertEqual((rows[0]['strand'],rows[0]['cigar']),('-','8='))
            # Results cannot be accidentally overwritten.
            self.assertNotEqual(subprocess.run(command,capture_output=True).returncode,0)


if __name__=='__main__':unittest.main()
