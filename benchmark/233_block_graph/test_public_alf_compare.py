"""MAF/coordinate arithmetic fixtures, not biological stress data."""
import pathlib
import tempfile
import unittest
from public_alf_compare import maf_columns, score_maps


class TruthTests(unittest.TestCase):
    def test_substitution_indel_reverse_and_partial_truth(self):
        # b is stored in reverse orientation. The central a base is an insertion.
        seqs={'a':'ACGTN','b':'ACTTN','c':'ACGT'}
        text=('##maf version=1\na score=0\n'
              's a 0 4 + 5 ACGT\n'
              's b 1 3 - 5 A-AG\n'
              's c 0 4 + 4 ACGT\n')
        # Reverse complement of b is NAAGT, interval [1,4) is AAG.
        with tempfile.TemporaryDirectory(prefix='maf-unit-') as d:
            path=pathlib.Path(d)/'truth.maf';path.write_text(text)
            truth,coverage=maf_columns(path,seqs,{n:n for n in seqs})
            self.assertEqual(coverage['covered_bases'],11)
            self.assertFalse(coverage['complete'])
            result=score_maps(truth,truth)['totals']
            self.assertEqual(result['truth_pairs'],10)
            self.assertEqual(result['precision'],1)
            # Unknown terminal positions are not false positives, even when the
            # predicted graph encodes an extra relationship between them.
            predicted={n:{k:[r[:] for r in rr] for k,rr in m.items()} for n,m in truth.items()}
            predicted['a']['unknown']=[[0,1,1,4]]
            predicted['b']['unknown']=[[0,1,1,4]]
            self.assertEqual(score_maps(truth,predicted)['totals'],result)
            path.write_text(text.replace('A-AG','A-TG'))
            with self.assertRaisesRegex(ValueError,'sequence/coordinate mismatch'):
                maf_columns(path,seqs,{n:n for n in seqs})

    def test_repeated_copies_and_short_columns_are_retained(self):
        seqs={'a':'ACAC','b':'AT'}
        text=('a\ns a 0 2 + 4 AC\ns a 2 2 + 4 AC\ns b 0 2 + 2 AT\n')
        with tempfile.TemporaryDirectory(prefix='maf-unit-') as d:
            path=pathlib.Path(d)/'truth.maf';path.write_text(text)
            truth,coverage=maf_columns(path,seqs,{n:n for n in seqs})
            self.assertTrue(coverage['complete'])
            self.assertEqual(coverage['blocks_below_128_columns'],1)
            result=score_maps(truth,truth)['totals']
            self.assertEqual(result['truth_pairs'],4)
            self.assertEqual(result['f1'],1)


if __name__=='__main__':unittest.main()
