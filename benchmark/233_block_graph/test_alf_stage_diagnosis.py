"""Coordinate and shadow-replay tests; not a biological benchmark."""
import csv
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

from alf_stage_diagnosis import localized, pair_in_alignment
from extension_mechanism_ablation import payload_hash
from real_graph_compare import relation_segments
from external_benchmark import legacy_command

BINARY=pathlib.Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 and not sys.argv[1].startswith('-') else None


class StageDiagnosisTests(unittest.TestCase):
    def test_cigar_sample_both_strands(self):
        row=dict(block='7',qb='10',qe='16',rb='20',strand='+',cigar='2=1I1X1D2=')
        self.assertTrue(pair_in_alignment(row,13,22,7))
        self.assertFalse(pair_in_alignment(row,12,22,7))
        self.assertFalse(pair_in_alignment(row,13,22,8))
        row['strand']='-'
        self.assertTrue(pair_in_alignment(row,12,22,7))
        self.assertFalse(pair_in_alignment(row,13,22,7))

    def test_reversed_alias_coordinates(self):
        # Original x=column+100, reverse local q=109-x.
        left=localized({'b':[[0,10,1,100]]},dict(lo=102,hi=110,sign=-1,offset=109))
        right=localized({'b':[[0,10,-1,209]]},dict(lo=200,hi=208,sign=1,offset=200))
        self.assertEqual(relation_segments(left,right),[[0,8,1,0]])

    @unittest.skipUnless(BINARY,'requires native binary')
    def test_local_prefix_replay_is_read_only(self):
        rng=random.Random(61027)
        first='A'*25+''.join(rng.choice('ACGT') for _ in range(675))
        second=first[:150]+('C' if first[150]!='C' else 'G')+first[151:]
        with tempfile.TemporaryDirectory(prefix='local-shadow-test-') as directory:
            root=pathlib.Path(directory);fa=root/'input.fa';fa.write_text('>a\n'+first+'\n>b\n'+second+'\n')
            listing=root/'input.list';listing.write_text(str(fa)+'\n')
            flags=['--input-unit','record','--batch','32','-t','2','--compact-paths',
                '--batch-matching','verified','--sketch','bindash','--sketch-bins','64',
                '--terminal-window','64','--terminal-identity','.8','--rescue-anchor-scale','8',
                '--tile-scale','1000000000','--max-tile','4096']
            def run(name,extra):
                return subprocess.run(legacy_command([str(BINARY),'-i',str(listing),'-o',str(root/name),*flags,*extra]),capture_output=True,text=True)
            baseline=run('baseline',['--trace-search']);self.assertEqual(baseline.returncode,0,baseline.stderr)
            requests=root/'requests.tsv'
            header='id\ttask\ttarget\tqb\tqe\trb\tre\treverse\n'
            with (root/'baseline/trace_origins.tsv').open() as f:
                origins=[r for r in csv.DictReader(f,delimiter='\t') if r['node'].startswith('L')]
            q=max((r for r in origins if r['contig']=='1'),key=lambda r:int(r['end'])-int(r['start']))
            r=max((r for r in origins if r['contig']=='0'),key=lambda r:
                  min(int(r['end']),int(q['end']))-max(int(r['start']),int(q['start'])))
            lo=max(int(q['start']),int(r['start']));hi=min(int(q['end']),int(r['end']))
            self.assertGreaterEqual(hi-lo,128)
            def local(row):
                return (lo-int(row['start']),hi-int(row['start'])) if row['strand']=='+' else (int(row['end'])-hi,int(row['end'])-lo)
            qb,qe=local(q);rb,re=local(r);target=r['node'].split('_')[-1]
            request=f"p\t{q['node']}\t{target}\t{qb}\t{qe}\t{rb}\t{re}\t{int(q['strand']!=r['strand'])}\n"
            requests.write_text(header+request)
            replay=run('replay',['--snapshot-probe',str(requests)]);self.assertEqual(replay.returncode,0,replay.stderr)
            for name in ['blocks.fa.gz','intervals.tsv.gz']:
                self.assertEqual(payload_hash(root/'baseline'/name),payload_hash(root/'replay'/name))
            with (root/'replay/snapshot_probe.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertTrue(any(r['mode']=='direct' and r['status']=='aligned' for r in rows))
            before=int(q['node'].split('_')[-1])
            self.assertTrue(all(r['block']=='.' or int(r['block'])<before for r in rows))
            # The request cannot admit the query itself or any future residual.
            bad=root/'future.tsv';fields=request.rstrip().split('\t');fields[2]=str(before)
            bad.write_text(header+'\t'.join(fields)+'\n')
            result=run('future',['--snapshot-probe',str(bad)])
            self.assertNotEqual(result.returncode,0)
            self.assertIn('visibility mismatch',result.stderr)


if __name__=='__main__':unittest.main()
