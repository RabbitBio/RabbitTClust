"""Small interval/CIGAR arithmetic tests; no biological stress or accuracy set."""
import csv
import pathlib
import subprocess
import sys
import tempfile
import unittest
from real_bridge_diagnose import compose, invert, intersect, lift_bridge, REQUEST_HEADER, bridge_segments
from real_pair_diagnose import union

BINARY = sys.argv.pop(1) if len(sys.argv)>1 and not sys.argv[1].startswith('-') else None


def points(segments):
    return {(x,s*x+off) for lo,hi,s,off in segments for x in range(lo,hi)}


class BridgeArithmetic(unittest.TestCase):
    def test_composition_and_reverse_repeats(self):
        first=union([[0,10,1,5],[3,8,-1,15]])
        second=union([[4,12,1,20],[8,15,-1,30],[7,10,1,50]])
        expected={(x,z) for x,y in points(first) for y2,z in points(second) if y==y2}
        self.assertEqual(points(compose(first,second)),expected)
        self.assertEqual(points(invert(first)),{(y,x) for x,y in points(first)})
        self.assertEqual(points(intersect(first,second)),points(first)&points(second))

    def test_lift_no_gap_columns_and_duplicate_copy_dedup(self):
        edge=[[1,5,-1,10]]
        first={'1':[[0,6,1,100],[0,6,1,200]]}
        second={'2':[[4,12,-1,50]]}
        got=points(lift_bridge(edge,'1','2',first,second))
        expected={(a+offset,50-b) for a,b in points(edge) for offset in (100,200)}
        self.assertEqual(got,expected)

    def test_indel_projection_does_not_invent_inserted_columns(self):
        a=[[0,3,1,0],[4,7,1,-1]]
        b=[[0,2,1,0],[2,7,1,1]]
        self.assertEqual(points(compose(invert(a),b)),{(0,0),(1,1),(2,3),(3,5),(4,6),(5,7)})

    def run_probe(self,panel,requests,**options):
        if not BINARY: self.skipTest('no bridge executable supplied')
        with tempfile.TemporaryDirectory(prefix='bridge-arithmetic-') as d:
            root=pathlib.Path(d)
            (root/'panel.fa').write_text(''.join('>'+n+'\n'+s+'\n' for n,s in panel.items()))
            with (root/'requests.tsv').open('w') as f:
                w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(REQUEST_HEADER);w.writerows(requests)
            opts=dict(k=3,min_match=4,max_edits=128,identity=.95,terminal_window=4,terminal_identity=.8)
            opts.update(options)
            command=[BINARY,'--panel',str(root/'panel.fa'),'--requests',str(root/'requests.tsv'),'--output',str(root/'out.tsv')]
            for k,v in opts.items(): command+=['--'+k.replace('_','-'),str(v)]
            result=subprocess.run(command,text=True,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr)
            with (root/'out.tsv').open() as f:
                return list(csv.DictReader(f,delimiter='\t'))

    def test_forward_reverse_projection(self):
        rows=self.run_probe(dict(Q='ACGTACGA',A='ACGTACGA',B='TCGTACGT'),[
            ['id','Q','A',0,8,0,8,'+','8=','B',0,8,0,8,'-','8=']])
        self.assertEqual(rows[0]['status'],'accepted')
        self.assertEqual(rows[0]['reverse'],'1')
        self.assertEqual(points(bridge_segments(rows[0])),{(i,7-i) for i in range(8)})

    def test_pairwise_divergence_rejected_despite_two_valid_sources(self):
        q='A'*40; a='A'*15+'C'+'A'*24; b='A'*20+'G'+'A'*19
        rows=self.run_probe(dict(Q=q,A=a,B=b),[
            ['id','Q','A',0,40,0,40,'+','15=1X24=','B',0,40,0,40,'+','20=1X19=']],identity=.975)
        self.assertEqual(rows[0]['status'],'alignment_rejected')
        self.assertEqual(rows[0]['budget'],'1')

    def test_overlap_below_minimum_is_not_accepted(self):
        rows=self.run_probe(dict(Q='ACGTACGT',A='ACGTA',B='TACGT'),[
            ['id','Q','A',0,5,0,5,'+','5=','B',3,8,0,5,'+','5=']])
        self.assertEqual(rows[0]['status'],'projected_too_short')
        self.assertEqual(rows[0]['shared_query_columns'],'2')

    def test_shared_production_terminal_guard_clips_and_realigns(self):
        q='A'*1000; a='A'*980+'T'*10+'A'*10; b='A'*990+'G'*10
        rows=self.run_probe(dict(Q=q,A=a,B=b),[
            ['id','Q','A',0,1000,0,1000,'+','980=10X10=','B',0,1000,0,1000,'+','990=10X']],
            k=19,min_match=128,terminal_window=64)
        self.assertEqual(rows[0]['status'],'accepted')
        self.assertEqual(rows[0]['terminal_trimmed'],'1')
        self.assertEqual((rows[0]['ae'],rows[0]['be']),('980','980'))

    def test_reflexive_projection_is_explicit_noop(self):
        rows=self.run_probe(dict(Q='ACGTACGA',A='ACGTACGA'),[
            ['id','Q','A',0,8,0,8,'+','8=','A',0,8,0,8,'+','8=']])
        self.assertEqual(rows[0]['status'],'reflexive')


if __name__=='__main__': unittest.main()
