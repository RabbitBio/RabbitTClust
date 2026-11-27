"""Small independent coordinate and counterfactual isolation checks."""
import csv
import json
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

from external_benchmark import convert, dump, legacy_command, rc, sha
from truth_probe import audit, cigar_pairs, runs

PROBE = pathlib.Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 else None
GRAPH = pathlib.Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 else None


class TruthProbeTest(unittest.TestCase):
    def test_cigar_coordinates(self):
        self.assertEqual(list(cigar_pairs(10,16,20,False,'2=1I1X1D2=')),
                         [(10,20),(11,21),(13,22),(14,24),(15,25)])
        self.assertEqual(list(cigar_pairs(10,16,20,True,'2=1I1X1D2=')),
                         [(15,20),(14,21),(12,22),(11,24),(10,25)])

    def test_family_copy_runs(self):
        mapping=[('A',i) for i in range(5)]+[('new',0)]+[('A',i) for i in range(8,12)]
        mapping += [('A',i) for i in range(5)]
        parts,lookup=runs(mapping)
        self.assertEqual(lookup[0],lookup[9])
        self.assertNotEqual(lookup[9],lookup[10])
        self.assertNotEqual(lookup[4],lookup[5])
        self.assertEqual(parts[lookup[0]][1][8],6)
        backward,where=runs(list(reversed(mapping[:10])))
        self.assertEqual(len([p for p in backward if p[0]=='A']),1)
        self.assertEqual(where[0],where[-1])

    @unittest.skipUnless(PROBE and GRAPH,'requires native binaries')
    def test_end_to_end(self):
        rng=random.Random(2031)
        with tempfile.TemporaryDirectory(prefix='truth_probe_test_') as d:
            root=pathlib.Path(d); paths=[]; truth=[]
            ancestor=''.join(rng.choice('ACGT') for _ in range(700))
            for g in range(3):
                seq=''.join('ACGT'[('ACGT'.index(b)+1)%4] if i%100==g*19+3 else b
                            for i,b in enumerate(ancestor))
                mapping=[['A',i] for i in range(700)]
                if g==2: seq=rc(seq);mapping.reverse()
                p=root/f'{g}.fa';p.write_text('>sequence\n'+seq+'\n');paths.append(p);truth.append(mapping)
            dataset=root/'dataset';convert(paths,dataset,dict(test=True));dump(dataset/'truth.json',truth)
            graph=root/'graph'
            subprocess.run(legacy_command([str(GRAPH),'-i',str(dataset/'input.list'),'-o',str(graph),'-t','2',
                            '--batch','32','--batch-matching','verified','--trace-search',
                            '--sketch','bindash','--sketch-bins','64']),check=True,capture_output=True)
            audit(dataset,graph,root/'audit',PROBE)
            result=json.loads((root/'audit/summary.json').read_text())
            self.assertTrue(result['pre_post_coordinate_projection_identical'])
            self.assertEqual(result['quality']['true_pairs'],2100)
            self.assertEqual(sum(result['earliest_recovery_classification'].values()),result['diagnosed_pair_bases'])
            self.assertEqual(result['actual_trace_distinct_correct_pairs_absent_in_final'].get('committed',0),0)
            # A future exact copy must not bypass the prefix visibility limit.
            reference=min(ancestor,rc(ancestor));q=reference[:100]+('A' if reference[100]!='A' else 'C')+reference[101:]
            panel=root/'panel.fa';panel.write_text('>0\n'+reference+'\n>1\n'+q+'\n')
            request=root/'requests.tsv';request.write_text('p\tsearch\t0\t1\t0\t700\t0\t700\t0\t'+q+'\t.\n')
            output=root/'responses.tsv'
            subprocess.run([str(PROBE),str(panel),str(request),str(output)],check=True,capture_output=True)
            with output.open() as f:
                rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual({r['mode'] for r in rows},{'normal','forced','isolated','all_chains','dense','oracle'})
            for row in rows:
                if row['matches']!='.':
                    self.assertTrue(all(m.split(',')[0]=='0' for m in row['matches'].split(';')))
            self.assertNotEqual(rows[-1]['matches'],'.')
            before=sha(output)
            self.assertNotEqual(subprocess.run([str(PROBE),str(panel),str(request),str(output)],capture_output=True).returncode,0)
            self.assertEqual(before,sha(output))


if __name__=='__main__': unittest.main()
