"""Independent checks for the offline added-error audit and rich rescue trace."""
import collections
import contextlib
import io
import json
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

from external_benchmark import convert, dump, legacy_command, rc
from rescue_error_audit import audit, mix, seeds, wrong_pairs, pair_key, screen_rules

GRAPH=pathlib.Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 else None


class RescueErrorTest(unittest.TestCase):
    def test_seed_coordinates(self):
        rng=random.Random(8129)
        for _ in range(100):
            s=''.join(rng.choice('ACGTN') for _ in range(100))
            expected=[];k=5
            for i in range(len(s)-k+1):
                part=s[i:i+k]
                if 'N' in part:continue
                a=int(''.join(str('ACGT'.index(b)) for b in part),4)
                b=int(''.join(str('ACGT'.index(b)) for b in rc(part)),4)
                if mix(min(a,b))%8==0:expected.append((min(a,b),i,b<a))
            self.assertEqual(list(seeds(s,8,k)),expected)

    def test_wrong_pairs_vs_explicit(self):
        rng=random.Random(701)
        for _ in range(100):
            truth=[[(rng.choice('AB'),rng.randrange(5)) for _ in range(20)] for g in range(4)]
            columns=collections.defaultdict(list)
            for g in range(4):
                for p in range(20):columns[rng.randrange(12)].append((str(g),p))
            expected=set()
            for positions in columns.values():
                for i,(g,p) in enumerate(positions):
                    for h,q in positions[i+1:]:
                        if g!=h and truth[int(g)][p]!=truth[int(h)][q]:
                            expected.add(pair_key((int(g),p),(int(h),q)))
            self.assertEqual(wrong_pairs(columns,{str(g):g for g in range(4)},truth),expected)

    def test_no_false_claim_from_empty_screen(self):
        self.assertTrue(all(r['rejected_events']==0 for r in screen_rules([]).values()))

    @unittest.skipUnless(GRAPH,'requires native binary')
    def test_audit_same_graph(self):
        rng=random.Random(801)
        with tempfile.TemporaryDirectory(prefix='rescue_error_test_') as td:
            root=pathlib.Path(td);ancestor=''.join(rng.choice('ACGT') for _ in range(700));paths=[];truth=[]
            for g in range(3):
                sequence=''.join('ACGT'[('ACGT'.index(b)+1)%4] if i%100==g*23+7 else b for i,b in enumerate(ancestor))
                mapping=[['A',i] for i in range(len(sequence))]
                if g==2:sequence=rc(sequence);mapping.reverse()
                path=root/f'{g}.fa';path.write_text('>seq\n'+sequence+'\n');paths.append(path);truth.append(mapping)
            dataset=root/'data';convert(paths,dataset,{});dump(dataset/'truth.json',truth)
            graph=root/'graph'
            subprocess.run(legacy_command([str(GRAPH),'-i',str(dataset/'input.list'),'-o',str(graph),'-t','2',
                            '--batch','32','--batch-matching','verified','--sketch','bindash',
                            '--sketch-bins','64','--rescue-anchor-scale','8','--trace-search']),check=True,capture_output=True)
            with contextlib.redirect_stdout(io.StringIO()):audit(dataset,graph,graph,root/'audit')
            result=json.loads((root/'audit/summary.json').read_text())
            self.assertEqual(result['added_wrong_pairs'],0)
            self.assertEqual(result['removed_wrong_pairs'],0)
            self.assertEqual(result['baseline'],result['rescue'])
            with self.assertRaises(FileExistsError):audit(dataset,graph,graph,root/'audit')


if __name__=='__main__':unittest.main()
