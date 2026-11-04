"""Run the old input contract and new method controls against this build."""
import csv
import importlib.util
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from run import REPO

BUILD=Path(os.environ.get('RABBITTCLUST_TEST_BUILD',(REPO/'clust-budget').resolve().parent))

spec=importlib.util.spec_from_file_location('indexed_cli_tests',REPO/'benchmark/233_indexed/test_cli.py')
previous=importlib.util.module_from_spec(spec);spec.loader.exec_module(previous)
previous.BUILD=BUILD
NativeCli=previous.NativeCli

class MethodControls(unittest.TestCase):
    def test_default_full_candidates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=root/'tiny.fmh';listing=root/'input.list'
            paths=sorted((REPO/'tests/data/containment_scc').glob('*.fa'))
            listing.write_text(''.join(str(p)+'\n' for p in paths))
            def run(name,args):
                result=subprocess.run([str(BUILD/'clust-budget'),'-K','2','-t','2',
                    '-o',str(root/name),*map(str,args)],capture_output=True,text=True)
                self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                with (root/(name+'.candidates.tsv')).open() as f:
                    candidates=[r['path'] for r in csv.DictReader(f,delimiter='\t')]
                self.assertEqual(sorted(candidates),sorted(map(str,paths)))
                return (root/(name+'.members.tsv')).read_text()
            default=run('default',['-l','-i',listing,'-k','15','--scaled','1','-m','1','--save-sketch',cache])
            for name,count in [('zero','0'),('explicit',str(len(paths))),('oversized','5000')]:
                actual=run(name,['--load-sketch',cache,'--candidates',count,
                    '--selection-seed','123','--candidate-policy','stratified'])
                self.assertEqual(default,actual)
            # Balance changes weights, but must not reduce the default pool.
            run('weighted',['--load-sketch',cache,'--balance','1'])
            eager=run('eager',['--load-sketch',cache,'--eager-init','--fixed-lazy-batch',
                '--no-query-reuse','--scalar-counting','--no-sketch-dedup','--progress'])
            self.assertEqual(default,eager)
            self.assertTrue((root/'default.progress.tsv').exists())

    def test_fixed_pool_and_invalid_controls(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=root/'tiny.fmh';listing=root/'input.list'
            listing.write_text(''.join(str(p)+'\n' for p in sorted((REPO/'tests/data/containment_scc').glob('*.fa'))))
            def run(binary,args,ok=True):
                result=subprocess.run([str(BUILD/binary),*map(str,args)],capture_output=True,text=True)
                self.assertEqual(result.returncode==0,ok,result.stdout+result.stderr)
            run('clust-budget',['-l','-i',listing,'-k','15','--scaled','1','-m','1','-t','2',
                '-K','2','--candidates','4','--save-sketch',cache,'-o',root/'raw'])
            with (root/'raw.candidates.tsv').open() as f:
                paths=[r['path'] for r in csv.DictReader(f,delimiter='\t')]
            fixed=root/'candidates.list';fixed.write_text('\n'.join(paths)+'\n')
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidate-list',fixed,
                '--pool-coverage','-o',root/'fixed','-t','2'])
            self.assertEqual((root/'raw.members.tsv').read_text(),(root/'fixed.members.tsv').read_text())
            with (root/'fixed.pool_coverage.tsv').open() as f:
                for row in csv.DictReader(f,delimiter='\t'):
                    self.assertGreaterEqual(float(row['pool_max_jaccard']),float(row['selected_max_jaccard']))
            fixed.write_text(paths[0]+'\n'+paths[0]+'\n')
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidate-list',fixed,'-o',root/'bad'],False)
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidate-policy','unknown','-o',root/'bad'],False)
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidate-mix','2','-o',root/'bad'],False)
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidates','1','-o',root/'bad'],False)
            run('clust-budget',['--load-sketch',cache,'-K','2','--method','random','--pool-coverage','-o',root/'bad'],False)
            run('clust-strict',['--load-sketch',cache,'--order','unknown','-o',root/'bad'],False)

if __name__=='__main__':unittest.main()
