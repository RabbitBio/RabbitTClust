"""Native input/cache and CLI regression checks; tiny deterministic fixtures."""
import csv
from pathlib import Path
import subprocess
import tempfile
import unittest
from run import BUILD,REPO

class NativeCli(unittest.TestCase):
    def test_cache_and_parent_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);listing=root/'input.list';cache=root/'tiny.fmh'
            listing.write_text(''.join(str(p)+'\n' for p in sorted((REPO/'tests/data/containment_scc').glob('*.fa'))))
            def run(binary,args,ok=True):
                p=subprocess.run([str(BUILD/binary),*map(str,args)],capture_output=True,text=True)
                self.assertEqual(p.returncode==0,ok,p.stdout+p.stderr)
            common=['-l','-i',listing,'-k','15','--scaled','1','-m','1','-t','2']
            run('clust-budget',[*common,'-K','2','--candidates','4','--save-sketch',cache,'-o',root/'raw'])
            with (root/'raw.representatives.tsv').open() as f:
                expected={int(r['cluster']):int(r['node_id']) for r in csv.DictReader(f,delimiter='\t')}
            first={};cluster=None
            for line in (root/'raw').read_text().splitlines():
                if line.startswith('the cluster '):cluster=int(line.split()[2])
                elif line.startswith('\t') and cluster not in first:first[cluster]=int(line.split('\t')[2])
            self.assertEqual(first,expected,'Native cluster first member must be the selected representative')
            run('clust-budget',['--load-sketch',cache,'-K','2','--candidates','4','-o',root/'cached','-t','1'])
            self.assertEqual((root/'raw.members.tsv').read_text(),(root/'cached.members.tsv').read_text())
            run('clust-strict',['--load-sketch',cache,'-o',root/'strict','-t','2'])
            run('clust-strict',['--load-sketch',cache,'--parents',root/'strict.parents','-o',root/'reused','-t','1'])
            def groups(path):
                with path.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
                pairs=set()
                for a in rows:
                    for b in rows:
                        if a['cluster']==b['cluster']:pairs.add((a['node_id'],b['node_id']))
                return pairs
            self.assertEqual(groups(root/'strict.members.tsv'),groups(root/'reused.members.tsv'))
            run('clust-budget',['--load-sketch',cache,'-i',listing,'-K','2','-o',root/'bad'],False)
            run('clust-budget',['--load-sketch',cache,'-K','20','-o',root/'bad'],False)
            broken=root/'broken.fmh';broken.write_bytes(cache.read_bytes()[:40])
            run('clust-strict',['--load-sketch',broken,'-o',root/'bad'],False)

if __name__=='__main__':unittest.main()
