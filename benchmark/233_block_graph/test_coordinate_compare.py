"""Small coordinate/format unit fixtures, not biological performance datasets."""
import csv
import pathlib
import random
import subprocess
import tempfile
import unittest

from graph_coordinate_export import gfa, header, record

HERE = pathlib.Path(__file__).resolve().parent
BIN = HERE/'coordinate_compare'
COMP = str.maketrans('ACGT', 'TGCA')


def write_map(path, seqs, maps):
    with path.open('wb') as out:
        header(out, len(seqs))
        for name, seq in seqs.items():
            record(out, name, len(seq), maps[name])


def brute(seqs, maps, a, b):
    def columns(name):
        result = {}
        for lo, hi, s, off in maps[name]:
            for col in range(lo, hi):
                q = s*col+off
                base = seqs[name][q]
                if base not in 'ACGT':
                    continue
                if s == -1:
                    base = base.translate(COMP)
                result[q] = col, base
        return result
    aa, bb = columns(a), columns(b)
    return {(p, q) for p, x in aa.items() for q, y in bb.items() if x == y}


class CoordinateTests(unittest.TestCase):
    def run_compare(self, root, seqs, maps):
        fa = root/'in.fa'
        fa.write_text(''.join('>'+n+'\n'+s+'\n' for n,s in seqs.items()))
        args = [str(BIN), str(fa), str(root/'out.tsv'), '2']
        for name, mapping in maps.items():
            path = root/(name+'.bin')
            write_map(path, seqs, mapping)
            args.append(name+'='+str(path))
        subprocess.run(args, check=True, capture_output=True)
        with (root/'out.tsv').open() as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        for row in rows:
            sets = {n:brute(seqs,m,row['first'],row['second']) for n,m in maps.items()}
            for name, pairs in sets.items():
                self.assertEqual(int(row[name]), len(pairs))
            names = list(sets)
            for i,a in enumerate(names):
                for b in names[i+1:]:
                    self.assertEqual(int(row[a+'&'+b]), len(sets[a]&sets[b]))

    def test_orientation_repeats_missing_and_crossing(self):
        # Finite randomized integer-coordinate checks against literal pair sets.
        rng = random.Random(519)
        with tempfile.TemporaryDirectory(prefix='coordinate-unit-') as folder:
            root = pathlib.Path(folder)
            seqs = {n:''.join(rng.choice('ACGTNR') for _ in range(41)) for n in ('a','b','c')}
            maps = {}
            for name in ('x','y','z'):
                maps[name] = {}
                for n,s in seqs.items():
                    rr = []
                    for p in range(len(s)):
                        if rng.random()<.1:
                            continue
                        col, sign = rng.randrange(19), rng.choice([-1,1])
                        rr.append((col,col+1,sign,p-sign*col))
                    maps[name][n] = rr
            self.run_compare(root,seqs,maps)

    def test_split_invariance_and_reverse_runs(self):
        with tempfile.TemporaryDirectory(prefix='coordinate-unit-') as folder:
            seqs={'a':'ACGTACGTN','b':'NACGTACGT','c':'ACGTTCGTR'}
            whole={'a':[(0,9,1,0)],'b':[(0,9,-1,8)],'c':[(0,9,1,0)]}
            split={n:[(lo,4,s,o),(4,hi,s,o)] for n,rr in whole.items() for lo,hi,s,o in rr}
            self.run_compare(pathlib.Path(folder),seqs,{'whole':whole,'split':split})

    def test_gfa_reconstruction_normalization_and_links(self):
        with tempfile.TemporaryDirectory(prefix='coordinate-unit-') as folder:
            root=pathlib.Path(folder)
            text=('H\tVN:Z:1.0\nS\t1\tACG\nS\t2\tN\n'
                  'L\t1\t+\t1\t+\t0M\nL\t1\t+\t2\t+\t0M\nL\t1\t-\t2\t+\t0M\n'
                  'P\ta\t1+,1+,2+\t*\nP\tb\t1-,1-,2+\t*\n')
            path=root/'in.gfa';path.write_text(text)
            seqs={'a':'ACGACGN','b':'CGTCGTR'}
            stats=gfa(path,seqs,root/'ok.bin')
            self.assertEqual(stats['exact_reconstruction_paths'],1)
            self.assertEqual(stats['normalized_reconstruction_paths'],2)
            path.write_text(text.replace('L\t1\t-\t2\t+\t0M\n',''))
            with self.assertRaisesRegex(ValueError,'path edge missing'):
                gfa(path,seqs,root/'bad.bin')


if __name__ == '__main__':
    unittest.main()
