"""Independent checks of MST weight, tree center, stable traversal and inputs."""
import csv
import gzip
import json
import math
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

from external_benchmark import convert, rc
from external_quality import score
from order_ablation import mst_order

HELPER = pathlib.Path(sys.argv.pop(1)).resolve() if len(sys.argv) > 1 else None


class OrderTests(unittest.TestCase):
    def test_kruskal_against_independent_prim(self):
        rng = random.Random(761)
        for trial in range(150):
            n = rng.randrange(1, 30)
            d = [[0.] * n for _ in range(n)]
            for i in range(n):
                for j in range(i+1, n):
                    d[i][j] = d[j][i] = rng.randrange(65)/64
            seen, weight = {0}, 0
            while len(seen) < n:
                edge = min((d[i][j], j) for i in seen for j in range(n) if j not in seen)
                weight += edge[0]; seen.add(edge[1])
            actual = mst_order(d)
            self.assertAlmostEqual(actual['tree_weight'], weight)
            self.assertEqual(sorted(actual['order']), list(range(n)))
            self.assertEqual(actual, mst_order(d))

    def test_known_tree_center_dfs_ties_and_invalid(self):
        n = 6
        distances = [[0 if i == j else (.1 if abs(i-j) == 1 else .9) for j in range(n)] for i in range(n)]
        result = mst_order(distances)
        self.assertEqual(result['root'], 2)
        self.assertEqual(result['order'], [2, 1, 0, 3, 4, 5])
        self.assertEqual(result['eccentricities'], [5, 4, 3, 3, 4, 5])
        ties = mst_order([[0 if i == j else .5 for j in range(n)] for i in range(n)])
        self.assertEqual(ties['root'], 0)
        self.assertEqual(ties['order'], list(range(n)))
        for invalid in [[], [[0, .3]], [[0, .3], [.4, 0]], [[0, math.nan], [math.nan, 0]], [[1]]]:
            with self.assertRaises(ValueError): mst_order(invalid)

    def test_truth_permutation_and_conversion(self):
        truth = [[['X', 0], ['Y', 1]], [['X', 0]], [['Y', 1], ['X', 2], ['Y', 1]]]
        names = [f'g{i:06d}#1#c000000' for i in range(3)]
        columns = {1: [(names[0], 0), (names[1], 0)], 2: [(names[0], 1), (names[2], 2)]}
        before = score(columns, names, truth)
        order = [2, 0, 1]
        translate = {names[old]: names[new] for new, old in enumerate(order)}
        after = score({k: [(translate[n], p) for n, p in v] for k, v in columns.items()},
                      names, [truth[i] for i in order])
        self.assertEqual(before, after)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            paths = [root/f'{i}.fa' for i in range(3)]
            for path, sequence in zip(paths, ['AC', 'G', 'CTA']):
                path.write_text('>same\n'+sequence+'\n')
            convert([paths[i] for i in order], root/'dataset', dict(order=order))
            with (root/'dataset'/'contigs.tsv').open() as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual([int(r['length']) for r in rows], [3, 2, 1])
            self.assertEqual((root/'dataset'/'input.list').read_text().splitlines(), [str(paths[i]) for i in order])

    @unittest.skipIf(HELPER is None, 'native helper not supplied')
    def test_native_bindash_contigs_reverse_threads_and_permutation(self):
        rng = random.Random(9921)
        a, b = [''.join(rng.choice('ACGT') for _ in range(2400)) for _ in range(2)]
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            paths = []
            c = ''.join(rng.choice('ACGT') for _ in range(2400))
            for i, seqs in enumerate([[a, b], [b, a], [rc(b), rc(a)], [a+'N'*20+b], [a], [c]]):
                path = root/f'{i}.fa.gz'
                with gzip.open(path, 'wt') as f:
                    for sequence in seqs: f.write('>record\n'+sequence+'\n')
                paths.append(path)
            listing = root/'input.list'
            def run(order, threads):
                listing.write_text(''.join(str(paths[i])+'\n' for i in order))
                p = subprocess.run([str(HELPER), str(listing), str(threads)], capture_output=True, text=True, check=True)
                return json.loads(p.stdout)['distances']
            d = run(list(range(6)), 1)
            self.assertEqual(d, run(list(range(6)), 8))
            self.assertEqual(d[0][:4], [0]*4)
            self.assertGreater(d[0][4], 0)
            self.assertEqual(d[4][5], 1.)
            for row in d:
                self.assertTrue(all(math.isfinite(value) and 0 <= value <= 1 for value in row))
            order = [4, 2, 0, 3, 1, 5]
            self.assertEqual(run(order, 8), [[d[i][j] for j in order] for i in order])
            listing.write_text(str(root/'missing.fa')+'\n')
            self.assertNotEqual(subprocess.run([str(HELPER), str(listing), '1'], capture_output=True).returncode, 0)


if __name__ == '__main__':
    unittest.main()
