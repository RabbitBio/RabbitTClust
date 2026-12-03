"""Correctness/invariance tests, not a biological accuracy benchmark."""
import copy
import json
import os
from pathlib import Path
import random
import sys
import tempfile
import unittest

import dendropy
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

sys.path.insert(0, os.environ.get('RABBIT_PHYLO_NATIVE_DIR', str(Path(__file__).resolve().parent / '_build')))
from _native import Store
from assemble import assemble, checked_names, edge_lengths
from selection import select_backbone, random_backbone, proportional_backbone, proportional_quotas
from run import build_parser, resolve_selection


def document(rows):
    return {'fields': ['edge_num', 'likelihood', 'like_weight_ratio', 'distal_length', 'pendant_length'],
            'tree': '((A:1{0},B:1{1}):2{2},C:3{3},D:4{4});',
            'placements': [{'n': [name], 'p': [[edge, 0, 1, distal, pendant]]}
                           for name, edge, distal, pendant in rows]}


class AssemblyTests(unittest.TestCase):
    def test_ties_endpoints_and_audit(self):
        rows = [('X', 0, .25, .1), ('Y', 0, .75, .2), ('Z', 0, .75, .3),
                ('P', 0, 0., 0.), ('W', 2, 0., .4), ('V', 2, 2., .5), ('T', 3, 3., .6)]
        query = [row[0] for row in rows]
        first, stats = assemble(document(rows), list('ABCD'), query)
        second, _ = assemble(document(rows[::-1]), list('ABCD'), query, audit=False)
        self.assertEqual(edge_lengths(first, list('ABCD') + query), edge_lengths(second, list('ABCD') + query))
        self.assertTrue(stats['backbone_splits_and_tip_edges_preserved'])
        leaves = {node.taxon.label: node for node in first.leaf_node_iter()}
        self.assertIs(leaves['Y'].parent_node, leaves['Z'].parent_node)
        self.assertIs(leaves['V'].parent_node, leaves['T'].parent_node)
        distances = first.phylogenetic_distance_matrix()
        for a, b, wanted in [('X', 'A', .35), ('X', 'B', 1.85), ('X', 'Y', .8),
                              ('Y', 'Z', .5), ('P', 'A', 0.), ('W', 'A', 1.4),
                              ('V', 'A', 3.5), ('T', 'V', 1.1)]:
            self.assertAlmostEqual(distances(leaves[a].taxon, leaves[b].taxon), wanted, places=12)

    def test_fail_closed(self):
        for rows, queries in [([('X', 0, .2, .3)], ['X', 'Y']),
                              ([('X', -1, .2, .3)], ['X']),
                              ([('X', 0, 2., .3)], ['X']),
                              ([('X', 0, .2, -.3)], ['X']),
                              ([('X', 0, .2, .3), ('X', 1, .2, .3)], ['X'])]:
            with self.assertRaises(ValueError):
                assemble(document(rows), list('ABCD'), queries)

    def test_unresolved_and_zero_edges(self):
        data = document([('X', 0, 1., .2), ('Y', 1, 1., .3)])
        data['tree'] = '(A:1{0},B:1{1},C:1{2},D:1{3});'
        tree, stats = assemble(data, list('ABCD'), list('XY'))
        self.assertEqual(len(tree.seed_node.child_nodes()), 6)
        data = document([('X', 0, 0., 0.), ('Y', 0, 0., .2)])
        data['tree'] = data['tree'].replace('A:1{0}', 'A:0{0}')
        tree, stats = assemble(data, list('ABCD'), list('XY'))
        self.assertEqual(stats['zero_backbone_edge_placements'], 2)


class CliTests(unittest.TestCase):
    def parse(self, *options):
        args = build_parser().parse_args(['--samples', 'taxa.tsv', '--output', 'tree', '--dnj', 'ccphylo', *options])
        args.selection = resolve_selection(args)
        return args

    def test_default_backbone_uses_balanced(self):
        args = self.parse()
        self.assertEqual((args.mode, args.selection), ('backbone', 'balanced'))
        self.assertEqual((args.bins, args.k, args.backbone_size), (16384, 19, 2000))
        self.assertEqual(self.parse('--mode', 'backbone').selection, 'balanced')

    def test_legacy_balanced_keeps_old_selection(self):
        self.assertEqual(self.parse('--mode', 'balanced').selection, 'balanced')
        self.assertEqual(self.parse('--mode', 'balanced', '--selection', 'farthest').selection, 'farthest')

    def test_explicit_selectors_and_full_dnj_remain_available(self):
        for selection in ['balanced', 'random', 'proportional', 'farthest']:
            args = self.parse('--selection', selection)
            self.assertEqual((args.mode, args.selection), ('backbone', selection))
        self.assertEqual(self.parse('--mode', 'full-dnj').mode, 'full-dnj')


class SelectionTests(unittest.TestCase):
    def test_hamilton_exact_integer_quotas(self):
        c = np.repeat(np.arange(4), [70, 20, 9, 1])
        self.assertEqual(proportional_quotas(c, 10), {0: 7, 1: 2, 2: 1, 3: 0})
        for seed in [20261202, 20261203, 20261204]:
            chosen = proportional_backbone(c, 10, seed)
            self.assertEqual(len(set(chosen)), 10)
            self.assertEqual(np.bincount(c[chosen], minlength=4).tolist(), [7, 2, 1, 0])
            self.assertTrue(np.array_equal(chosen, proportional_backbone(c, 10, seed)))
        # Equal fractional remainders use canonical ID; no forced small-group protection.
        self.assertEqual(proportional_quotas(np.arange(10), 4), {i: int(i < 4) for i in range(10)})
        self.assertTrue(np.array_equal(random_backbone(100, 10, 42),
                                       np.sort(np.random.default_rng(42).permutation(100)[:10])))


class NativeTests(unittest.TestCase):
    def test_farthest_native_matches_exhaustive_and_reuses_cache(self):
        with tempfile.TemporaryDirectory(prefix='rabbit-farthest-test-') as temporary:
            directory = Path(temporary)
            rng = random.Random(193)
            ancestor = ''.join(rng.choices('ACGT', k=10000))
            texts = [ancestor, ancestor]
            for rate in [.002, .01, .03, .08, .20, .8]:
                texts.append(''.join(rng.choice('ACGT') if rng.random() < rate else c for c in ancestor))
            paths, labels = [], []
            for i, seq in enumerate(texts):
                path = directory / f'G{i:06d}.fa'
                path.write_text('>contig\n' + seq + '\n')
                paths.append(str(path)); labels.append(path.stem)
            n = len(paths)
            store = Store(1024, 19, 42)
            store.build(paths, labels, 2, False)
            matrix = store.rectangle(list(range(n)), list(range(n)), 2)
            for seed in [42, 43]:
                priority = np.random.default_rng(seed).permutation(n).tolist()
                rank = {v: i for i, v in enumerate(priority)}
                for budget in [4, n]:
                    expected, left = [priority[0]], set(range(n)) - {priority[0]}
                    while len(expected) < budget:
                        chosen = max(left, key=lambda i: (min(matrix[i, expected]), -rank[i]))
                        expected.append(chosen); left.remove(chosen)
                    for threads in [1, 4]:
                        cache = np.lib.format.open_memmap(directory / 'cache.npy', mode='w+',
                                                         dtype='float64', shape=(budget, n))
                        before = store.pair_evaluations
                        actual = store.farthest_first(budget, priority, cache, threads)
                        self.assertEqual(actual, expected)
                        self.assertTrue(np.array_equal(cache, matrix[actual]))
                        self.assertEqual(store.pair_evaluations - before, budget*n - budget*(budget+1)//2)
                        selected = sorted(actual)
                        store.cached_matrix(str(directory / 'cached.phy'), selected, actual, cache)
                        self.assertEqual(store.pair_evaluations - before, budget*n - budget*(budget+1)//2)
                        store.matrix(str(directory / 'direct.phy'), selected, 2)
                        self.assertEqual((directory / 'cached.phy').read_bytes(), (directory / 'direct.phy').read_bytes())
                        queries = sorted(set(range(n)) - set(selected))
                        columns = [actual.index(i) for i in selected]
                        self.assertTrue(np.array_equal(cache[np.ix_(columns, queries)].T,
                                                       matrix[np.ix_(queries, selected)]))
                        del cache

    def test_indexed_equals_direct_and_complete_threshold_graph(self):
        with tempfile.TemporaryDirectory(prefix='rabbit-phylo-test-') as temporary:
            directory = Path(temporary)
            rng = random.Random(71973)
            ancestor = ''.join(rng.choices('ACGT', k=12000))
            texts = []
            for rate in [0, .005, .01, .02, .03, .04, .06, .09]:
                texts.append(''.join(rng.choice('ACGT') if rng.random() < rate else c for c in ancestor))
            texts += [texts[0], texts[-1], ''.join(rng.choices('ACGT', k=10000)), 'N' * 120]
            paths, names = [], []
            for i, text in enumerate(texts):
                path = directory / f'G{i:06d}.fa'
                path.write_text('>contig_1\n' + text[:6000] + '\n>contig_2\n' + text[6000:] + '\n')
                paths.append(str(path))
                names.append(path.stem)
            ids = list(range(len(names)))
            for bins in [1024, 16384]:
                direct, indexed = Store(bins, 19, 42), Store(bins, 19, 42)
                direct.build(paths, names, 1, False)
                indexed.build(paths, names, 4, True)
                direct.save_packed(str(directory / 'direct.packed'))
                indexed.save_packed(str(directory / 'indexed.packed'))
                self.assertEqual((directory / 'direct.packed').read_bytes(), (directory / 'indexed.packed').read_bytes())
                matrix = direct.rectangle(ids, ids, 2)
                self.assertTrue(np.array_equal(matrix, indexed.rectangle(ids, ids, 4)))
                boundaries = np.unique(matrix[(matrix > 0) & (matrix < 1)])[:3]
                thresholds = [0, .05, .1, 1] + [float(np.nextafter(d, direction))
                    for d in boundaries for direction in [-np.inf, np.inf]] + boundaries.tolist()
                for threshold in thresholds:
                    expected = connected_components(csr_matrix(matrix <= threshold), directed=False)[1]
                    for method, threads in [('mst', 4), ('components', 1), ('components', 4)]:
                        actual = np.array(indexed.components(threshold, threads, method))
                        self.assertTrue(np.array_equal(actual, expected), (bins, threshold, method, actual, expected))
                        self.assertTrue(np.array_equal(select_backbone(actual, 6, 20261202),
                                                       select_backbone(expected, 6, 20261202)))
                indexed.release_index(4)
                self.assertTrue(np.array_equal(matrix, indexed.rectangle(ids, ids, 2)))
                indexed.matrix(str(directory / 'distances.phy'), ids, 2)
                with (directory / 'distances.phy').open() as stream:
                    self.assertEqual(int(next(stream)), len(ids))
                    for i, line in enumerate(stream):
                        fields = line.split()
                        self.assertEqual(fields[0], names[i])
                        self.assertTrue(np.array_equal(np.array(list(map(float, fields[1:]))), matrix[i, :i]))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            Store(65, 19, 42)
        unbuilt = Store(1024, 19, 42)
        with self.assertRaises(RuntimeError):
            unbuilt.rectangle([], [], 1)
        with self.assertRaises(ValueError):
            unbuilt.release_index(0)


if __name__ == '__main__':
    unittest.main()
