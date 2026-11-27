"""Independent small-pair oracle for the cohort quality diagnostic."""
import collections
import itertools
import random
import unittest

from quality_strata import evaluate, partition_counts


class StrataTests(unittest.TestCase):
    def test_copy_counts_exclude_same_assembly_pairs(self):
        self.assertEqual(partition_counts({0: 2, 1: 1, 32: 2, 33: 1}, 32),
                         dict(within_first=2, within_later=2, cross_cohort=9))

    def test_strata_match_explicit_pairs_with_multicontig_assemblies(self):
        rng = random.Random(771)
        names = ['g0#1#a', 'g0#1#b', 'g1#1#a', 'g2#1#a', 'g3#1#a']
        owners = [0, 0, 1, 2, 3]
        points = list(itertools.product(range(len(names)), range(10)))
        def pairs(items):
            return {tuple(sorted((a, b))) for a, b in itertools.combinations(items, 2)
                    if owners[a[0]] != owners[b[0]]}
        def label(pair):
            groups = [owners[point[0]] >= 2 for point in pair]
            return ('within_later' if groups[0] else 'within_first') if groups[0] == groups[1] else 'cross_cohort'
        for _ in range(100):
            truth = [[(rng.choice('AB'), rng.randrange(4)) for _ in range(10)] for _ in names]
            columns = collections.defaultdict(list)
            for genome, pos in points:
                if rng.randrange(5):
                    columns[rng.randrange(12)].append((names[genome], pos))
            expected = {pair for pair in pairs(points)
                        if truth[pair[0][0]][pair[0][1]] == truth[pair[1][0]][pair[1][1]]}
            predicted = set().union(*(pairs([(names.index(n), pos) for n, pos in positions])
                                      for positions in columns.values()))
            actual = evaluate(columns, names, truth, 2)
            for key, row in actual.items():
                e = {pair for pair in expected if label(pair) == key}
                p = {pair for pair in predicted if label(pair) == key}
                self.assertEqual(row['true_pairs'], len(e))
                self.assertEqual(row['predicted_pairs'], len(p))
                self.assertEqual(row['correct_pairs'], len(e & p))
                self.assertEqual(row['wrong_pairs'], len(p - e))

    def test_invalid_coordinates_and_cohort(self):
        names, truth = ['a', 'b'], [[('X', 0)], [('X', 0)]]
        for columns in [{0: [('a', 0)], 1: [('a', 0)]}, {0: [('a', 1)]}]:
            with self.assertRaises(ValueError):
                evaluate(columns, names, truth, 1)
        with self.assertRaises(ValueError):
            evaluate({}, names, truth, 2)


if __name__ == '__main__':
    unittest.main()
