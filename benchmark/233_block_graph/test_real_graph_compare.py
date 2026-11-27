"""Small coordinate-arithmetic unit checks, not simulated-genome stress tests."""
import unittest
from real_graph_compare import add_run, check_mapping, intersection, make_pairs, relation_segments


def points(segments):
    return {(x, sign*x+offset) for lo, hi, sign, offset in segments for x in range(lo, hi)}


def direct(first, second):
    return {(sa*r+oa, sb*r+ob) for block in first.keys() & second.keys()
            for lo, hi, sa, oa in first[block] for left, right, sb, ob in second[block]
            for r in range(max(lo, left), min(hi, right))}


class CoordinateChecks(unittest.TestCase):
    def test_repeat_indel_and_reverse_coordinate_projection(self):
        a = {'x': [[0, 5, 1, 0], [8, 11, -1, 30]], 'y': [[0, 4, 1, 40]]}
        b = {'x': [[2, 9, -1, 20], [0, 4, 1, 50]], 'z': [[0, 2, 1, 0]]}
        self.assertEqual(points(relation_segments(a, b)), direct(a, b))
        flipped_a = {'x': [[20-hi, 20-lo, -s, o+s*19] for lo, hi, s, o in a['x']]}
        flipped_b = {'x': [[20-hi, 20-lo, -s, o+s*19] for lo, hi, s, o in b['x']]}
        self.assertEqual(points(relation_segments(flipped_a, flipped_b)), direct(a, b))

    def test_split_and_renamed_columns_preserve_correspondences(self):
        a = {'block': [[0, 12, 1, 0]]}; b = {'block': [[0, 12, -1, 20]]}
        split_a = {'first': [[0, 4, 1, 0]], 'second': [[0, 8, 1, 4]]}
        split_b = {'first': [[0, 4, -1, 20]], 'second': [[0, 8, -1, 16]]}
        self.assertEqual(points(relation_segments(a, b)), points(relation_segments(split_a, split_b)))

    def test_intersection_including_opposite_slope_single_base(self):
        left = [[0, 8, 1, 0], [10, 20, -1, 50], [25, 32, 1, 100]]
        right = [[2, 5, 1, 0], [5, 9, -1, 12], [10, 20, -1, 51], [26, 30, -1, 154]]
        self.assertEqual(intersection(left, right), len(points(left) & points(right)))
        self.assertEqual(intersection(right, left), len(points(left) & points(right)))
        self.assertEqual(intersection([[0, 10, 1, 0]], [[0, 10, -1, 9]]), 0)
        self.assertEqual(intersection([[0, 10, 1, 0]], [[0, 10, -1, 8]]), 1)
        self.assertEqual(intersection([[0, 10000000, 1, 0]], [[1, 9999999, 1, 0]]), 9999998)

    def test_nonmonotone_interval_ends_and_multiplicity(self):
        left = [[0, 20, 1, 0], [1, 2, 1, 5], [5, 7, -1, 30]]
        right = [[0, 10, -1, 8], [3, 4, 1, 0], [10, 15, 1, 0], [14, 18, -1, 30]]
        self.assertEqual(intersection(left, right), len(points(left) & points(right)))

    def test_mapping_validation_and_adjacent_run_merge(self):
        mapping = {}; add_run(mapping, 1, 0, 3, 1, 0); add_run(mapping, 1, 3, 8, 1, 0)
        self.assertEqual(mapping, {'1': [[0, 8, 1, 0]]})
        self.assertEqual(check_mapping(mapping, 10), 8)
        with self.assertRaises(ValueError): check_mapping({'x': [[0, 3, 1, 0]], 'y': [[0, 3, 1, 1]]}, 10)
        with self.assertRaises(ValueError): check_mapping({'x': [[0, 3, -1, 1]]}, 10)

    def test_pair_selection_is_fixed_and_covers_records(self):
        names = [f'genome{i:03d}' for i in range(100)]
        pairs = make_pairs(names)
        self.assertEqual(len(pairs), 100)
        self.assertEqual(set(sum(pairs, [])), set(names))
        self.assertEqual(pairs, make_pairs(list(reversed(names))))
        self.assertEqual(len({tuple(p) for p in pairs}), 100)


if __name__ == '__main__':
    unittest.main()
