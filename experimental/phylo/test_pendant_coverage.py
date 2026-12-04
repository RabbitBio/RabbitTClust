import itertools
import unittest

import dendropy
import numpy as np

from pendant_coverage import pendant_candidates, disjoint_blocks, reachable_quartets


def tree(text):
    return dendropy.Tree.get(data=text,schema='newick',rooting='force-unrooted')


def resolution(t, names):
    pdm = t.phylogenetic_distance_matrix()
    taxa = {taxon.label:taxon for taxon in t.taxon_namespace}
    # Explicit unit edges, so this is topology only.
    pairs = ((0,1,2,3),(0,2,1,3),(0,3,1,2))
    scores = [pdm(taxa[names[a]],taxa[names[b]]) + pdm(taxa[names[c]],taxa[names[d]]) for a,b,c,d in pairs]
    return scores.index(min(scores)) if scores.count(min(scores))==1 else -1


class PendantTests(unittest.TestCase):
    def test_selection_root_and_input_order_invariant(self):
        t = tree('(((A,B),(C,D)),((E,F),(G,H)),(I,J));')
        labels = list('ABCDEFGHIJ'); presence = np.zeros((10,4),dtype=bool)
        presence[:4,:3] = True; presence[4:8,1:] = True
        first = pendant_candidates(t,labels,presence,maximum_leaves=6)
        t.reroot_at_edge(t.find_node_with_taxon_label('A').edge)
        second = pendant_candidates(t,labels[::-1],presence[::-1],maximum_leaves=6)
        self.assertEqual(first,second)
        self.assertEqual([b['labels'] for b in disjoint_blocks(first)], [list('ABCD'),list('EFGH')])
        self.assertTrue(all(len(b['supporting_loci'])==3 for b in first))

    def test_nested_blocks_and_three_leaf_necessary_condition(self):
        blocks = [dict(labels=list('ABCD')),dict(labels=list('AB')),dict(labels=list('EFGH'))]
        self.assertEqual(disjoint_blocks(blocks),[blocks[0],blocks[2]])
        q = np.array([[0,1,2,4],[0,1,4,5],[0,1,2,3],[4,5,6,7],[0,4,8,9]])
        self.assertEqual(reachable_quartets(list('ABCDEFGHIJ'),q,disjoint_blocks(blocks)).tolist(),
                         [True,False,True,True,False])

    def test_all_quartets_with_at_most_two_block_leaves_are_invariant(self):
        a = tree('(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,G:1):1,H:1);')
        b = tree('(((A:1,C:1):1,(B:1,D:1):1):1,((E:1,F:1):1,G:1):1,H:1);')
        names = list('ABCDEFGH')
        quartets = np.array(list(itertools.combinations(range(8),4)))
        possible = reachable_quartets(names,quartets,[dict(labels=list('ABCD'))])
        changed = np.array([resolution(a,[names[i] for i in q]) != resolution(b,[names[i] for i in q]) for q in quartets])
        self.assertTrue(changed.any())
        self.assertFalse((changed & ~possible).any())

    def test_duplicate_quartet_leaf_rejected(self):
        with self.assertRaises(ValueError): reachable_quartets(list('ABCD'),np.array([[0,0,1,2]]),[])


if __name__ == '__main__': unittest.main()
