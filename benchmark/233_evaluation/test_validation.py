import unittest
import numpy as np
from common import metrics,singletonize
from distance import Distances
from graph_algorithms import graph_dbscan,positive_pivot,slpa_history
from scipy.sparse import csr_matrix

class Validation(unittest.TestCase):
    def test_banditpam_precomputed_distance_assignments(self):
        from banditpam import KMedoids
        from scipy.spatial.distance import cdist
        points=np.random.default_rng(32).normal(size=(200,2))
        matrix=np.asfortranarray(cdist(points,points),dtype=np.float32)
        for limit in [1,20]:
            model=KMedoids(n_medoids=8,algorithm='BanditPAM',max_iter=limit,parallelize=False)
            model.seed=42
            model.fit(np.ones((200,2),dtype=np.float32,order='F'),'L2',dist_mat=matrix)
            medoids=np.asarray(model.medoids,dtype=int);labels=np.asarray(model.labels,dtype=int)
            self.assertEqual(len(np.unique(medoids)),8)
            best=matrix[:,medoids].min(axis=1)
            np.testing.assert_allclose(matrix[np.arange(200),medoids[labels]],best,atol=1e-6)
            self.assertGreater(float(best.mean()),0)
            if model.steps<limit:self.assertAlmostEqual(float(best.mean()),float(model.average_loss),places=5)

    def test_border_does_not_propagate(self):
        edges=np.array([[0,1],[0,2],[1,2],[0,3],[3,4]])
        a=csr_matrix((np.ones(2*len(edges)),(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(5,5))
        labels,core=graph_dbscan(a,4)
        np.testing.assert_array_equal(core,[True,False,False,False,False])
        self.assertEqual(labels[3],labels[0])
        self.assertEqual(labels[4],-1)
        self.assertTrue(np.all(positive_pivot(a.indptr,a.indices,42)>=0))
        memory=slpa_history(a.indptr,a.indices,3,42)
        self.assertEqual(memory.shape,(5,4))
        np.testing.assert_array_equal(memory,slpa_history(a.indptr,a.indices,3,42))

    def test_pair_metrics(self):
        result=metrics([0,0,1,1],[0,0,0,1])
        self.assertAlmostEqual(result['pair_precision'],1/3)
        self.assertAlmostEqual(result['pair_recall'],1/2)
        self.assertAlmostEqual(result['pair_f1'],.4)
        self.assertAlmostEqual(result['purity'],.75)

    def test_noise_is_not_one_cluster(self):
        labels=singletonize([0,0,-1,-1])
        self.assertNotEqual(labels[2],labels[3])
        self.assertEqual(metrics([0,0,1,2],[0,0,-1,-1])['pair_f1'],1)
        self.assertEqual(metrics([0,0,1,2],[0,0,-1,-1])['assignment_coverage'],.5)

    def test_distance_and_representatives(self):
        sets=[{1,2,3},{2,3,4},{10,11},{1,2,3},set()]
        offsets=np.asarray([0]+list(np.cumsum([len(s) for s in sets])),dtype=np.uint64)
        hashes=np.asarray([x for s in sets for x in sorted(s)],dtype=np.uint64)
        kernel=Distances(offsets,hashes)
        expected=np.asarray([[1-len(a&b)/len(a|b) if a|b else 0 for b in sets] for a in sets])
        actual=kernel.matrix(np.arange(len(sets)),threads=2)
        np.testing.assert_allclose(actual,expected,atol=1e-7)
        np.testing.assert_allclose(kernel.cross([1,3],threads=2),expected[[1,3]],atol=1e-7)
        labels,nearest=kernel.assign([0,2],threads=2)
        np.testing.assert_allclose(nearest,expected[:,[0,2]].min(axis=1),atol=1e-7)
        reps,labels,distances=kernel.farthest([1,3],seed=42,threads=2)
        self.assertEqual(len(set(reps)),3)
        np.testing.assert_allclose(distances[1],expected[:,reps].min(axis=1),atol=1e-7)

if __name__=='__main__':
    unittest.main()
