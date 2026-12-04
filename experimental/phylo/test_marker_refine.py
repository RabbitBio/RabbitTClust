import math
from pathlib import Path
import random
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _marker_refine import refine


LEAVES=[0,1,2,3,-1,-1]
EDGES=[(4,0,.1),(4,1,.13),(4,5,.2),(5,2,.17),(5,3,.08)]
PI=[.3,.2,.2,.3]

def transition(t,pi=PI):
    e=math.exp(-t/(1-sum(p*p for p in pi)))
    return np.array([[pi[y]*(1-e)+(e if x==y else 0) for y in range(4)] for x in range(4)])

def brute(seq,rate=1):
    matrices=[transition(t*rate) for u,v,t in EDGES]
    def emission(base,row):
        return row['ACGT'.index(base)] if base in 'ACGT' else 1
    ll=0
    for col in zip(*seq):
        like=0
        for a in range(4):
            for b in range(4):
                like+=PI[a]*matrices[2][a,b]*emission(col[0],matrices[0][a])*emission(col[1],matrices[1][a])*emission(col[2],matrices[3][b])*emission(col[3],matrices[4][b])
        ll+=math.log(like)
    return ll

class RefineTest(unittest.TestCase):
    def test_likelihood_matches_ancestral_state_enumeration(self):
        rng=random.Random(719)
        rows=[''.join(rng.choices('ACGTN-',k=151)) for i in range(4)]
        for threads in (1,4):
            result=refine(rows,LEAVES,EDGES,PI,threads,0,4)
            self.assertAlmostEqual(result['initial_log_likelihood'],brute(rows),places=4)

    def test_recovers_known_quartet_and_is_monotone(self):
        rng=random.Random(812)
        rows=[[],[],[],[]]
        def mutate(x,t): return rng.choices(range(4),weights=transition(t)[x])[0]
        for i in range(3000):
            a=rng.choices(range(4),weights=PI)[0];b=mutate(a,.25)
            for j,x in enumerate((a,a,b,b)): rows[j].append('ACGT'[mutate(x,.02)])
        rows=[''.join(x) for x in rows]
        wrong=[(4,0,.05),(4,2,.05),(4,5,.01),(5,1,.05),(5,3,.05)]
        result=refine(rows,LEAVES,wrong,PI,4,2,4)
        self.assertGreaterEqual(result['accepted_nni'],1)
        self.assertGreater(result['final_log_likelihood'],result['initial_log_likelihood'])
        adj={4:set(),5:set()}
        for u,v,t in result['edges']:
            if u in adj and v<4: adj[u].add(v)
            if v in adj and u<4: adj[v].add(u)
        self.assertEqual({frozenset(x) for x in adj.values()},{frozenset((0,1)),frozenset((2,3))})
        for row in result['history']: self.assertGreaterEqual(row['after_log_likelihood'],row['before_log_likelihood']-1e-6)

    def test_missing_sites_are_neutral(self):
        rows=['ACGT','ACGT','TGCA','TGCA']
        a=refine(rows,LEAVES,EDGES,PI,1,0,1)
        b=refine([s+'N'*32 for s in rows],LEAVES,EDGES,PI,4,0,1)
        self.assertAlmostEqual(a['initial_log_likelihood'],b['initial_log_likelihood'],places=5)

    def test_reroot_and_edge_orientation_invariance(self):
        rows=['ACGTNNAC','ATGT--AC','TGCAACAC','TGGAACAG']
        remap=lambda u:9-u if u>=4 else u
        changed=[(remap(v),remap(u),t) for u,v,t in reversed(EDGES)]
        for cat in (False,True):
            a=refine(rows,LEAVES,EDGES,PI,1,0,4,cat)
            b=refine(rows,LEAVES,changed,PI,4,0,4,cat)
            self.assertAlmostEqual(a['initial_log_likelihood'],b['initial_log_likelihood'],places=4)

    def test_categorical_likelihood_matches_exhaustive_site_assignment(self):
        rng=random.Random(723)
        rows=[''.join(rng.choices('ACGTN-',k=73)) for i in range(4)]
        result=refine(rows,LEAVES,EDGES,PI,4,0,4,True)
        rates=result['rate_grid']
        expected=sum(max(brute(list(col),r) for r in rates) for col in zip(*rows))
        self.assertAlmostEqual(result['initial_log_likelihood'],expected,places=4)
        self.assertEqual(sum(result['rate_category_counts']),73)

    def test_categorical_updates_are_globally_monotone(self):
        rows=['A'*100+'C'*100,'A'*100+'C'*100,'G'*100+'T'*100,'G'*100+'T'*100]
        wrong=[(4,0,.05),(4,2,.05),(4,5,.01),(5,1,.05),(5,3,.05)]
        result=refine(rows,LEAVES,wrong,PI,4,2,4,True)
        self.assertGreater(result['final_log_likelihood'],result['initial_log_likelihood'])
        for r in result['history']: self.assertGreaterEqual(r['after_log_likelihood'],r['before_log_likelihood']-1e-6)

    def test_invalid_tree_and_missing_leaves(self):
        with self.assertRaises(ValueError): refine(['AC']*4,[0,0,2,3,-1,-1],EDGES,PI,1,0,1)
        with self.assertRaises(ValueError): refine(['AC']*4,LEAVES,EDGES[:-1],PI,1,0,1)
        with self.assertRaises(ValueError): refine(['AC']*4,LEAVES,EDGES,[.25]*3+[0],1,0,1)

if __name__=='__main__': unittest.main()
