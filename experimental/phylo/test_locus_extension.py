"""Paired-flank, coordinate, ambiguity and fixed-column invariants."""
import gzip
from pathlib import Path
import random
import sys
import tempfile
import unittest
import numpy as np
import dendropy

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _locus_extension import discover, align_interiors
from locus_extension import tree_groups,four_sides,Occupied,extend


def rc(s): return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


class LocusTest(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        rng=random.Random(820);self.k=13
        self.reference=''.join(rng.choices('ACGT',k=122)) # 96 interior, 26 ascertainment bases
        self.paths=[self.root/f'{i}.fna' for i in range(5)]

    def tearDown(self): self.temp.cleanup()

    def search(self,seqs,excluded=None,threads=1):
        for p,s in zip(self.paths,seqs): p.write_text('>c\n'+s+'\n')
        return discover([str(p) for p in self.paths[:len(seqs)]],excluded or [[] for _ in seqs],[0],13,96,128,32,threads)

    def test_unique_forward_reverse_and_threads(self):
        seqs=[self.reference,'N'*9+self.reference+'N'*17,'N'*25+rc(self.reference)+'N'*3]
        a=self.search(seqs);b=self.search(seqs,threads=4)
        self.assertEqual(a,b)
        self.assertEqual(len(a['candidates']),1)
        self.assertEqual(a['hits'],[[(0,'c',0,122,122,False)],[(0,'c',9,131,148,False)],[(0,'c',25,147,150,True)]])

    def test_duplicate_anchor_even_on_another_contig_is_missing(self):
        a=self.search([self.reference,self.reference+'N'*100+self.reference[:13]])
        self.assertEqual(a['hits'][1],[]);self.assertEqual(a['ambiguous_pairs'],1)
        self.paths[1].write_text('>c\n'+self.reference+'\n>other\n'+self.reference[:13]+'\n')
        b=discover([str(p) for p in self.paths[:2]],[[],[]],[0],13,96,128,32,1)
        self.assertEqual(b['hits'][1],[])

    def test_old_marker_exclusions_and_half_open_boundary(self):
        a=self.search([self.reference,self.reference], [[],[('c',60,61)]])
        self.assertEqual(a['hits'][1],[])
        b=self.search([self.reference,self.reference+'A'],[[],[('c',122,123)]])
        self.assertEqual(len(b['hits'][1]),1)
        c=self.search([self.reference],[ [('c',1,2)] ])
        self.assertEqual(c['candidates'],[])

    def test_no_cross_contig_or_bad_order_or_bad_strand_pair(self):
        a=self.search([self.reference,self.reference[-13:]+'N'*96+self.reference[:13],
            self.reference[:13]+'N'*96+rc(self.reference[-13:])])
        self.assertEqual(a['hits'][1:], [[],[]])
        self.paths[1].write_text('>c\n'+self.reference[:13]+'\n>other\n'+self.reference[-13:]+'\n')
        b=discover([str(p) for p in self.paths[:2]],[[],[]],[0],13,96,128,32,1)
        self.assertEqual(b['hits'][1],[])

    def test_duplicate_contig_and_even_k_rejected(self):
        self.search([self.reference])
        self.paths[0].write_text('>c\n'+self.reference+'\n>c\nACGT\n')
        with self.assertRaises(RuntimeError): discover([str(self.paths[0])],[[]],[0],13,96,128,32,1)
        with self.assertRaises(ValueError): discover([str(self.paths[0])],[[]],[0],12,96,128,32,1)

    def test_alignment_preserves_variable_and_constant_interior_excludes_flanks(self):
        query=list(self.reference);query[39]='A' if query[39]!='A' else 'C';query=''.join(query)
        a=align_interiors([self.reference]*2,[self.reference,query],13,2,.25)
        self.assertEqual(a['reason'],['accepted','accepted'])
        self.assertEqual(a['rows'],[self.reference[13:-13],query[13:-13]])
        self.assertEqual(a['edits'],[0,1])

    def test_indel_path_and_mask(self):
        inserted=self.reference[:52]+'ATG'+self.reference[52:]
        deleted=self.reference[:50]+self.reference[54:]
        a=align_interiors([self.reference]*2,[inserted,deleted],13,1,.25)
        self.assertEqual(a['reason'],['accepted','accepted'])
        for row in a['rows']:
            self.assertEqual(len(row),96)
            for x,y in zip(row,self.reference[13:-13]): self.assertTrue(x=='-' or x==y)
        self.assertGreater(a['rows'][1].count('-'),4)

    def test_alignment_refuses_unverified_flanks_or_divergent_interior(self):
        bad=self.reference[:13]+rc(self.reference[13:-13])+self.reference[-13:]
        a=align_interiors([self.reference]*2,['N'+self.reference[1:],bad],13,2,.25)
        self.assertEqual(a['reason'],['flank_mismatch','edit_fraction'])
        self.assertEqual(a['rows'],['',''])

    def test_group_partition_and_edge_coverage(self):
        p=self.root/'t.nwk';p.write_text('((A:1,B:1):1,(C:1,D:1):1,(E:1,F:1):1);')
        labels=list('ABCDEF');m=np.ones((6,6))-np.eye(6)
        tree,groups,sources,members=tree_groups(labels,p,m,3)
        self.assertEqual(members,[[0,1],[2,3],[4,5]])
        self.assertEqual(sources,[0,2,4])
        sides=four_sides(tree,labels);self.assertEqual(len(sides),3)
        for ss in sides:
            self.assertEqual(sum(ss),63)
            self.assertTrue(all(x for x in ss))
        reroot=tree.clone(depth=2)
        reroot.reroot_at_edge(reroot.find_node_with_taxon_label('E').edge,
            update_bipartitions=False,suppress_unifurcations=True)
        q=self.root/'reroot.nwk';reroot.write(path=str(q),schema='newick')
        _,_,other_sources,other_members=tree_groups(labels,q,m,3)
        self.assertEqual(members,other_members);self.assertEqual(sources,other_sources)

    def test_overlap_all_occurrences(self):
        used=Occupied();h=(0,'c',10,30,100,False);used.add(0,h)
        self.assertTrue(used.overlaps(0,(1,'c',29,40,100,True)))
        self.assertFalse(used.overlaps(0,(1,'c',30,40,100,False)))
        self.assertFalse(used.overlaps(1,h))

    def test_ladder_partition_is_not_root_peeling(self):
        labels=[f'S{i:02d}' for i in range(64)]
        branch='('+labels[0]+':1,'+labels[1]+':1):1'
        for label in labels[2:-1]: branch='('+branch+','+label+':1):1'
        p=self.root/'ladder.nwk';p.write_text('('+branch+','+labels[-1]+':1);')
        m=np.ones((64,64))-np.eye(64)
        _,_,_,members=tree_groups(labels,p,m,8)
        self.assertEqual(len(members),8)
        self.assertLessEqual(max(map(len,members)),16)
        self.assertEqual(sorted(i for g in members for i in g),list(range(64)))

    def test_edit_budget_against_full_independent_dynamic_program(self):
        rng=random.Random(824)
        refs=[];queries=[];expected=[]
        for _ in range(40):
            a=self.reference[13:-13];b=list(a)
            for __ in range(rng.randrange(1,35)):
                pos=rng.randrange(len(b));op=rng.randrange(3)
                if op==0: b[pos]=rng.choice('ACGT')
                elif op==1: b.insert(pos,rng.choice('ACGT'))
                else: del b[pos]
            b=''.join(b);row=list(range(len(b)+1))
            for i,x in enumerate(a,1):
                nxt=[i]
                for j,y in enumerate(b,1): nxt.append(min(row[j]+1,nxt[-1]+1,row[j-1]+(x!=y)))
                row=nxt
            expected.append((row[-1],int(.25*max(len(a),len(b)))))
            refs.append(self.reference);queries.append(self.reference[:13]+b+self.reference[-13:])
        actual=align_interiors(refs,queries,13,4,.25)
        for (distance,budget),observed,reason in zip(expected,actual['edits'],actual['reason']):
            if distance<=budget: self.assertEqual(distance,observed)
            else: self.assertNotEqual(reason,'accepted')

    def test_no_new_evidence_keeps_all_samples_without_invented_columns(self):
        paths=self.paths[:3]
        for p in paths: p.write_text('>c\n'+'N'*600+'\n')
        tree=self.root/'none.nwk';tree.write_text('(A:1,B:1,C:1);')
        extra,summary=extend(list('ABC'),list(map(str,paths)),[[],[],[]],tree,
            np.ones((3,3))-np.eye(3),self.root/'extra',threads=2,budget=4)
        self.assertEqual(extra,['','',''])
        self.assertEqual(summary['accepted_loci'],0)
        self.assertEqual(summary['new_columns'],0)
        self.assertEqual(summary['variable_columns'],0)

    def test_ambiguous_template_sample_does_not_discard_other_unique_observations(self):
        rng=random.Random(826);seq=''.join(rng.choices('ACGT',k=282))
        labels=[f'S{i:02d}' for i in range(10)];paths=[self.root/(s+'.fna') for s in labels]
        for i,p in enumerate(paths): p.write_text('>c\n'+seq+('N'*100+seq if i==0 else '')+'\n')
        tree=self.root/'copies.nwk';tree.write_text('('+','.join(s+':1' for s in labels)+');')
        extra,summary=extend(labels,list(map(str,paths)),[[] for _ in labels],tree,
            np.ones((10,10))-np.eye(10),self.root/'copy_extra',threads=2,budget=2)
        self.assertEqual(summary['accepted_loci'],1)
        self.assertEqual(extra[0],'-'*256)
        self.assertTrue(all(s==seq[13:-13] for s in extra[1:]))


if __name__=='__main__': unittest.main()
