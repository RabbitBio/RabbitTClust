import argparse
import hashlib
import json
import subprocess
import time
import numpy as np
from scipy import sparse
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from sklearn.cluster import DBSCAN
import markov_clustering as mc
from common import DATA,ROOT,RUNS,RESULTS,manifest,evaluate,singletonize
from distance import Distances,mash_from_jdistance
from graph_algorithms import positive_pivot

parser=argparse.ArgumentParser();parser.add_argument('panel',choices=['random','balanced'])
args=parser.parse_args()
frame=manifest();kernel=Distances()
folder=RUNS/('subset_'+args.panel);folder.mkdir(exist_ok=True)
rng=np.random.default_rng(20261102)
if args.panel=='random':
    ids=np.sort(rng.choice(len(frame),6000,replace=False)).astype(np.uint32)
else:
    groups=frame.groupby('species',sort=True).indices
    eligible=[label for label,indices in groups.items() if len(indices)>=4]
    eligible.sort(key=lambda x:hashlib.sha256(('balanced233:'+x).encode()).digest())
    ids=[]
    for label in eligible[:750]:
        indices=np.asarray(groups[label]);ids.extend(rng.choice(indices,min(8,len(indices)),replace=False))
    ids=np.sort(np.asarray(ids,dtype=np.uint32))
np.save(folder/'ids.npy',ids)
panel=frame.iloc[ids].reset_index(drop=True)
(folder/'panel.list').write_text(''.join(panel.path+'\n'))
started=time.perf_counter();jd=kernel.matrix(ids)
matrix_seconds=time.perf_counter()-started
np.save(folder/'jaccard_distances.npy',jd)
dist=mash_from_jdistance(jd).astype(np.float32)
np.fill_diagonal(dist,0)
np.save(folder/'mash_distances.npy',dist)
print('MATRIX',args.panel,len(ids),matrix_seconds,flush=True)
records=[]

def assess(kind,labels,threshold,seconds,details=None):
    name=f'subset_{args.panel}_{kind}_d{round(threshold*1000):03d}'
    p=singletonize(labels)
    bad=0;total=0;maximum=0.
    for label in np.unique(p):
        members=np.flatnonzero(p==label)
        if len(members)>1:
            block=dist[np.ix_(members,members)]
            bad+=int(np.count_nonzero(block>threshold+1e-7)//2)
            total+=len(members)*(len(members)-1)//2
            maximum=max(maximum,float(block.max()))
    info={'family':'subset','panel':args.panel,'source_job':'subset_'+args.panel,
          'input_genomes':len(ids),'distance_threshold':threshold,
          'algorithm_seconds':seconds,'matrix_seconds':matrix_seconds,
          'diameter_violating_pairs':bad,'within_cluster_pairs':total,
          'diameter_violation_fraction':bad/total if total else 0,
          'maximum_cluster_diameter':maximum,**(details or {})}
    evaluate(name,labels,panel,info)
    records.append({'method':name,**info})
    (RESULTS/f'subset_{args.panel}.diagnostics.json').write_text(json.dumps(records,indent=2)+'\n')

for method in ['single','complete','average']:
    start=time.perf_counter();tree=linkage(squareform(dist,checks=False),method=method)
    seconds=time.perf_counter()-start
    np.save(folder/(method+'.linkage.npy'),tree)
    for threshold in [.02,.03,.05,.08]:
        labels=fcluster(tree,threshold,criterion='distance')-1
        if method=='complete':
            for label in np.unique(labels):
                members=np.flatnonzero(labels==label)
                assert dist[np.ix_(members,members)].max(initial=0)<=threshold+1e-7
        assess(method,labels,threshold,seconds,{'timing_scope':'shared full linkage tree; cut time negligible'})
for threshold in [.02,.03,.05,.08]:
    start=time.perf_counter();labels=DBSCAN(eps=threshold,min_samples=5,metric='precomputed',n_jobs=1).fit_predict(dist)
    assess('dbscan',labels,threshold,time.perf_counter()-start)
    graph=sparse.csr_matrix((dist<=threshold).astype(np.uint8));graph.setdiag(0);graph.eliminate_zeros();graph.sort_indices()
    for seed in [42,123,2026]:
        start=time.perf_counter();labels=positive_pivot(graph.indptr,graph.indices,seed)
        assess(f'complete_signed_pivot_s{seed}',labels,threshold,time.perf_counter()-start,
               {'interpretation':'complete signed threshold graph on this subset; missing pairs are measured negatives'})

# MCL on a DNA sequence-similarity graph, not functional-content clustering.
base=sparse.csc_matrix(np.where(dist<=.05,1-jd,0))
for inflation in [1.5,2.,3.]:
    start=time.perf_counter()
    matrix=mc.add_self_loops(base.copy(),1)
    matrix=mc.normalize(matrix)
    converged=False
    for iteration in range(30):
        previous=matrix.copy()
        matrix=mc.iterate(matrix,expansion=2,inflation=inflation)
        matrix=mc.prune(matrix,threshold=.001)
        if mc.converged(matrix,previous):
            converged=True;break
    communities=mc.get_clusters(matrix)
    labels=np.full(len(ids),-1,dtype=np.int64)
    memberships=np.zeros(len(ids),dtype=np.int32)
    for index,group in enumerate(communities):
        members=np.asarray(group,dtype=np.int64)
        memberships[members]+=1
        unassigned=members[labels[members]<0]
        labels[unassigned]=index
    assess(f'mcl_i{inflation:g}',labels,.05,time.perf_counter()-start,
           {'mcl_inflation':inflation,'mcl_iterations':iteration+1,'mcl_converged':converged,
            'mcl_overlap_nodes':int(np.sum(memberships>1)),
            'mcl_final_nonzeros':matrix.nnz,'interpretation':'DNA similarity graph MCL, first-community hard projection'})

# Diagnose neighborhood truncation on exactly the same subset, holding SCAN
# settings fixed. This is an exploratory graph-construction sensitivity check.
complete_adj=sparse.csr_matrix(dist<=.05);complete_adj.setdiag(0);complete_adj.eliminate_zeros()
edges=np.load(DATA/'symmetric_edges.npz')
index=np.full(len(frame),-1,dtype=np.int32);index[ids]=np.arange(len(ids))
left=index[edges['u']];right=index[edges['v']]
keep=(left>=0)&(right>=0)&(edges['distance']<=.05)
u,v=left[keep],right[keep]
recalled_adj=sparse.csr_matrix((np.ones(len(u)*2,np.uint8),(np.r_[u,v],np.r_[v,u])),shape=dist.shape)
for graph_kind,adj in [('complete_graph',complete_adj),('recalled_induced_graph',recalled_adj)]:
    start=time.perf_counter();adj.sort_indices()
    graphdir=folder/('pscan_'+graph_kind);graphdir.mkdir(exist_ok=True)
    with (graphdir/'b_degree.bin').open('wb') as stream:
        np.asarray([4,len(ids),adj.nnz],dtype='<u4').tofile(stream)
        np.diff(adj.indptr).astype('<u4').tofile(stream)
    adj.indices.astype('<u4').tofile(graphdir/'b_adj.bin')
    with (graphdir/'console.log').open('w') as log:
        subprocess.run([str(ROOT/'third_party/pSCAN/pscan'),str(graphdir),'0.3','3','output'],stdout=log,stderr=subprocess.STDOUT,check=True)
    labels=np.full(len(ids),-1,np.int64)
    with (graphdir/'result-0.3-3.txt').open() as stream:
        next(stream)
        for line in stream:
            role,node,cluster=line.split();node=int(node);cluster=int(cluster)
            labels[node]=cluster if labels[node]<0 else min(cluster,labels[node])
    assess('pscan_'+graph_kind,labels,.05,time.perf_counter()-start,
           {'pscan_epsilon':.3,'pscan_mu':3,'graph_edges':adj.nnz//2,
            'interpretation':'matched-subset graph completeness diagnostic; fixed SCAN parameters'})
print('SUBSET_FINISHED',args.panel,flush=True)
