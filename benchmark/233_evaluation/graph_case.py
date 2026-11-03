import argparse
import json
import random
import subprocess
import time
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
import igraph as ig
from common import DATA,ROOT,RUNS,evaluate,manifest
from graph_algorithms import graph_dbscan,positive_pivot,slpa_history,slpa_memberships

parser=argparse.ArgumentParser()
parser.add_argument('kind',choices=['single','dbscan','leiden','louvain','labelprop','pscan','slpa','pivot'])
parser.add_argument('--name',required=True)
parser.add_argument('--distance',type=float,default=.05)
parser.add_argument('--resolution',type=float,default=1)
parser.add_argument('--epsilon',type=float,default=.5)
parser.add_argument('--mu',type=int,default=5)
parser.add_argument('--seed',type=int,default=42)
parser.add_argument('--iterations',type=int,default=20)
args=parser.parse_args()
folder=RUNS/args.name;folder.mkdir(exist_ok=True)
load_started=time.perf_counter()
frame=manifest();n=len(frame)
edges=np.load(DATA/'symmetric_edges.npz')
mask=edges['distance']<=args.distance
u=edges['u'][mask];v=edges['v'][mask];weights=edges['jaccard'][mask]
adj=sparse.csr_matrix((np.ones(len(u)*2,dtype=np.uint8),
                      (np.r_[u,v],np.r_[v,u])),shape=(n,n))
adj.sort_indices()
extra={'family':'shared_graph','graph_distance':args.distance,'seed':args.seed,
       'graph_edges':len(u),'source_job':args.name,'method_kind':args.kind}
graph_load=time.perf_counter()-load_started
started=time.perf_counter()
variants=[]

if args.kind=='single':
    _,labels=connected_components(adj,directed=False)
elif args.kind=='dbscan':
    labels,core=graph_dbscan(adj,args.mu)
    extra.update(minpts=args.mu,core_nodes=int(core.sum()),noise_nodes=int(np.sum(labels<0)))
elif args.kind in ['leiden','louvain','labelprop']:
    ig.set_random_number_generator(random.Random(args.seed))
    graph=ig.Graph(n=n,edges=np.column_stack((u,v)),directed=False)
    if args.kind=='leiden':
        result=graph.community_leiden(objective_function='modularity',weights=weights,
                                     resolution=args.resolution,n_iterations=4)
    elif args.kind=='louvain':
        result=graph.community_multilevel(weights=weights,resolution=args.resolution)
    else:
        result=graph.community_label_propagation(weights=weights)
    labels=np.asarray(result.membership,dtype=np.int64)
    extra['resolution']=args.resolution
elif args.kind=='pivot':
    labels=positive_pivot(adj.indptr,adj.indices,args.seed)
    extra['interpretation']='positive-edge sparse Pivot heuristic; absent edges unknown'
elif args.kind=='pscan':
    graphdir=folder/'graph';graphdir.mkdir(exist_ok=True)
    assert adj.nnz<2**32
    with (graphdir/'b_degree.bin').open('wb') as stream:
        np.asarray([4,n,adj.nnz],dtype='<u4').tofile(stream)
        np.diff(adj.indptr).astype('<u4').tofile(stream)
    adj.indices.astype('<u4').tofile(graphdir/'b_adj.bin')
    epsilon=str(args.epsilon);mu=str(args.mu)
    executable=ROOT/'third_party/pSCAN/pscan'
    with (folder/'pscan.log').open('w') as log:
        subprocess.run([str(executable),str(graphdir),epsilon,mu,'output'],stdout=log,stderr=subprocess.STDOUT,check=True)
    labels=np.full(n,-1,dtype=np.int64)
    core=np.zeros(n,dtype=bool);memberships={}
    with (graphdir/f'result-{epsilon}-{mu}.txt').open() as stream:
        next(stream)
        for line in stream:
            kind,node,cluster=line.split();node=int(node);cluster=int(cluster)
            memberships.setdefault(node,[]).append(cluster)
            labels[node]=cluster if labels[node]<0 else min(cluster,labels[node])
            if kind=='c':core[node]=True
    roles=np.full(n,'outlier',dtype='<U16')
    roles[labels>=0]='border';roles[core]='core'
    for node,groups in memberships.items():
        if not core[node] and len(set(groups))>1:
            roles[node]='ambiguous_border'
    for node in np.flatnonzero(labels<0):
        neighbor_labels=labels[adj.indices[adj.indptr[node]:adj.indptr[node+1]]]
        if len(np.unique(neighbor_labels[neighbor_labels>=0]))>=2:
            roles[node]='hub'
    np.save(folder/'roles.npy',roles)
    np.savez_compressed(folder/'memberships.npz',
        nodes=np.asarray([node for node,groups in memberships.items() for _ in groups],dtype=np.int32),
        clusters=np.asarray([cluster for groups in memberships.values() for cluster in groups],dtype=np.int32))
    extra.update(epsilon=args.epsilon,mu=args.mu,**{role+'_nodes':int(np.sum(roles==role)) for role in ['core','border','ambiguous_border','hub','outlier']})
    # These deterministic files can be regenerated from the shared graph.
    (graphdir/'b_degree.bin').unlink();(graphdir/'b_adj.bin').unlink()
elif args.kind=='slpa':
    memory=slpa_history(adj.indptr,adj.indices,args.iterations,args.seed)
    np.save(folder/'history.npy',memory)
    for threshold in [.05,.1,.2]:
        labels,number,rows,cols,values=slpa_memberships(memory,threshold)
        suffix=f'_r{int(round(threshold*100)):02d}'
        np.savez_compressed(folder/f'membership{suffix}.npz',nodes=rows,clusters=cols,weights=values)
        info={**extra,'iterations':args.iterations,'membership_threshold':threshold,
              'overlap_nodes':int(np.sum(number>1)),'unassigned_nodes':int(np.sum(number==0)),
              'mean_memberships':float(number.mean()),
              'projection':'largest memory frequency, stable label tie-break; no nested-community pruning'}
        variants.append((args.name+suffix,labels,info))

algorithm_seconds=time.perf_counter()-started
if args.kind!='slpa':
    variants=[(args.name,labels,extra)]
evaluation_started=time.perf_counter()
for name,labels,info in variants:
    evaluate(name,labels,frame,{**info,'algorithm_seconds':algorithm_seconds,'graph_load_seconds':graph_load})
timing={'graph_load_seconds':graph_load,'algorithm_seconds':algorithm_seconds,
        'evaluation_seconds':time.perf_counter()-evaluation_started,'variants':[x[0] for x in variants]}
(folder/'timing.json').write_text(json.dumps(timing,indent=2)+'\n')
print(json.dumps(timing),flush=True)
