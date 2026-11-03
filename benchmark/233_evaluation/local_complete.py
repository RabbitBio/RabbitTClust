import json
import time
import numpy as np
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from common import RUNS,RESULTS,manifest,evaluate
from distance import Distances,mash_from_jdistance

frame=manifest();kernel=Distances();n=len(frame)
parent=np.load(RUNS/'native_greedy_kssd.labels.npy')
order=np.argsort(parent,kind='stable')
groups=np.split(order,np.flatnonzero(np.diff(parent[order]))+1)
rng=np.random.default_rng(42)
labels=np.full(n,-1,dtype=np.int64)
cluster=0;blocks=0;split_parents=0;comparisons=0;maxdiameter=0.
maximum_block_size=20000
started=time.perf_counter()
for number,members in enumerate(groups):
    if len(members)==1:
        labels[members]=cluster;cluster+=1;continue
    members=members.copy();rng.shuffle(members)
    if len(members)>maximum_block_size:split_parents+=1
    for begin in range(0,len(members),maximum_block_size):
        block=members[begin:begin+maximum_block_size];blocks+=1
        if len(block)==1:
            labels[block]=cluster;cluster+=1;continue
        comparisons+=len(block)*(len(block)-1)//2
        distance=mash_from_jdistance(kernel.matrix(block,threads=min(64,max(1,len(block)//64)))).astype(np.float32)
        np.fill_diagonal(distance,0)
        tree=linkage(squareform(distance,checks=False),method='complete')
        local=fcluster(tree,.05,criterion='distance')-1
        labels[block]=local+cluster;cluster+=int(local.max())+1
        for value in np.unique(local):
            indices=np.flatnonzero(local==value)
            diameter=float(distance[np.ix_(indices,indices)].max(initial=0))
            assert diameter<=.05+1e-7
            maxdiameter=max(maxdiameter,diameter)
    if number%1000==0:
        print('LOCAL_COMPLETE',number,'/',len(groups),'elapsed',round(time.perf_counter()-started),flush=True)
assert np.all(labels>=0)
extra={'family':'local_complete','source_job':'local_complete','algorithm_seconds':time.perf_counter()-started,
       'distance_threshold':.05,'maximum_block_size':maximum_block_size,'parent_groups':len(groups),
       'parents_split_for_budget':split_parents,'distance_pairs_evaluated':comparisons,
       'maximum_verified_cluster_diameter':maxdiameter,'diameter_violating_pairs':0,
       'interpretation':'complete-linkage within randomized capped blocks of native KSSD-Greedy clusters; not global complete-linkage'}
evaluate('local_complete',labels,frame,extra)
(RESULTS/'local_complete.diagnostics.json').write_text(json.dumps(extra,indent=2)+'\n')
