import numpy as np
from numba import njit
from scipy.sparse.csgraph import connected_components

def graph_dbscan(adjacency,minpts=5):
    n=adjacency.shape[0]
    core=np.diff(adjacency.indptr)+1>=minpts
    labels=np.full(n,-1,dtype=np.int64)
    if core.any():
        _,labels[core]=connected_components(adjacency[core][:,core],directed=False)
        for node in np.flatnonzero(~core):
            neighbors=adjacency.indices[adjacency.indptr[node]:adjacency.indptr[node+1]]
            candidates=labels[neighbors[core[neighbors]]]
            candidates=candidates[candidates>=0]
            if len(candidates):
                labels[node]=candidates.min()
    return labels,core

@njit(cache=True)
def positive_pivot(indptr,indices,seed):
    np.random.seed(seed)
    n=len(indptr)-1
    order=np.random.permutation(n)
    labels=np.full(n,-1,np.int64)
    cluster=0
    for u in order:
        if labels[u]>=0:
            continue
        labels[u]=cluster
        for p in range(indptr[u],indptr[u+1]):
            v=indices[p]
            if labels[v]<0:
                labels[v]=cluster
        cluster+=1
    return labels

@njit(cache=True)
def slpa_history(indptr,indices,iterations,seed):
    np.random.seed(seed)
    n=len(indptr)-1
    memory=np.empty((n,iterations+1),np.int32)
    memory[:,0]=np.arange(n)
    sizes=np.ones(n,np.int32)
    counts=np.zeros(n,np.int32)
    stamps=np.zeros(n,np.int64)
    order=np.arange(n)
    maxdegree=0
    for node in range(n):
        maxdegree=max(maxdegree,indptr[node+1]-indptr[node])
    touched=np.empty(max(1,maxdegree),np.int32)
    generation=0
    for t in range(iterations):
        np.random.shuffle(order)
        for listener in order:
            generation+=1
            ntouched=0
            for p in range(indptr[listener],indptr[listener+1]):
                speaker=indices[p]
                label=memory[speaker,np.random.randint(sizes[speaker])]
                if stamps[label]!=generation:
                    stamps[label]=generation;counts[label]=0
                    touched[ntouched]=label;ntouched+=1
                counts[label]+=1
            selected=listener;best=-1;ties=0
            for z in range(ntouched):
                label=touched[z]
                if counts[label]>best:
                    selected=label;best=counts[label];ties=1
                elif counts[label]==best:
                    ties+=1
                    if np.random.randint(ties)==0:
                        selected=label
            memory[listener,sizes[listener]]=selected
            sizes[listener]+=1
    return memory

def slpa_memberships(memory,threshold):
    primary=np.full(len(memory),-1,dtype=np.int64)
    counts_per_node=np.zeros(len(memory),dtype=np.int32)
    rows=[];cols=[];values=[]
    for node,history in enumerate(memory):
        labels,counts=np.unique(history,return_counts=True)
        keep=counts/len(history)>=threshold
        labels,counts=labels[keep],counts[keep]
        if len(labels):
            primary[node]=labels[np.argmax(counts)]
            counts_per_node[node]=len(labels)
            rows.extend([node]*len(labels));cols.extend(labels.tolist());values.extend((counts/len(history)).tolist())
    return primary,counts_per_node,np.asarray(rows,np.int32),np.asarray(cols,np.int32),np.asarray(values,np.float32)
