"""Tiny Complete-linkage quality reference, recomputed on demand without a matrix."""
import json
import time
import numpy as np
import pandas as pd
from run import BASE,ROOT
from score import common,pairs,shared_pairs

def main():
    ids=np.load(ROOT/'data/case96.ids.npy');n=len(ids)
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r');hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    sketches=[set(map(int,hashes[offsets[i]:offsets[i+1]])) for i in ids]
    frame=pd.read_csv(ROOT/'data/case96.manifest.tsv',sep='\t',dtype={'species':str,'genus':str})
    threshold=np.exp(-1)/(2-np.exp(-1));calls=0
    def similarity(a,b):
        nonlocal calls
        calls+=1;c=len(sketches[a]&sketches[b]);return c/(len(sketches[a])+len(sketches[b])-c)
    def complete(parent_groups):
        start=time.perf_counter();groups=[(i,) for i in range(n)];parent={i:p for p,g in enumerate(parent_groups) for i in g}
        while True:
            choice=None;best=-1.
            for a in range(len(groups)):
                for b in range(a+1,len(groups)):
                    if parent[groups[a][0]]!=parent[groups[b][0]]:continue
                    value=1.
                    for x in groups[a]:
                        for y in groups[b]:
                            value=min(value,similarity(x,y))
                            if value<threshold:break
                        if value<threshold:break
                    # Exact complete-link similarity among eligible merges;
                    # lexicographic first pair resolves equal scores.
                    if value>=threshold and value>best:best=value;choice=(a,b)
            if choice is None:break
            a,b=choice;groups[a]=tuple(sorted(groups[a]+groups[b]));groups.pop(b)
        labels=np.empty(n,dtype=np.int64)
        for c,g in enumerate(groups):labels[list(g)]=c
        return labels,time.perf_counter()-start
    greedy_parents=common.parse_native(ROOT/'runs/case96_greedy/clusters.parents',frame)
    partitions={}
    for name,parent in [('complete_global',[list(range(n))]),
                        ('complete_local',[np.flatnonzero(greedy_parents==p).tolist() for p in np.unique(greedy_parents)])]:
        before=calls;labels,elapsed=complete(parent);partitions[name]=(labels,elapsed,calls-before)
    for parent in ['global','greedy']:
        labels=pd.read_csv(ROOT/'runs'/f'case96_{parent}'/'clusters.members.tsv',sep='\t').cluster.to_numpy()
        partitions['firstfit_'+parent]=(labels,None,None)
    rows=[]
    for name,(labels,elapsed,evaluations) in partitions.items():
        violations=0;kept=0
        for a in range(n):
            for b in range(a+1,n):
                if labels[a]==labels[b]:kept+=1;violations+=similarity(a,b)<threshold
        assert violations==0
        np.save(ROOT/'reports'/(name+'.case96.labels.npy'),labels)
        rows.append(dict(method=name,n=n,clusters=len(np.unique(labels)),retained_pairs=kept,
            violations=violations,reference_seconds=elapsed,recomputed_pair_evaluations=evaluations,
            **{'species_'+k:v for k,v in common.metrics(frame.species,labels).items()}))
    pd.DataFrame(rows).to_csv(ROOT/'reports/case96_comparison.tsv',sep='\t',index=False)
    info=dict(n=n,selection='preselected 341-object bridge parent, fixed uniform sample plus original bridge',
        original_parent_size=341,greedy_parent_count=len(np.unique(greedy_parents)),
        crossing_parent_compatible_pairs=int(sum(greedy_parents[a]!=greedy_parents[b] and similarity(a,b)>=threshold
            for a in range(n) for b in range(a+1,n))),distance_matrix_entries=0,
        timing_caution='naive recomputation is a quality reference, not a competitive timing baseline')
    (ROOT/'reports/case96.json').write_text(json.dumps(info,indent=2)+'\n')
    print(pd.DataFrame(rows)[['method','clusters','retained_pairs','violations']],flush=True)

if __name__=='__main__':main()
