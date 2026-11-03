import argparse
import ctypes as ct
import json
from pathlib import Path
import subprocess
import time
import numpy as np
import pandas as pd
from run import BASE, ROOT, REPO
from score import common,summary

def library():
    source=Path(__file__).with_name('audit_kernel.cpp');target=ROOT/'build/audit_kernel.so'
    if not target.exists() or target.stat().st_mtime<source.stat().st_mtime:
        subprocess.run(['g++','-O3','-march=native','-std=c++17','-fopenmp','-shared','-fPIC',str(source),'-o',str(target)],check=True)
    lib=ct.CDLL(str(target));return lib

def ptr(array):return ct.c_void_p(array.ctypes.data)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('kind',choices=['strict','budget','legacy_complete']);parser.add_argument('name');args=parser.parse_args()
    folder=ROOT/'runs'/args.name;frame=common.manifest();n=len(frame)
    stat={'kmer_size':20,'distance':.05} if args.kind=='legacy_complete' else summary(folder)
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r');hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    members=pd.DataFrame({'cluster':np.load(BASE/'runs/local_complete.labels.npy')}) if args.kind=='legacy_complete' else pd.read_csv(folder/'clusters.members.tsv',sep='\t')
    lib=library();started=time.perf_counter()
    if args.kind in ['strict','legacy_complete']:
        parent_path=BASE/'runs/native_greedy_kssd/clusters' if args.kind=='legacy_complete' else folder/'clusters.parents'
        parent=common.parse_native(parent_path,frame);labels=members.cluster.to_numpy(dtype=np.uint32)
        # Each final group must be contained in exactly one parent.
        assert pd.DataFrame({'parent':parent,'label':labels}).groupby('label').parent.nunique().max()==1
        order=np.argsort(parent,kind='stable').astype(np.uint32)
        boundaries=np.r_[0,np.flatnonzero(np.diff(parent[order]))+1,n]
        ends=np.repeat(boundaries[1:],np.diff(boundaries)).astype(np.uint64)
        before=np.zeros(n,dtype=np.uint64);after=np.zeros_like(before);kept=np.zeros_like(before)
        minimum=np.ones(n,dtype=np.float64);worst=order.copy();exp=np.exp(-stat['kmer_size']*stat['distance']);jmin=exp/(2-exp)
        lib.audit_partition(ct.c_uint64(n),ptr(order),ptr(ends),ptr(labels),ptr(offsets),ptr(hashes),ct.c_double(jmin),
                            ptr(before),ptr(after),ptr(kept),ptr(minimum),ptr(worst),ct.c_int(64))
        total=int(np.sum(ends-np.arange(n,dtype=np.uint64)-1));rows=[]
        for a,b in zip(boundaries[:-1],boundaries[1:]):
            bad=int(before[a:b].sum());count=b-a
            if bad:
                x=a+int(np.argmin(minimum[a:b]));u=int(order[x]);v=int(worst[x]);j=float(minimum[x])
                rows.append(dict(parent=int(parent[u]),size=count,violating_pairs=bad,
                    retained_pairs=int(kept[a:b].sum()),subgroups=len(np.unique(labels[order[a:b]])),
                    node_a=u,node_b=v,accession_a=frame.accession.iloc[u],accession_b=frame.accession.iloc[v],
                    species_a=frame.species.iloc[u],species_b=frame.species.iloc[v],
                    jaccard=j,mash_distance=-np.log(2*j/(1+j))/20 if j else 1.))
        report=dict(method=args.name,genomes=n,threshold=stat['distance'],parent_pairs=total,
            parent_violating_pairs=int(before.sum()),refined_violating_pairs=int(after.sum()),
            retained_pairs=int(kept.sum()),removed_pairs=total-int(kept.sum()),parents_with_violations=len(rows),
            audit_seconds=time.perf_counter()-started,distance_matrix_entries=0,methodology='independent double-precision two-pointer intersection; exhaustive parent pairs; zero threshold tolerance')
        pd.DataFrame(rows).sort_values('violating_pairs',ascending=False).to_csv(ROOT/'reports'/(args.name+'.violations.tsv'),sep='\t',index=False)
        assert report['refined_violating_pairs']==0
    else:
        reps=pd.read_csv(folder/'clusters.representatives.tsv',sep='\t').node_id.to_numpy(dtype=np.uint32)
        ids=np.arange(n,dtype=np.uint32);best=np.zeros(n,dtype=np.float64)
        lib.audit_assignment(ct.c_uint64(n),ptr(ids),ct.c_uint64(len(reps)),ptr(reps),ptr(offsets),ptr(hashes),ptr(best),ct.c_int(64))
        error=np.abs(best-(1-members.jaccard_distance.to_numpy()))
        report=dict(method=args.name,genomes=n,k=len(reps),direct_pair_checks=n*len(reps),maximum_similarity_error=float(error.max()),
            discrepancies=int(np.sum(error>1e-12)),audit_seconds=time.perf_counter()-started,distance_matrix_entries=0)
        assert report['discrepancies']==0
    (ROOT/'reports'/(args.name+'.audit.json')).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':
    main()
