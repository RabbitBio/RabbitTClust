"""Independent direct-set audits, separate from measured production jobs."""
import ctypes as ct
import json
import time
import numpy as np
import pandas as pd
from run import BASE,OLD,ROOT
from score import common,summary

def ptr(x):return ct.c_void_p(x.ctypes.data)

def main():
    lib=ct.CDLL(str(OLD/'build/audit_kernel.so'))
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r');hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    frame=common.manifest();n=len(frame);reports=[]
    threshold=np.exp(-1)/(2-np.exp(-1))
    for folder in sorted((ROOT/'runs').glob('strict_*')):
        out=ROOT/'reports'/(folder.name+'.audit.json')
        if out.exists():reports.append(json.loads(out.read_text()));continue
        if not (folder/'clusters.members.tsv').exists():continue
        start=time.perf_counter()
        labels=pd.read_csv(folder/'clusters.members.tsv',sep='\t',usecols=['cluster']).cluster.to_numpy(dtype=np.uint32)
        parent=common.parse_native(folder/'clusters.parents',frame)
        order=np.argsort(parent,kind='stable').astype(np.uint32)
        boundaries=np.r_[0,np.flatnonzero(np.diff(parent[order]))+1,n]
        ends=np.repeat(boundaries[1:],np.diff(boundaries)).astype(np.uint64)
        before=np.zeros(n,dtype=np.uint64);after=np.zeros_like(before);kept=np.zeros_like(before)
        minimum=np.ones(n);worst=order.copy()
        lib.audit_partition(ct.c_uint64(n),ptr(order),ptr(ends),ptr(labels),ptr(offsets),ptr(hashes),ct.c_double(threshold),
            ptr(before),ptr(after),ptr(kept),ptr(minimum),ptr(worst),ct.c_int(64))
        total=int(np.sum(ends-np.arange(n,dtype=np.uint64)-1))
        report=dict(name=folder.name,kind='strict',exhaustive=True,parent_pair_checks=total,
            parent_violations=int(before.sum()),final_violations=int(after.sum()),retained_pairs=int(kept.sum()),
            audit_seconds=time.perf_counter()-start,distance_matrix_entries=0,
            implementation='independent double-precision sorted-set intersection; no indexed code; zero threshold tolerance')
        assert report['final_violations']==0
        out.write_text(json.dumps(report,indent=2)+'\n');reports.append(report);print(report,flush=True)
    # The full 4,000-candidate ceiling is checked for a fixed sample of objects.
    # These are sampled audits, not an all-N proof. Unit tests audit all fixture objects.
    sample=np.sort(np.random.default_rng(777).choice(n,512,replace=False)).astype(np.uint32)
    names=[f'facility_{policy}_m4000_a0_s42' for policy in ['uniform','mixed','stratified','representatives']]
    if (ROOT/'runs/exploratory_all_parent_representatives/clusters.pool_coverage.tsv').exists():
        names.append('exploratory_all_parent_representatives')
    for name in names:
        folder=ROOT/'runs'/name
        candidates=pd.read_csv(folder/'clusters.candidates.tsv',sep='\t').node_id.to_numpy(dtype=np.uint32)
        expected=pd.read_csv(folder/'clusters.pool_coverage.tsv',sep='\t').pool_max_jaccard.to_numpy()[sample]
        observed=np.zeros(len(sample));start=time.perf_counter()
        lib.audit_assignment(ct.c_uint64(len(sample)),ptr(sample),ct.c_uint64(len(candidates)),ptr(candidates),
            ptr(offsets),ptr(hashes),ptr(observed),ct.c_int(64))
        error=np.abs(expected-observed);assert error.max()<1e-14
        report=dict(name=name,kind='candidate_ceiling',exhaustive=False,objects=512,candidates=len(candidates),
            direct_pair_checks=len(sample)*len(candidates),maximum_error=float(error.max()),
            audit_seconds=time.perf_counter()-start,distance_matrix_entries=0,sample_seed=777)
        reports.append(report);print(report,flush=True)
    (ROOT/'reports/independent_audits.json').write_text(json.dumps(reports,indent=2)+'\n')

if __name__=='__main__':main()
