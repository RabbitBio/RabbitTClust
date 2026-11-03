"""Matched before/after diameter audit of native parents and strict refinement."""
import json
import time
import numpy as np
import pandas as pd
from common import RUNS, RESULTS, manifest
from distance import Distances, mash_from_jdistance

frame=manifest();kernel=Distances()
parent=np.load(RUNS/'native_greedy_kssd.labels.npy')
refined=np.load(RUNS/'local_complete.labels.npy')
order=np.argsort(parent,kind='stable');groups=np.split(order,np.flatnonzero(np.diff(parent[order]))+1)
total=0;bad_before=0;bad_after=0;affected=0;examples=[]
started=time.perf_counter()
# Same 1e-7 Mash tolerance used in the strict-mode verification.
exp=np.exp(-20*(.05+1e-7));cutoff=1-exp/(2-exp)
for members in groups:
    if len(members)<2:continue
    matrix=kernel.matrix(members,threads=min(64,max(1,len(members)//64)))
    violation=matrix>cutoff
    count=int(np.count_nonzero(violation)//2)
    total+=len(members)*(len(members)-1)//2;bad_before+=count
    local=refined[members]
    for label in np.unique(local):
        indices=np.flatnonzero(local==label)
        bad_after+=int(np.count_nonzero(violation[np.ix_(indices,indices)])//2)
    if count:
        affected+=1;i,j=np.unravel_index(np.argmax(matrix),matrix.shape)
        a,b=int(members[i]),int(members[j])
        examples.append({'parent':int(parent[a]),'parent_size':len(members),'violating_pairs':count,
                         'accession_a':frame.accession.iloc[a],'accession_b':frame.accession.iloc[b],
                         'species_a':frame.species.iloc[a],'species_b':frame.species.iloc[b],
                         'distance':float(mash_from_jdistance(np.asarray([matrix[i,j]]))[0]),
                         'separated_by_refinement':bool(refined[a]!=refined[b])})
report={'parent_method':'native_greedy_kssd','refined_method':'local_complete','genomes':len(frame),
        'threshold':.05,'mash_tolerance':1e-7,'parent_pairs':total,'parent_violating_pairs':bad_before,
        'parent_violation_fraction':bad_before/total,'parents_with_violations':affected,
        'refined_violating_pairs':bad_after,'audit_seconds':time.perf_counter()-started,
        'distance_space':'retained FracMinHash Jaccard transformed to Mash; no ANI claim'}
assert bad_after==0
(RESULTS/'strict_before_after.json').write_text(json.dumps(report,indent=2)+'\n')
pd.DataFrame(examples).sort_values('violating_pairs',ascending=False).to_csv(RESULTS/'strict_parent_violation_examples.tsv',sep='\t',index=False)
print(json.dumps(report,indent=2),flush=True)
