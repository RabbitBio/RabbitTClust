"""Post-hoc localization of order-dependent extra splitting; no distances."""
import json
import numpy as np
import pandas as pd
from run import BASE,ROOT,OLD
from score import common

def main():
    frame=common.manifest();parents=common.parse_native(OLD/'runs/strict_cached_d005/clusters.parents',frame)
    parent_sizes=np.bincount(parents);original=parent_sizes*(parent_sizes-1)//2
    names=['anchor_s42','input_s42','size_s42','random_s42','random_s123','random_s2026']
    labels={};removed={}
    for name in names:
        lab=np.load(ROOT/'runs'/('strict_'+name)/'labels.npy');labels[name]=lab
        counts=pd.DataFrame({'p':parents,'c':lab}).groupby(['p','c']).size().rename('n').reset_index()
        counts['pairs']=counts.n*(counts.n-1)//2
        retained=counts.groupby('p').pairs.sum().reindex(np.arange(len(parent_sizes)),fill_value=0).to_numpy()
        removed[name]=original-retained
    delta=removed['anchor_s42']-removed['random_s42']
    rows=[];examples=[]
    violations=pd.read_csv(OLD/'reports/strict_cached_d005.violations.tsv',sep='\t').set_index('parent')
    for p in np.argsort(delta)[::-1][:12]:
        ids=np.flatnonzero(parents==p);species=frame.species.iloc[ids].value_counts()
        row=dict(parent=int(p),size=int(parent_sizes[p]),original_pairs=int(original[p]),
            threshold_violations=int(violations.loc[p,'violating_pairs']) if p in violations.index else 0,
            anchor_minus_random42_separated_pairs=int(delta[p]),
            most_common_species=str(species.index[0]),most_common_species_count=int(species.iloc[0]))
        example=dict(parent=int(p),species_counts={str(k):int(v) for k,v in species.items()},orders={})
        for name in names:
            sizes=np.unique(labels[name][ids],return_counts=True)[1]
            row[name+'_separated_pairs']=int(removed[name][p]);row[name+'_clusters']=len(sizes)
            example['orders'][name]=sorted(map(int,sizes),reverse=True)
        rows.append(row);examples.append(example)
    pd.DataFrame(rows).to_csv(ROOT/'reports/order_affected_parents.tsv',sep='\t',index=False)
    (ROOT/'reports/order_affected_parents.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(pd.DataFrame(rows)[['parent','size','threshold_violations','anchor_minus_random42_separated_pairs',
        'most_common_species','most_common_species_count']].head(5).to_string(index=False),flush=True)
    print(json.dumps(examples[0],indent=2),flush=True)

if __name__=='__main__':main()
