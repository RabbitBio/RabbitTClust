import json
import time
import numpy as np
import pandas as pd
from scipy import sparse
from common import DATA,ROOT,RESULTS,manifest
from distance import Distances,mash_from_jdistance

frame=manifest();kernel=Distances();n=len(frame)
rng=np.random.default_rng(20261103)
queries=np.sort(rng.choice(n,128,replace=False)).astype(np.uint32)
started=time.perf_counter();exact=kernel.cross(queries)
distance_seconds=time.perf_counter()-started
np.savez_compressed(DATA/'query_distance_audit.npz',queries=queries,jaccard_distance=exact)
dist=mash_from_jdistance(exact)
dist[np.arange(len(queries)),queries]=np.inf
edges=np.load(DATA/'symmetric_edges.npz')
rows=[]
for threshold in [.02,.03,.05,.08]:
    keep=edges['distance']<=threshold
    u,v=edges['u'][keep],edges['v'][keep]
    graph=sparse.csr_matrix((np.ones(len(u)*2,dtype=np.uint8),(np.r_[u,v],np.r_[v,u])),shape=(n,n))
    for row,node in enumerate(queries):
        expected=np.flatnonzero(dist[row]<=threshold)
        recalled=graph.indices[graph.indptr[node]:graph.indptr[node+1]]
        true_hits=int(np.sum(dist[row,recalled]<=threshold+1e-6))
        best=float(dist[row].min())
        obtained=float(dist[row,recalled].min()) if len(recalled) else np.inf
        rows.append({'query':int(node),'accession':frame.accession.iloc[node],
                     'threshold':threshold,'true_threshold_neighbors':len(expected),
                     'retained_neighbors':len(recalled),'true_hits':true_hits,
                     'threshold_recall':true_hits/len(expected) if len(expected) else np.nan,
                     'edge_precision':true_hits/len(recalled) if len(recalled) else np.nan,
                     'nearest_distance':best,'best_retained_distance':obtained,
                     'nearest_recovered':bool(obtained<=best+1e-6),
                     'has_same_species_neighbor':bool(np.any(frame.species.to_numpy()[recalled]==frame.species.iloc[node]))})
table=pd.DataFrame(rows);table.to_csv(RESULTS/'graph_recall_audit.tsv',sep='\t',index=False)
summary=[]
for threshold,group in table.groupby('threshold'):
    eligible=group[group.true_threshold_neighbors>0]
    summary.append({'threshold':threshold,'queries':len(group),'queries_with_true_neighbors':len(eligible),
                    'mean_threshold_recall':float(eligible.threshold_recall.mean()),
                    'micro_threshold_recall':float(eligible.true_hits.sum()/eligible.true_threshold_neighbors.sum()),
                    'mean_edge_precision':float(group.edge_precision.mean()),
                    'nearest_recovered_when_neighbor_exists':float(eligible.nearest_recovered.mean()),
                    'distance_evaluations':int(len(queries)*n),'distance_seconds':distance_seconds,
                    'interpretation':'exact comparisons in retained FracMinHash-set space; not sequence alignment truth'})
(RESULTS/'graph_recall_audit.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2),flush=True)
