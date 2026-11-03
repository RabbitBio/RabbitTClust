import argparse
import json
import time
import numpy as np
from banditpam import KMedoids
from common import DATA,ROOT,RUNS,RESULTS,manifest,evaluate
from distance import Distances,mash_from_jdistance

parser=argparse.ArgumentParser()
parser.add_argument('kind',choices=['farthest','random','sample_medoids'])
parser.add_argument('--seed',type=int,default=42)
parser.add_argument('--maximum',type=int,default=1000)
parser.add_argument('--pool',type=int,default=4000)
args=parser.parse_args()
name=f'representatives_{args.kind}_s{args.seed}'
folder=RUNS/name;folder.mkdir(exist_ok=True)
frame=manifest();distance=Distances();rng=np.random.default_rng(args.seed)
lengths=np.load(DATA/'lengths.npy')
sketch_sizes=np.diff(distance.offsets)
checkpoints=[k for k in [50,200,1000] if k<=args.maximum]
started=time.perf_counter()
outputs=[]

if args.kind=='farthest':
    reps,labels,nearest=distance.farthest(checkpoints,args.seed)
    seconds=time.perf_counter()-started
    for i,k in enumerate(checkpoints):
        outputs.append((k,reps[:k].copy(),labels[i],nearest[i],{'algorithm_seconds':float(distance.last_checkpoint_seconds[i]),
            'whole_nested_run_seconds':seconds,'timing_scope':f'cumulative time to K={k}, measured inside nested run'}))
elif args.kind=='random':
    all_reps=rng.choice(distance.n,max(checkpoints),replace=False).astype(np.uint32)
    for k in checkpoints:
        t=time.perf_counter();reps=all_reps[:k]
        labels,nearest=distance.assign(reps)
        outputs.append((k,reps.copy(),labels,nearest,{'algorithm_seconds':time.perf_counter()-t}))
else:
    ids=np.sort(rng.choice(distance.n,min(args.pool,distance.n),replace=False)).astype(np.uint32)
    t=time.perf_counter();matrix=distance.matrix(ids);matrix_seconds=time.perf_counter()-t
    np.save(folder/'optimization_subset.npy',ids)
    # BanditPAM in this package selects the ++ implementation. Supply real
    # dissimilarities explicitly; dummy observations carry no distance signal.
    data=np.ones((len(ids),2),dtype=np.float32,order='F')
    matrix=np.asfortranarray(matrix,dtype=np.float32)
    for k in checkpoints:
        t=time.perf_counter()
        print('MEDOIDS_FIT',args.seed,k,flush=True)
        model=KMedoids(n_medoids=k,algorithm='BanditPAM',max_iter=20,parallelize=False)
        model.seed=args.seed
        model.fit(data,'L2',dist_mat=matrix)
        medoids=np.asarray(model.medoids,dtype=np.int64)
        if len(medoids)!=k or len(np.unique(medoids))!=k or medoids.min()<0 or medoids.max()>=len(ids):
            raise RuntimeError('Invalid medoids returned by BanditPAM')
        measured=float(matrix[:,medoids].min(axis=1).mean())
        reported=float(model.average_loss);steps=int(model.steps)
        fit_labels=np.asarray(model.labels,dtype=np.int64)
        assignment_loss=matrix[np.arange(len(ids)),medoids[fit_labels]]
        if not np.allclose(assignment_loss,matrix[:,medoids].min(axis=1),atol=1e-6):
            raise RuntimeError('BanditPAM assignments do not minimize supplied distances')
        loss_matches=bool(np.isclose(measured,reported,atol=1e-5))
        diagnostics={'k':k,'computed_loss':measured,'reported_loss':reported,'optimizer_steps':steps,
                     'iteration_limit_reached':steps>=20,'reported_loss_matches':loss_matches,
                     'parallelize':False,'assignment_distances_verified':True}
        (folder/f'k{k}.optimizer_check.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
        np.save(folder/f'k{k}.optimization_medoids.npy',medoids)
        if not loss_matches and steps<20:
            raise RuntimeError(f'Converged BanditPAM loss mismatch: {diagnostics}')
        fitting_seconds=time.perf_counter()-t
        reps=ids[medoids]
        t=time.perf_counter();labels,nearest=distance.assign(reps);assignment_seconds=time.perf_counter()-t
        outputs.append((k,reps,labels,nearest,{'algorithm_seconds':matrix_seconds+fitting_seconds+assignment_seconds,
            'optimization_samples':len(ids),'matrix_seconds':matrix_seconds,'fit_seconds':fitting_seconds,
            'assignment_seconds':assignment_seconds,**diagnostics,
            'optimization_loss':measured,'timing_scope':'sample-optimized medoids plus all-genome assignment'}))

rows=[]
evaluation_started=time.perf_counter()
for k,reps,labels,nearest,timing in outputs:
    method=f'{name}_k{k}'
    np.savez_compressed(folder/f'k{k}.npz',representatives=reps,nearest_jaccard_distance=nearest,labels=labels)
    (folder/f'k{k}.list').write_text(''.join(frame.path.iloc[reps]+'\n'))
    mash=mash_from_jdistance(nearest)
    report={'method':method,'kind':args.kind,'seed':args.seed,'k':k,**timing,
            'mean_jaccard_distance':float(nearest.mean()),'p95_jaccard_distance':float(np.quantile(nearest,.95)),
            'max_jaccard_distance':float(nearest.max()),'mean_mash_distance':float(mash.mean()),
            'p95_mash_distance':float(np.quantile(mash,.95)),'max_mash_distance':float(mash.max()),
            'covered_at_mash_005':float(np.mean(mash<=.05)),
            'zero_overlap_fraction':float(np.mean(nearest==1)),
            'representative_length_quantiles':np.quantile(lengths[reps],[0,.25,.5,.75,1]).tolist(),
            'short_representative_fraction':float(np.mean(lengths[reps]<1000000)),
            'small_sketch_representative_fraction':float(np.mean(sketch_sizes[reps]<50)),
            'population_short_fraction':float(np.mean(lengths<1000000)),
            'population_small_sketch_fraction':float(np.mean(sketch_sizes<50)),
            'source_job':name}
    for level in ['species','genus']:
        valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy()
        truth=frame[level].to_numpy()
        chosen=set(truth[reps[valid[reps]]])
        universe=set(truth[valid])
        counts=frame.loc[valid,level].value_counts()
        rare=set(counts[counts<=5].index)
        report[level+'_represented']=len(chosen)
        report[level+'_representation_fraction']=len(chosen)/len(universe)
        report[level+'_rare_representation_fraction']=len(chosen&rare)/len(rare) if rare else 0
        coverage_by_class=frame.loc[valid,[level]].copy()
        coverage_by_class['covered']=mash[valid]<=.05
        report[level+'_macro_coverage_at_mash_005']=float(coverage_by_class.groupby(level).covered.mean().mean())
    rows.append(report)
    print(json.dumps(report),flush=True)
    evaluate(method,labels,frame,{'family':'representative_projection','source_job':name,'k':k,'seed':args.seed})
(RESULTS/(name+'.representatives.json')).write_text(json.dumps(rows,indent=2)+'\n')
(folder/'timing.json').write_text(json.dumps({'evaluation_seconds':time.perf_counter()-evaluation_started,
    'total_seconds':time.perf_counter()-started},indent=2)+'\n')
