"""Post-hoc truth evaluation and paired controls for the controlled study."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.cluster import contingency_matrix
from run import BASE,OLD,ROOT,REPO
sys.path.insert(0,str(REPO/'benchmark/233_evaluation'))
import common

def summary(folder):
    result={}
    for key,value in pd.read_csv(folder/'clusters.summary.tsv',sep='\t',dtype=str).itertuples(index=False):
        try:result[key]=float(value)
        except ValueError:result[key]=value
    return result

def pairs(labels):
    _,counts=np.unique(labels,return_counts=True)
    return int(np.sum(counts*(counts-1)//2))

def shared_pairs(a,b):
    matrix=contingency_matrix(a,b,sparse=True).astype(np.int64)
    return int(np.sum(matrix.data*(matrix.data-1)//2))

def frame_for(name,full):
    if name.startswith('small_n'):
        n=int(name.split('_')[1][1:]);return full.iloc[np.load(ROOT/'data'/f'subset_{n}.ids.npy')].reset_index(drop=True)
    if name.startswith('case96'):return full.iloc[np.load(ROOT/'data/case96.ids.npy')].reset_index(drop=True)
    return full

def main():
    full=pd.read_csv(BASE/'data/manifest.tsv',sep='\t',dtype={'species':str,'genus':str},keep_default_na=False)
    resources=[];budget=[];strict=[];checks={}
    baseline_path=ROOT/'runs/strict_anchor_s42/clusters.members.tsv'
    baseline=pd.read_csv(baseline_path,sep='\t',usecols=['cluster']).cluster.to_numpy() if baseline_path.exists() else None
    for folder in sorted((ROOT/'runs').iterdir()):
        if not (folder/'job.json').exists():continue
        job=json.loads((folder/'job.json').read_text())
        if job.get('returncode')!=0:continue
        stat=summary(folder);frame=frame_for(folder.name,full);n=len(frame)
        members=pd.read_csv(folder/'clusters.members.tsv',sep='\t',keep_default_na=False)
        assert np.array_equal(members.node_id,np.arange(n)) and np.array_equal(members.path,frame.path)
        resource={'name':folder.name,'n':n,'wall_seconds':job['elapsed_seconds'],**common.parse_time(folder/'time.txt'),**stat}
        resources.append(resource)
        if stat['mode']=='budget':
            reps=pd.read_csv(folder/'clusters.representatives.tsv',sep='\t').node_id.to_numpy()
            candidates=pd.read_csv(folder/'clusters.candidates.tsv',sep='\t').node_id.to_numpy()
            pool=pd.read_csv(folder/'clusters.pool_coverage.tsv',sep='\t')
            j=1-members.jaccard_distance.to_numpy();u=pool.pool_max_jaccard.to_numpy()
            assert len(pool)==n and np.all(u+1e-14>=j)
            assert np.max(np.abs(j-pool.selected_max_jaccard.to_numpy()))<1e-14
            threshold=np.exp(-1)/(2-np.exp(-1));covered=j>=threshold;possible=u>=threshold
            r={**resource,'k':len(reps),'m':len(candidates),'coverage_005':covered.mean(),
               'candidate_ceiling_coverage_005':possible.mean(),
               'unavoidable_uncovered_005':1-possible.mean(),
               'coverage_gap_after_selection_005':possible.mean()-covered.mean(),
               'p95_jaccard_distance':np.quantile(1-j,.95),'p99_jaccard_distance':np.quantile(1-j,.99),
               'maximum_jaccard_distance':float((1-j).max()),'zero_overlap_fraction':float(np.mean(j==0)),
               'pool_zero_overlap_fraction':float(np.mean(u==0))}
            for level in ['species','genus']:
                valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy();truth=frame[level].to_numpy()
                counts=full.loc[full[level].str.fullmatch(r'[1-9][0-9]*'),level].value_counts()
                rare=set(counts[counts<=5].index)
                selected=set(truth[reps[valid[reps]]]);candidate=set(truth[candidates[valid[candidates]]])
                byclass=pd.DataFrame({'taxid':truth[valid],'selected':covered[valid],'pool':possible[valid]}).groupby('taxid').agg(['mean','max'])
                rare_here=byclass.index.isin(rare)
                r.update({level+'_represented':len(selected),level+'_rare_represented':len(selected&rare),
                    level+'_candidate_taxa':len(candidate),level+'_candidate_rare_taxa':len(candidate&rare),
                    level+'_macro_coverage_005':byclass[('selected','mean')].mean(),
                    level+'_pool_macro_coverage_005':byclass[('pool','mean')].mean(),
                    level+'_rare_fully_uncovered_by_pool':int((~byclass.loc[rare_here,('pool','max')]).sum()),
                    level+'_rare_fully_uncovered_after_selection':int((~byclass.loc[rare_here,('selected','max')]).sum()),
                    level+'_pool_covered_taxa':int(byclass[('pool','max')].sum()),
                    level+'_covered_taxa':int(byclass[('selected','max')].sum())})
            budget.append(r)
        else:
            labels=members.cluster.to_numpy();parents=common.parse_native(folder/'clusters.parents',frame)
            assert pd.DataFrame({'p':parents,'c':labels}).groupby('c').p.nunique().max()==1
            parent_pairs=pairs(parents);kept=pairs(labels)
            r={**resource,'clusters':len(np.unique(labels)),'parent_clusters':len(np.unique(parents)),
               'parent_pairs':parent_pairs,'retained_pairs':kept,'removed_parent_pairs':parent_pairs-kept}
            for level in ['species','genus']:
                valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy();truth=frame[level].to_numpy()[valid]
                r.update({level+'_'+k:v for k,v in common.metrics(truth,labels[valid]).items()})
                r[level+'_same_truth_pairs_removed']=shared_pairs(parents[valid],truth)-shared_pairs(labels[valid],truth)
            if n==len(full) and baseline is not None:
                both=shared_pairs(baseline,labels);a=pairs(baseline);b=kept
                r['ari_vs_anchor']=adjusted_rand_score(baseline,labels)
                r['coassigned_pair_jaccard_vs_anchor']=both/(a+b-both)
                r['coassigned_pair_symmetric_difference_vs_anchor']=a+b-2*both
            strict.append(r)
            np.save(folder/'labels.npy',labels)
    for name,rows in [('resources',resources),('budget',budget),('strict',strict)]:
        pd.DataFrame(rows).to_csv(ROOT/'reports'/(name+'.tsv'),sep='\t',index=False)
    for seed in [42,123,2026]:
        origin=ROOT/'runs'/f'facility_mixed_m4000_a0_s{seed}'
        if not (origin/'clusters.candidates.tsv').exists():continue
        for label in ['05','1']:
            weighted=ROOT/'runs'/f'facility_fixedmixed_m4000_a{label}_s{seed}'
            if not (weighted/'clusters.candidates.tsv').exists():continue
            checks[f'fixed_pool_s{seed}_a{label}']=(origin/'clusters.candidates.tsv').read_bytes()==(weighted/'clusters.candidates.tsv').read_bytes()
            a=pd.read_csv(origin/'clusters.pool_coverage.tsv',sep='\t').pool_max_jaccard.to_numpy()
            b=pd.read_csv(weighted/'clusters.pool_coverage.tsv',sep='\t').pool_max_jaccard.to_numpy()
            checks[f'fixed_pool_ceiling_s{seed}_a{label}']=np.array_equal(a,b)
    if baseline is not None:
        old=pd.read_csv(OLD/'runs/strict_cached_d005/clusters.members.tsv',sep='\t',usecols=['cluster']).cluster.to_numpy()
        checks['default_strict_matches_previous_partition']=pairs(old)+pairs(baseline)==2*shared_pairs(old,baseline)
        a=ROOT/'runs/strict_random_s42/labels.npy';b=ROOT/'runs/strict_random_s42_no_certificates/labels.npy'
        if a.exists() and b.exists():checks['random_certificate_partition_equal']=np.array_equal(np.load(a),np.load(b))
    for seed in [42,123,2026]:
        a=ROOT/'runs'/f'facility_uniform_m4000_a0_s{seed}'/'clusters.members.tsv'
        b=OLD/'runs'/f'budget_cached_k200_a0_s{seed}'/'clusters.members.tsv'
        if a.exists() and b.exists():checks[f'legacy_budget_unchanged_s{seed}']=a.read_bytes()==b.read_bytes()
    assert all(checks.values()),checks
    (ROOT/'reports/paired_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print('scored',len(budget),'budget and',len(strict),'strict runs;',len(checks),'paired checks',flush=True)

if __name__=='__main__':main()
