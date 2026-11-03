"""Aggregate completed experiments without using validation to select settings."""
import hashlib
import itertools
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.cluster import contingency_matrix

from common import ROOT, DATA, RUNS, RESULTS, REPO, manifest, consolidate, parse_time, singletonize

FIGURES = ROOT/'figures'
FIGURES.mkdir(exist_ok=True)

def collect_jobs():
    rows=[]
    for path in sorted(RUNS.glob('*/job.json')):
        job=json.loads(path.read_text())
        code=job.get('returncode')
        row={'job':job['name'], 'status':'running' if code is None else ('ok' if code==0 else ('timeout' if code in [124,137] else 'failed')),
             'returncode':code,'wall_seconds':job.get('elapsed_seconds'),
             'timeout_seconds':job['timeout_seconds'],**parse_time(path.parent/'time.txt'),
             'command':json.dumps(job['command']), 'cwd':job['cwd']}
        timing=path.parent/'timing.json'
        if timing.exists():
            row.update({k:v for k,v in json.loads(timing.read_text()).items() if isinstance(v,(float,int))})
        rows.append(row)
    jobs=pd.DataFrame(rows)
    jobs.to_csv(RESULTS/'job_resources.tsv',sep='\t',index=False)
    attempts=[]
    for path in sorted(RUNS.glob('*/attempts/*/job.json')):
        job=json.loads(path.read_text());code=job.get('returncode')
        attempts.append({'job':job['name'],'started':job['started'],'returncode':code,
            'status':'ok' if code==0 else ('timeout' if code in [124,137] else 'failed'),
            'wall_seconds':job.get('elapsed_seconds'),**parse_time(path.parent/'time.txt'),
            'archive':str(path.parent),'command':json.dumps(job['command'])})
    pd.DataFrame(attempts).to_csv(RESULTS/'archived_attempt_resources.tsv',sep='\t',index=False)
    return jobs

def method_group(row):
    name=row['method']
    if row['family']=='shared_graph':return 'graph_'+row['method_kind']
    if name.startswith('native_greedy_kssd'):return 'native_greedy_kssd'
    if name.startswith('native_mst_kssd'):return 'native_mst_kssd'
    return name

def select_settings(scores):
    full=scores[scores.family.isin(['native','shared_graph','local_complete'])].copy()
    full['group']=full.apply(method_group,axis=1)
    # Fix seed before inspecting scores; never select the most favorable seed.
    eligible=full[(full.scope=='calibration') & (full.seed.isna() | (full.seed==42))]
    chosen=eligible.sort_values(['pair_f1','method'],ascending=[False,True]).groupby(['level','group'],sort=True).head(1)
    rows=[]
    for _,choice in chosen.iterrows():
        method=choice.method; level=choice.level
        row={'selection_level':level,'group':choice.group,'method':method,
             'calibration_pair_f1':choice.pair_f1,'family':choice.family}
        for scope in ['all','validation']:
            item=full[(full.method==method)&(full.level==level)&(full.scope==scope)].iloc[0]
            for col in ['pair_precision','pair_recall','pair_f1','ari','nmi','b3_precision','b3_recall','macro_class_recall','assignment_coverage','clusters','largest_cluster']:
                row[scope+'_'+col]=item[col]
        rows.append(row)
    selected=pd.DataFrame(rows).sort_values(['selection_level','calibration_pair_f1'],ascending=[True,False])
    selected.to_csv(RESULTS/'selected_on_calibration.tsv',sep='\t',index=False)
    return selected

def classwise_quality(selected):
    frame=manifest();summaries=[]
    for choice in selected.itertuples():
        level=choice.selection_level;raw=np.load(RUNS/(choice.method+'.labels.npy'))
        for scope in ['all','validation']:
            valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy()
            if scope=='validation':valid &= frame.split.to_numpy()=='validation'
            truth=frame[level].to_numpy()[valid];prediction=singletonize(raw[valid])
            taxa=np.unique(truth);cm=contingency_matrix(truth,prediction,sparse=True).astype(np.int64).tocsr()
            ntrue=np.asarray(cm.sum(axis=1)).ravel();npred=np.asarray(cm.sum(axis=0)).ravel();coo=cm.tocoo()
            best=np.zeros(len(ntrue));np.maximum.at(best,coo.row,2*coo.data/(ntrue[coo.row]+npred[coo.col]))
            summaries.append({'method':choice.method,'selection_level':level,'scope':scope,
                'macro_best_match_f1':float(best.mean()),
                'nonsingleton_macro_best_match_f1':float(best[ntrue>1].mean()) if np.any(ntrue>1) else np.nan,
                'rare_le5_macro_best_match_f1':float(best[ntrue<=5].mean()) if np.any(ntrue<=5) else np.nan})
            if scope=='all':
                pd.DataFrame({'taxid':taxa,'input_count':ntrue,'best_match_f1':best}).to_csv(
                    RESULTS/f'{choice.method}.{level}.classwise.tsv',sep='\t',index=False)
    out=pd.DataFrame(summaries);out.to_csv(RESULTS/'selected_classwise_quality.tsv',sep='\t',index=False)
    return out

def seed_stability(scores):
    all_species=scores[(scores.scope=='all')&(scores.level=='species')&scores.seed.notna()].copy()
    all_species['setting']=all_species.method.str.replace(r'_s\d+','_sSEED',regex=True)
    rows=[]
    for setting,group in all_species.groupby('setting'):
        if len(group)<2:continue
        for (_,a),(_,b) in itertools.combinations(list(group.iterrows()),2):
            pa=RUNS/(a.method+'.labels.npy');pb=RUNS/(b.method+'.labels.npy')
            if not(pa.exists() and pb.exists()):continue
            la=np.load(pa);lb=np.load(pb)
            if len(la)!=len(lb):continue
            rows.append({'setting':setting,'method_a':a.method,'method_b':b.method,
                         'partition_ari':adjusted_rand_score(singletonize(la),singletonize(lb)),
                         'pair_f1_a':a.pair_f1,'pair_f1_b':b.pair_f1,'pair_f1_abs_difference':abs(a.pair_f1-b.pair_f1)})
    result=pd.DataFrame(rows)
    result.to_csv(RESULTS/'seed_stability.tsv',sep='\t',index=False)
    return result

def error_diagnostics(selected):
    frame=manifest();truth=frame.species.to_numpy();taxa=np.unique(truth)
    merges=[];splits=[]
    for choice in selected[selected.selection_level=='species'].itertuples():
        labels=singletonize(np.load(RUNS/(choice.method+'.labels.npy')))
        clusters=np.unique(labels);matrix=contingency_matrix(truth,labels,sparse=True).astype(np.int64).tocsr()
        totals=np.asarray(matrix.sum(axis=1)).ravel()
        retained=np.asarray(matrix.multiply(matrix).sum(axis=1)).ravel()-totals
        lost=totals*(totals-1)//2-retained//2
        for i in np.argsort(lost)[-20:][::-1]:
            if lost[i]==0:continue
            counts=matrix.data[matrix.indptr[i]:matrix.indptr[i+1]]
            splits.append({'method':choice.method,'taxid':taxa[i],'input_count':int(totals[i]),
                           'predicted_groups':len(counts),'false_negative_pairs':int(lost[i]),'largest_group':int(counts.max())})
        matrix=matrix.tocsc();sizes=np.asarray(matrix.sum(axis=0)).ravel()
        retained=np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel()-sizes
        wrong=sizes*(sizes-1)//2-retained//2
        for i in np.argsort(wrong)[-20:][::-1]:
            if wrong[i]==0:continue
            start,end=matrix.indptr[i:i+2];counts=matrix.data[start:end];ids=matrix.indices[start:end]
            top=np.argsort(counts)[-10:][::-1]
            merges.append({'method':choice.method,'cluster':int(clusters[i]),'members':int(sizes[i]),'species_count':len(counts),
                           'false_positive_pairs':int(wrong[i]),'top_species_counts':json.dumps({str(taxa[ids[j]]):int(counts[j]) for j in top})})
    pd.DataFrame(merges).to_csv(RESULTS/'merge_error_clusters.tsv',sep='\t',index=False)
    pd.DataFrame(splits).to_csv(RESULTS/'split_error_taxa.tsv',sep='\t',index=False)

def role_audit(scores,selected):
    frame=manifest(); rows=[]
    pscan=selected[(selected.selection_level=='species')&(selected.group=='graph_pscan')]
    if len(pscan):
        name=pscan.iloc[0].method; roles=np.load(RUNS/name/'roles.npy')
        candidates=frame.loc[np.isin(roles,['hub','ambiguous_border']),['accession','species','genus','path']].copy()
        candidates['role']=roles[np.isin(roles,['hub','ambiguous_border'])]
        candidates.to_csv(RESULTS/'pscan_boundary_candidates.tsv',sep='\t',index=False)
        for row in scores[(scores.scope=='all')&(scores.level=='species')&(scores.get('method_kind')=='pscan')].itertuples():
            other=np.load(RUNS/row.method/'roles.npy')
            for role in ['core','hub','outlier','ambiguous_border']:
                a=roles==role;b=other==role
                rows.append({'reference':name,'method':row.method,'role':role,
                             'reference_nodes':int(a.sum()),'other_nodes':int(b.sum()),
                             'jaccard':float((a&b).sum()/(a|b).sum()) if (a|b).any() else 1.})
    pd.DataFrame(rows).to_csv(RESULTS/'pscan_role_sensitivity.tsv',sep='\t',index=False)
    overlaps=[]; variants=scores[(scores.scope=='all')&(scores.level=='species')&(scores.get('method_kind')=='slpa')]
    flags={}
    for row in variants.itertuples():
        suffix=f'_r{round(row.membership_threshold*100):02d}'
        data=np.load(RUNS/row.source_job/f'membership{suffix}.npz')
        count=np.bincount(data['nodes'],minlength=len(frame));flags[row.method]=count>1
        chosen=frame.loc[count>1,['accession','species','genus']].copy();chosen['membership_count']=count[count>1]
        chosen.to_csv(RESULTS/(row.method+'.overlap_candidates.tsv'),sep='\t',index=False)
    for a,b in itertools.combinations(flags,2):
        if a.rsplit('_r',1)[1]!=b.rsplit('_r',1)[1]:continue
        aa=flags[a];bb=flags[b]
        overlaps.append({'method_a':a,'method_b':b,'overlap_flag_jaccard':float((aa&bb).sum()/(aa|bb).sum()) if (aa|bb).any() else 1.,
                         'overlap_nodes_a':int(aa.sum()),'overlap_nodes_b':int(bb.sum())})
    pd.DataFrame(overlaps).to_csv(RESULTS/'slpa_overlap_stability.tsv',sep='\t',index=False)

def merge_representatives():
    rows=[]
    for path in sorted(RESULTS.glob('*.representatives.json')):rows.extend(json.loads(path.read_text()))
    frame=pd.DataFrame(rows)
    if len(frame):frame.to_csv(RESULTS/'representative_metrics.tsv',sep='\t',index=False)
    return frame

def save_figure(fig,name):
    fig.tight_layout()
    fig.savefig(FIGURES/(name+'.png'),dpi=180,bbox_inches='tight')
    fig.savefig(FIGURES/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)

def figures(scores,selected,jobs,reps):
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(14,6))
    for ax,level in zip(axs,['species','genus']):
        s=selected[selected.selection_level==level].sort_values('calibration_pair_f1')
        y=np.arange(len(s)); ax.barh(y-.18,s.all_pair_f1,.36,label='All inputs (descriptive)')
        ax.barh(y+.18,s.validation_pair_f1,.36,label='Held-out genera (transductive)')
        ax.set_yticks(y,s.group.str.replace('native_','').str.replace('graph_','graph: '))
        ax.set_xlabel('Pairwise F1'); ax.set_xlim(0,1.04);ax.set_title(level+'; settings selected on calibration')
    axs[1].legend(loc='lower right',fontsize=7)
    save_figure(fig,'selected_taxonomy_quality')
    base=scores[(scores.scope=='all')&(scores.level=='species')]
    fig,axs=plt.subplots(1,2,figsize=(12,4))
    for kind in ['single','dbscan','leiden','louvain','pscan']:
        s=base[(base.family=='shared_graph')&(base.method_kind==kind)&(base.seed==42)]
        if kind in ['leiden','louvain']:s=s[s.resolution==1]
        if kind=='pscan':s=s[(s.epsilon==.5)&(s.mu==5)]
        s=s.sort_values('graph_distance')
        if len(s):
            axs[0].plot(s.graph_distance,s.pair_f1,'o-',label=kind)
            axs[1].plot(s.graph_distance,s.assignment_coverage,'o-',label=kind)
    for ax in axs:ax.set_xlabel('Mash threshold on shared recalled graph');ax.legend(fontsize=8)
    axs[0].set_ylabel('Species pairwise F1');axs[1].set_ylabel('Assignment coverage')
    save_figure(fig,'shared_graph_threshold_sensitivity')
    names=['native_greedy_bindash','native_greedy_fastkmv','native_greedy_minhash','native_greedy_kssd','native_mst_kssd','native_dbscan_kssd','native_containment_d020']
    s=jobs[jobs.job.isin(names)&(jobs.status=='ok')].set_index('job').reindex(names).dropna(subset=['wall_seconds'])
    fig,axs=plt.subplots(1,2,figsize=(12,4))
    for ax,col,ylabel in [(axs[0],'wall_seconds','Observed wall time (s)'),(axs[1],'peak_rss_GiB','Peak RSS (GiB)')]:
        ax.bar(np.arange(len(s)),s[col]);ax.set_xticks(np.arange(len(s)),[x.replace('native_','') for x in s.index],rotation=40,ha='right');ax.set_ylabel(ylabel)
    fig.suptitle('Native workflows from genome files; filesystem cache uncontrolled')
    save_figure(fig,'native_workflow_resources')
    if len(reps):
        fig,axs=plt.subplots(2,2,figsize=(11,8))
        for kind,s in reps.groupby('kind'):
            stats=s.groupby('k')
            for ax,col,label in [(axs[0,0],'covered_at_mash_005','Coverage at Mash <= 0.05'),(axs[0,1],'species_represented','Distinct represented species'),(axs[1,0],'mean_jaccard_distance','Mean nearest Jaccard distance'),(axs[1,1],'species_macro_coverage_at_mash_005','Macro species coverage at Mash <= 0.05')]:
                avg=stats[col].mean();lo=stats[col].min();hi=stats[col].max()
                ax.errorbar(avg.index,avg,yerr=np.array([avg-lo,hi-avg]),marker='o',label=kind,capsize=3)
                ax.set_xscale('log');ax.set_xlabel('Representative budget K');ax.set_ylabel(label)
        for ax in axs.ravel():
            ax.set_xlim(40,1300)
            ax.set_xticks([50,200,1000],['50','200','1000'])
        axs[0,0].legend(fontsize=8);fig.suptitle('Same budgets; ranges across available seeds (not confidence intervals)')
        save_figure(fig,'representative_tradeoffs')
    sub=base[base.family=='subset']
    if len(sub):
        fig,axs=plt.subplots(2,2,figsize=(12,9))
        for i,panel in enumerate(['random','balanced']):
            s=sub[(sub.panel==panel)&(sub.distance_threshold==.05)]
            s=s[~s.method.str.contains('pivot_s(?:123|2026)',regex=True)].sort_values('pair_f1')
            names=s.method.str.replace('subset_'+panel+'_','').str.replace('_d050','').str.replace('complete_signed_pivot_s42','Pivot (complete relations)').str.replace('pscan_complete_graph','pSCAN (complete graph)').str.replace('pscan_recalled_induced_graph','pSCAN (recalled graph)').str.replace('mcl_i','MCL inflation ')
            y=np.arange(len(s))
            axs[i,0].barh(y,s.pair_f1);axs[i,0].set_yticks(y,names,fontsize=8)
            axs[i,0].set_xlim(0,1.02);axs[i,0].set_xlabel('Species pairwise F1');axs[i,0].set_title(panel+' panel; d=0.05')
            axs[i,1].barh(y,s.diameter_violation_fraction,color='#ce7838');axs[i,1].set_yticks(y,['']*len(y))
            axs[i,1].set_xlabel('Fraction of within-cluster pairs exceeding threshold')
            for yy,value in zip(y,s.diameter_violation_fraction):
                if value==0:axs[i,1].text(0,yy,' 0',va='center',fontsize=8)
        save_figure(fig,'subset_consistency_tradeoff')
    recall=RESULTS/'graph_recall_audit.json'
    if recall.exists():
        r=pd.DataFrame(json.loads(recall.read_text()));fig,ax=plt.subplots(figsize=(7,4))
        for col,label in [('mean_threshold_recall','Mean per-query edge recall'),('micro_threshold_recall','Pooled edge recall'),('nearest_recovered_when_neighbor_exists','Nearest-distance recovery')]:
            ax.plot(r.threshold,r[col],'o-',label=label)
        ax.set_xlabel('Mash threshold');ax.set_ylabel('Fraction');ax.set_ylim(0,1.04);ax.legend()
        ax.set_title('128 queries against all genomes in retained-Sketch space')
        save_figure(fig,'candidate_graph_recall')
    scale=jobs[jobs.job.str.startswith('scaling_')&(jobs.status=='ok')].copy()
    if len(scale):
        scale['n']=scale.job.str.extract(r'_n(\d+)_')[0].astype(int)
        scale['threads']=scale.job.str.extract(r'_t(\d+)')[0].astype(int)
        fig,axs=plt.subplots(1,2,figsize=(10,4))
        small=scale[scale.n==2000].sort_values('threads');large=scale[scale.threads==64].sort_values('n')
        axs[0].plot(small.threads,small.wall_seconds,'o-');axs[0].set_xlabel('Threads (2,000 genomes)');axs[0].set_ylabel('Observed workflow seconds')
        axs[1].plot(large.n,large.wall_seconds,'o-');axs[1].set_xlabel('Genomes (64 threads)');axs[1].set_ylabel('Observed workflow seconds')
        fig.suptitle('Native KSSD Greedy; one observation per setting; uncontrolled I/O cache')
        save_figure(fig,'native_scaling')

def main():
    consolidate()
    scores=pd.read_csv(RESULTS/'clustering_metrics.tsv',sep='\t')
    for col in ['seed','method_kind','resolution','epsilon','mu','panel','distance_threshold']:
        if col not in scores:scores[col]=np.nan
    jobs=collect_jobs();selected=select_settings(scores);reps=merge_representatives()
    classwise_quality(selected)
    error_diagnostics(selected)
    seed_stability(scores);role_audit(scores,selected);figures(scores,selected,jobs,reps)
    print(json.dumps({'metric_rows':len(scores),'jobs':len(jobs),'job_status':jobs.status.value_counts().to_dict(),'selected_rows':len(selected),'representative_results':len(reps)}))

if __name__=='__main__':main()
