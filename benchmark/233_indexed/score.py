"""Truth is used only after native runs finish. Writes only to this experiment."""
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics.cluster import contingency_matrix

from run import BASE, ROOT, REPO
sys.path.insert(0,str(REPO/'benchmark/233_evaluation'))
import common
common.ROOT=ROOT;common.RUNS=ROOT/'runs';common.RESULTS=ROOT/'reports';common.DATA=BASE/'data'

def summary(folder):
    result={}
    for key,value in pd.read_csv(folder/'clusters.summary.tsv',sep='\t',dtype=str).itertuples(index=False):
        try:result[key]=float(value)
        except ValueError:result[key]=value
    return result

def classwise(frame,labels,name):
    rows=[]
    for scope in ['all','calibration','validation']:
        for level in ['species','genus']:
            valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy()
            if scope!='all':valid &= frame.split.to_numpy()==scope
            matrix=contingency_matrix(frame[level].to_numpy()[valid],labels[valid],sparse=True).astype(np.int64).tocsr()
            nr=np.asarray(matrix.sum(axis=1)).ravel();nc=np.asarray(matrix.sum(axis=0)).ravel();coo=matrix.tocoo()
            best=np.zeros(len(nr));np.maximum.at(best,coo.row,2*coo.data/(nr[coo.row]+nc[coo.col]))
            rows.append(dict(method=name,scope=scope,level=level,macro_best_match_f1=float(best.mean()),
                             nonsingleton_macro_best_match_f1=float(best[nr>1].mean()),
                             rare_le5_macro_best_match_f1=float(best[nr<=5].mean())))
    return rows

def main():
    frame=common.manifest();jobs=[];representatives=[];classes=[]
    for folder in sorted((ROOT/'runs').iterdir()):
        if not (folder/'job.json').exists():continue
        job=json.loads((folder/'job.json').read_text())
        resource={'name':folder.name,'returncode':job.get('returncode'),'wall_seconds':job.get('elapsed_seconds'),
                  **common.parse_time(folder/'time.txt')}
        if job.get('returncode')!=0:jobs.append(resource);continue
        stat=summary(folder) if (folder/'clusters.summary.tsv').exists() else {}
        resource.update(stat);jobs.append(resource)
        if (folder/'clusters.members.tsv').exists():
            members=pd.read_csv(folder/'clusters.members.tsv',sep='\t',keep_default_na=False)
            assert np.array_equal(members.node_id,np.arange(len(frame)))
            assert np.array_equal(members.path,frame.path)
            labels=members.cluster.to_numpy()
        else:labels=common.parse_native(folder/'clusters',frame)
        if stat.get('mode')=='budget':
            reps=pd.read_csv(folder/'clusters.representatives.tsv',sep='\t').node_id.to_numpy()
            assert len(reps)==len(set(reps))==len(np.unique(labels))
            mash=members.mash_distance.to_numpy();jd=members.jaccard_distance.to_numpy()
            rec={**resource,'k':len(reps),'covered_at_mash_005':float(np.mean(mash<=.05)),
                 'zero_overlap_fraction':float(np.mean(jd==1)),'p95_jaccard_distance':float(np.quantile(jd,.95)),
                 'max_jaccard_distance':float(jd.max()),'mean_mash_distance':float(mash.mean()),
                 'short_representative_fraction':float(np.mean(members.length.to_numpy()[reps]<1e6)),
                 'small_sketch_representative_fraction':float(np.mean(members.sketch_hashes.to_numpy()[reps]<50))}
            for level in ['species','genus']:
                valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy();truth=frame[level].to_numpy()
                chosen=set(truth[reps[valid[reps]]]);counts=frame.loc[valid,level].value_counts()
                rare=set(counts[counts<=5].index)
                rec[level+'_represented']=len(chosen);rec[level+'_rare_represented']=len(chosen&rare)
                for scope in ['all','calibration','validation']:
                    mask=valid.copy()
                    if scope!='all':mask &= frame.split.to_numpy()==scope
                    by_class=pd.DataFrame({'taxid':truth[mask],'covered':mash[mask]<=.05}).groupby('taxid').covered.mean()
                    rec[f'{level}_{scope}_macro_coverage_005']=float(by_class.mean())
                    rec[f'{scope}_coverage_005']=float(np.mean(mash[mask]<=.05))
            representatives.append(rec)
        elif not (ROOT/'reports'/(folder.name+'.metrics.json')).exists():
            common.evaluate(folder.name,labels,frame,resource)
        if stat.get('mode')=='strict':
            parent=common.parse_native(folder/'clusters.parents',frame)
            pname=folder.name+'_parents'
            if not (ROOT/'reports'/(pname+'.metrics.json')).exists():common.evaluate(pname,parent,frame)
            cfile=ROOT/'reports'/(folder.name+'.classwise.json')
            if not cfile.exists():cfile.write_text(json.dumps(classwise(frame,labels,folder.name)+classwise(frame,parent,pname),indent=2))
            classes.extend(json.loads(cfile.read_text()))
            np.save(folder/'labels.npy',labels);np.save(folder/'parents.labels.npy',parent)
    pd.DataFrame(jobs).to_csv(ROOT/'reports/job_resources.tsv',sep='\t',index=False)
    pd.DataFrame(representatives).to_csv(ROOT/'reports/representatives.tsv',sep='\t',index=False)
    pd.DataFrame(classes).to_csv(ROOT/'reports/classwise_quality.tsv',sep='\t',index=False)
    common.consolidate()
    if representatives:
        print(pd.DataFrame(representatives)[['name','wall_seconds','covered_at_mash_005','species_represented','genus_represented']].to_string(index=False))

if __name__=='__main__':main()
