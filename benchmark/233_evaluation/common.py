import csv
import json
import os
from pathlib import Path
import re
import resource
import time
import sys

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, homogeneity_completeness_v_measure
from sklearn.metrics.cluster import contingency_matrix

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO.parent / 'experiments/RabbitTClust_233_20261102'
DATA = ROOT / 'data'
RUNS = ROOT / 'runs'
RESULTS = ROOT / 'reports'
RESULTS.mkdir(exist_ok=True)

def manifest():
    return pd.read_csv(DATA/'manifest.tsv', sep='\t', keep_default_na=False,
                       dtype={'accession':str,'species':str,'genus':str})

def singletonize(labels):
    labels = np.asarray(labels, dtype=np.int64).copy()
    noise = labels < 0
    start = labels[~noise].max(initial=-1) + 1
    labels[noise] = np.arange(start, start + noise.sum())
    return labels

def metrics(truth, predicted):
    truth = np.asarray(truth)
    raw = np.asarray(predicted, dtype=np.int64)
    n = len(truth)
    if n == 0:
        return {'n':0}
    predicted = singletonize(raw)
    c = contingency_matrix(truth, predicted, sparse=True).astype(np.int64).tocsr()
    r = np.asarray(c.sum(axis=1)).ravel()
    s = np.asarray(c.sum(axis=0)).ravel()
    cells = c.tocoo()
    tp = int(np.sum(c.data * (c.data - 1) // 2))
    pp = int(np.sum(s * (s-1)//2))
    tt = int(np.sum(r * (r-1)//2))
    precision = tp/pp if pp else 1.0
    recall = tp/tt if tt else 1.0
    f1 = 2*precision*recall/(precision+recall) if precision+recall else 0.0
    purity = float(c.max(axis=0).toarray().sum()/n)
    macro_recall = float(np.mean(c.max(axis=1).toarray().ravel()/r))
    b3p = float(np.sum(cells.data.astype(float)**2/s[cells.col])/n)
    b3r = float(np.sum(cells.data.astype(float)**2/r[cells.row])/n)
    hom, comp, v = homogeneity_completeness_v_measure(truth,predicted)
    return {'n':n,'clusters':len(s),'true_classes':len(r),'pair_precision':precision,
            'pair_recall':recall,'pair_f1':f1,'true_positive_pairs':tp,
            'predicted_positive_pairs':pp,'true_positive_pairs_possible':tt,
            'ari':float(adjusted_rand_score(truth,predicted)),
            'nmi':float(normalized_mutual_info_score(truth,predicted)),
            'homogeneity':float(hom),'completeness':float(comp),'purity':purity,
            'b3_precision':b3p,'b3_recall':b3r,'macro_class_recall':macro_recall,
            'singleton_fraction':float(np.sum(s==1)/n),
            'largest_cluster':int(s.max()),'assignment_coverage':float(np.mean(raw>=0))}

def evaluate(name, labels, frame=None, extra=None):
    if frame is None:
        frame = manifest()
    labels = np.asarray(labels,dtype=np.int64)
    if len(labels) != len(frame):
        raise ValueError(f'Label length mismatch: {name}')
    np.save(RUNS/(name+'.labels.npy'), labels)
    records = []
    for scope in ['all','calibration','validation']:
        mask = np.ones(len(frame),dtype=bool) if scope=='all' else (frame['split'].to_numpy()==scope)
        for level in ['species','genus']:
            valid=frame[level].str.fullmatch(r'[1-9][0-9]*').to_numpy()
            scored=mask & valid
            rec = {'method':name,'scope':scope,'level':level,**(extra or {}),
                   'truth_coverage':float(np.sum(scored)/np.sum(mask)) if np.sum(mask) else 0,
                   'unknown_truth_count':int(np.sum(mask & ~valid)),
                   **metrics(frame[level].to_numpy()[scored], labels[scored])}
            assigned = scored & (labels>=0)
            if assigned.any() and np.any(mask & (labels<0)):
                a = metrics(frame[level].to_numpy()[assigned],labels[assigned])
                for field in ['n','pair_precision','pair_recall','pair_f1','ari','nmi']:
                    rec['assigned_only_'+field]=a[field]
            records.append(rec)
    (RESULTS/(name+'.metrics.json')).write_text(json.dumps(records,indent=2)+'\n')
    all_species = next(r for r in records if r['scope']=='all' and r['level']=='species')
    print(json.dumps({'method':name,**{key:all_species[key] for key in ['clusters','pair_f1','ari','nmi','assignment_coverage']} }),flush=True)
    return records

def parse_native(path, frame=None):
    if frame is None:
        frame=manifest()
    lookup={a:i for i,a in enumerate(frame.accession)}
    labels=np.full(len(frame),-1,dtype=np.int64)
    assigned=set()
    current=None
    dbscan_clusters=None
    unknown=[]
    with Path(path).open() as stream:
        for line in stream:
            count_match=re.match(r'# Total clusters:\s*(\d+)',line)
            if count_match:
                dbscan_clusters=int(count_match.group(1))
                continue
            match=re.match(r'the cluster\s+(-?\d+)\s+is:',line)
            if match:
                current=int(match.group(1)); continue
            match=re.search(r'GC[AF]_\d+\.\d+',line)
            if match:
                if current is None:
                    raise ValueError(f'Member before cluster header: {path}')
                accession=match.group()
                if accession not in lookup:
                    unknown.append(accession); continue
                i=lookup[accession]
                if i in assigned:
                    raise ValueError(f'Duplicate output accession {accession}')
                assigned.add(i)
                labels[i]=-1 if dbscan_clusters is not None and current>=dbscan_clusters else current
    if unknown:
        raise ValueError(f'Unknown accessions: {unknown[:5]}')
    return labels

def parse_time(path):
    result={}
    if not Path(path).exists():
        return result
    for line in Path(path).read_text().splitlines():
        if 'Maximum resident set size (kbytes):' in line:
            result['peak_rss_GiB']=float(line.rsplit(':',1)[1])/(1024**2)
        elif 'User time (seconds):' in line:
            result['user_seconds']=float(line.rsplit(':',1)[1])
        elif 'System time (seconds):' in line:
            result['system_seconds']=float(line.rsplit(':',1)[1])
    return result

def consolidate():
    rows=[]
    for path in sorted(RESULTS.glob('*.metrics.json')):
        rows.extend(json.loads(path.read_text()))
    if rows:
        pd.DataFrame(rows).to_csv(RESULTS/'clustering_metrics.tsv',sep='\t',index=False)

if __name__=='__main__':
    frame=manifest()
    for folder in sorted(RUNS.glob('native_*')):
        job=folder/'job.json'
        if not job.exists() or json.loads(job.read_text()).get('returncode')!=0:
            continue
        info=json.loads(job.read_text())
        metrics_file=RESULTS/(folder.name+'.metrics.json')
        if not metrics_file.exists() or '--force' in sys.argv:
            evaluate(folder.name,parse_native(folder/'clusters',frame),frame,
                     {'wall_seconds':info['elapsed_seconds'],**parse_time(folder/'time.txt'),'family':'native'})
    consolidate()
