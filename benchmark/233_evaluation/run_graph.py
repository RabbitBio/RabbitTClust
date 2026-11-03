import json
import sys
import time
from common import ROOT,RUNS,REPO,consolidate
from run_native import run

python=ROOT/'venv/bin/python'
script=REPO/'benchmark/233_evaluation/graph_case.py'

def case(kind,d=.05,res=1,eps=.5,mu=5,seed=42):
    name=f'graph_{kind}_d{round(d*1000):03d}'
    if kind in ['leiden','louvain']:
        name+=f'_res{res:g}'
    if kind=='pscan':name+=f'_eps{eps:g}_mu{mu}'
    if kind=='dbscan':name+=f'_mu{mu}'
    if kind in ['leiden','louvain','labelprop','slpa','pivot']:name+=f'_s{seed}'
    run(name,[python,script,kind,'--name',name,'--distance',d,'--resolution',res,
              '--epsilon',eps,'--mu',mu,'--seed',seed],limit=900)

if __name__=='__main__':
    cache_files=list((ROOT/'runs/native_mst_kssd').glob('*/edge.mst'))
    if len(cache_files)==1:
        run('native_dbscan_kssd_pruned',[ROOT/'build/dbscan/clust-dbscan',
            '--sketch','kssd','--presketched',cache_files[0].parent,'-l',
            '--eps','.05','--minpts','5','--knn','128','--max-posting','10000',
            '-t','64','-o','clusters','-e'],limit=900)
    for d in [.02,.03,.05,.08]:
        case('single',d)
        case('dbscan',d)
        for res in [.5,1,2]:
            case('leiden',d,res=res)
            case('louvain',d,res=res)
        for eps in [.3,.5,.7]:
            for mu in [3,5]:
                case('pscan',d,eps=eps,mu=mu)
    for seed in [42,123,2026]:
        case('labelprop',seed=seed)
        case('pivot',seed=seed)
        case('slpa',seed=seed)
    consolidate()
    (ROOT/'reports/graph_queue_finished.json').write_text(json.dumps({'finished':time.time()})+'\n')
    print('GRAPH_QUEUE_FINISHED',flush=True)
