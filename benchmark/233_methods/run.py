"""Frozen controlled study. No taxonomy is read by any production selector."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

REPO=Path(__file__).resolve().parents[2]
BASE=REPO.parent/'experiments/RabbitTClust_233_20261102'
OLD=REPO.parent/'experiments/RabbitTClust_233_indexed_20261103'
ROOT=REPO.parent/'experiments/RabbitTClust_233_methods_20261103'
BUILD=ROOT/'build'
sys.path.insert(0,str(REPO/'benchmark/233_evaluation'))
import run_native
run_native.ROOT=ROOT

def run(name,binary,args,cache=None,threads=64):
    folder=ROOT/'runs'/name;folder.mkdir(parents=True,exist_ok=True)
    files=['src/indexed_clustering.cpp','src/indexed_clustering.h','src/indexed_clustering_main.cpp',
           'benchmark/233_methods/PROTOCOL.md']
    if not (folder/'source.json').exists():
        record={p:hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in files}
        record['binary']=hashlib.sha256((BUILD/binary).read_bytes()).hexdigest()
        (folder/'source.json').write_text(json.dumps(record,indent=2)+'\n')
    run_native.run(name,[BUILD/binary,'--load-sketch',cache or BASE/'data/full.fmh',
        '-t',str(threads),'-o','clusters',*args],limit=900)
    if json.loads((folder/'job.json').read_text())['returncode']!=0:raise RuntimeError(name)

def budget():
    for seed in [42,123,2026]:
        for policy in ['uniform','mixed','stratified','representatives']:
            name=f'facility_{policy}_m4000_a0_s{seed}'
            run(name,'clust-budget',['-K','200','--candidates','4000','--candidate-policy',policy,
                '--selection-seed',str(seed),'--pool-coverage'])
            if policy=='mixed':
                fixed=ROOT/'data'/f'mixed_m4000_s{seed}.list'
                with (ROOT/'runs'/name/'clusters.candidates.tsv').open() as f:
                    fixed.write_text(''.join(r['path']+'\n' for r in csv.DictReader(f,delimiter='\t')))
                for alpha,label in [('.5','05'),('1','1')]:
                    run(f'facility_fixedmixed_m4000_a{label}_s{seed}','clust-budget',[
                        '-K','200','--selection-seed',str(seed),'--candidate-list',fixed,
                        '--balance',alpha,'--pool-coverage'])
        for m in [500,2000,8000]:
            run(f'facility_uniform_m{m}_a0_s{seed}','clust-budget',[
                '-K','200','--candidates',str(m),'--candidate-policy','uniform',
                '--selection-seed',str(seed),'--pool-coverage'])

def strict():
    parent=OLD/'runs/strict_cached_d005/clusters.parents'
    for order,seeds in [('anchor',[42]),('input',[42]),('size',[42]),('random',[42,123,2026])]:
        for seed in seeds:
            run(f'strict_{order}_s{seed}','clust-strict',[
                '--parents',parent,'--order',order,'--order-seed',str(seed)])
    run('strict_random_s42_no_certificates','clust-strict',[
        '--parents',parent,'--order','random','--order-seed','42','--no-certificates'])

def small():
    for n,k in [(256,20),(1024,50),(4096,100)]:
        for policy,m in [('uniform',n),('uniform',n//4),('stratified',n//4)]:
            run(f'small_n{n}_{policy}_m{m}','clust-budget',['-K',str(k),
                '--candidate-policy',policy,'--candidates',str(m),'--pool-coverage'],
                cache=ROOT/'data'/f'subset_{n}.fmh',threads=8)
    for parent in ['global','greedy']:
        # All 96 possible anchors avoid a hidden change in the four sampled
        # anchor candidates when the parent member order changes.
        args=['--order','anchor','--anchor-candidates','96']
        if parent=='global':args+=['--parents',ROOT/'data/case96.parents']
        run(f'case96_{parent}','clust-strict',args,cache=ROOT/'data/case96.fmh',threads=8)

def exploratory():
    # Post-protocol follow-up prompted by loss of populous parents under uniform
    # parent sampling. Every original parent center enters the candidate pool.
    run('exploratory_all_parent_representatives','clust-budget',[
        '-K','200','--candidate-policy','representatives','--candidates','24727','--pool-coverage'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['budget','strict','small','exploratory','all'])
    phase=p.parse_args().phase
    for name,func in [('budget',budget),('strict',strict),('small',small),('exploratory',exploratory)]:
        if phase in [name,'all']:func()
    print('METHODS_QUEUE_FINISHED',flush=True)
