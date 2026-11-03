"""Serial measured jobs. No truth labels, no distance matrices, no old outputs overwritten."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
BASE = REPO.parent / 'experiments/RabbitTClust_233_20261102'
ROOT = REPO.parent / 'experiments/RabbitTClust_233_indexed_20261103'
BUILD = ROOT / 'build'
sys.path.insert(0, str(REPO / 'benchmark/233_evaluation'))
import run_native
run_native.ROOT = ROOT

def run(name, binary, args, raw=False, limit=900, threads=64):
    # Freeze the historical study's pool instead of relying on today's default.
    if binary=='clust-budget' and '--candidates' not in args and '--candidate-list' not in args:
        args=[*args,'--candidates','4000']
    source_files = ['src/indexed_clustering.cpp','src/indexed_clustering.h',
                    'src/indexed_clustering_main.cpp','src/containment_scc.cpp']
    folder = ROOT/'runs'/name
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder/'source.json').exists():
        (folder/'source.json').write_text(json.dumps({p:hashlib.sha256((REPO/p).read_bytes()).hexdigest()
                                                    for p in source_files}, indent=2))
    data = ['-l','-i',BASE/'data/genomes.absolute.list','-k','20','-m','10000'] if raw else [
        '--load-sketch',BASE/'data/full.fmh']
    run_native.run(name,[BUILD/binary,*data,'-t',str(threads),'-o','clusters',*args],limit=limit)
    status=json.loads((folder/'job.json').read_text())
    if status['returncode'] != 0:
        raise RuntimeError(f'{name} failed; inspect {folder}/console.log')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=['smoke','full','budget','strict','ablation'])
    phase=parser.parse_args().phase
    if phase=='smoke':
        run('budget_cached_k200_a0_s42','clust-budget',['-K','200'])
        run('strict_cached_d005','clust-strict',[])
    elif phase=='full':
        for repeat in [1,2,3]:
            run_native.run(f'mst_full_r{repeat}',[BASE/'build/mst/clust-mst','-l','-i',
                BASE/'data/genomes.absolute.list','--sketch','kssd','-k','20','-d','.05',
                '-m','10000','-t','64','-o','clusters'])
            run(f'budget_full_k200_a0_r{repeat}','clust-budget',['-K','200'],raw=True)
            run(f'strict_full_d005_r{repeat}','clust-strict',[],raw=True)
            run(f'budget_full_k200_a05_r{repeat}','clust-budget',['-K','200','--balance','.5'],raw=True)
        run('budget_full_k200_a0_r4','clust-budget',['-K','200'],raw=True)
    elif phase=='budget':
        for k in [50,200,1000]:
            for seed in [42,123,2026]:
                for alpha,label in [('0','0'),('.5','05'),('1','1')]:
                    run(f'budget_cached_k{k}_a{label}_s{seed}','clust-budget',[
                        '-K',str(k),'--balance',alpha,'--selection-seed',str(seed)])
                for method in ['random','farthest']:
                    run(f'{method}_cached_k{k}_s{seed}','clust-budget',[
                        '-K',str(k),'--method',method,'--selection-seed',str(seed)])
    elif phase=='strict':
        for distance,label in [('.03','003'),('.05','005'),('.08','008')]:
            args=['-d',distance]
            if label!='005':
                args+=['--parents',ROOT/'runs/strict_cached_d005/clusters.parents']
            run(f'strict_cached_d{label}','clust-strict',args)
        run('strict_kssd_parents','clust-strict',['--parents',BASE/'runs/native_greedy_kssd/clusters'])
    elif phase=='ablation':
        run('strict_no_certificates','clust-strict',['--no-certificates'])
        run('strict_no_size_pruning','clust-strict',['--no-size-pruning'])
        run('budget_no_size_pruning','clust-budget',['-K','200','--no-size-pruning'])
        run('budget_lazy_batch8','clust-budget',['-K','200','--lazy-batch','8'])
        run('budget_threads8','clust-budget',['-K','200'],threads=8)
        run('strict_threads8','clust-strict',[],threads=8)
    print('QUEUE_FINISHED',phase,flush=True)

if __name__=='__main__':main()
