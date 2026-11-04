"""Serial, isolated exact-objective Facility Location optimization study."""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

REPO=Path(__file__).resolve().parents[2]
BASE=REPO.parent/'experiments/RabbitTClust_233_20261102'
ROOT=REPO.parent/'experiments/RabbitTClust_233_facility_optimized_20261103'
BUILD=ROOT/'build'
OLD=REPO.parent/'experiments/RabbitTClust_233_full_default_20261103/build'

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def run(name,k,extra=(),baseline=False,raw=False,version1=False,prefix=()):
    binary=(OLD if baseline else ROOT/'version1' if version1 else BUILD)/'clust-budget'
    folder=ROOT/'runs'/name;folder.mkdir(parents=True,exist_ok=True)
    provenance={'binary':str(binary),'binary_sha256':digest(binary),
        'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip()}
    if not baseline:
        source=ROOT/'version1' if version1 else REPO
        provenance['source_sha256']={str(p.relative_to(source)):digest(p) for p in [
            source/'src/indexed_clustering.cpp',source/'src/indexed_clustering.h',source/'src/indexed_clustering_main.cpp']}
    if raw:
        # The study runner uses each output folder as cwd. Expand paths from
        # the repository's 233.list without resolving the 233 directory symlink,
        # preserving the identifiers in the existing cache and manifest.
        listing=ROOT/'data/233.absolute.list';listing.parent.mkdir(exist_ok=True)
        content=''.join(str(REPO/line.strip())+'\n' for line in (REPO/'233.list').read_text().splitlines() if line.strip())
        if listing.exists():assert listing.read_text()==content
        else:listing.write_text(content)
        provenance['input_list_sha256']=digest(REPO/'233.list')
        provenance['absolute_list_sha256']=digest(listing)
        inputs=['-l','-i',listing,'-k','20','--scaled','10000','--seed','42']
    else:inputs=['--load-sketch',BASE/'data/full.fmh']
    record=folder/'provenance.json'
    if record.exists():
        assert json.loads(record.read_text())['binary_sha256']==provenance['binary_sha256'], 'Use a new run name for a changed binary'
    else:record.write_text(json.dumps(provenance,indent=2)+'\n')
    spec=importlib.util.spec_from_file_location('optimization_runner',REPO/'benchmark/233_evaluation/run_native.py')
    runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner);runner.ROOT=ROOT
    runner.run(name,[*prefix,binary,*inputs,'-K',str(k),'-t','64',
        '-o','clusters',*(() if baseline else ('--progress',)),*extra],limit=3600)
    job=json.loads((folder/'job.json').read_text())
    if job['returncode']!=0:raise RuntimeError(f'Failed {name}: inspect {folder}')
    with (folder/'clusters.summary.tsv').open() as f:summary=dict(csv.reader(f,delimiter='\t'))
    assert int(float(summary['nodes']))==208753
    assert int(float(summary['candidate_count']))==208753
    assert int(float(summary['representatives']))==k
    assert float(summary['distance_matrix_entries'])==0
    with (folder/'clusters.representatives.tsv').open() as f:reps=list(csv.DictReader(f,delimiter='\t'))
    assert len(reps)==len({r['node_id'] for r in reps})==k
    assert sum(int(r['assigned_members']) for r in reps)==208753
    assert all(int(r['assigned_members'])>0 for r in reps)
    return folder

def compare(left,right):
    files=['clusters','clusters.candidates.tsv','clusters.members.tsv',
           'clusters.representatives.list','clusters.representatives.tsv','clusters.gains.tsv']
    comparisons={name:digest(left/name)==digest(right/name) for name in files}
    assert all(comparisons.values()),comparisons
    return comparisons

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=['baseline','optimized2000','optimized20000','v2_2000','v2_20000','v2_raw20000','eager2000','fixed2000','no_reuse2000'])
    args=parser.parse_args()
    if args.phase=='baseline':run('baseline_all_k2000',2000,baseline=True)
    elif args.phase=='optimized2000':
        folder=run('optimized_all_k2000',2000,version1=True)
        checks=compare(ROOT/'runs/baseline_all_k2000',folder)
        (folder/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')
    elif args.phase=='optimized20000':run('optimized_all_k20000',20000)
    elif args.phase=='v2_2000':
        folder=run('optimized_v2_all_k2000',2000)
        checks=compare(ROOT/'runs/baseline_all_k2000',folder)
        (folder/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')
    elif args.phase=='v2_20000':run('optimized_v2_all_k20000',20000)
    elif args.phase=='v2_raw20000':
        folder=run('optimized_v2_raw_all_k20000',20000,raw=True)
        checks=compare(ROOT/'runs/optimized_v2_all_k20000',folder)
        (folder/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')
    else:
        option={'eager2000':'--eager-init','fixed2000':'--fixed-lazy-batch','no_reuse2000':'--no-query-reuse'}[args.phase]
        folder=run(args.phase,2000,[option])
        checks=compare(ROOT/'runs/optimized_all_k2000',folder)
        (folder/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')

if __name__=='__main__':main()
