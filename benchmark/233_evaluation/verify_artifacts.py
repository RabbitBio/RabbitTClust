"""Record reproducibility and audit completed outputs, without touching input data."""
import hashlib
import importlib.metadata
import json
import platform
import re
import subprocess
import tarfile
import time
from pathlib import Path
import numpy as np
from common import ROOT, DATA, RUNS, RESULTS, REPO, manifest

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024**2),b''):h.update(block)
    return h.hexdigest()

def command(args,cwd=None):
    r=subprocess.run(args,cwd=cwd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    return {'returncode':r.returncode,'output':r.stdout}

def main():
    frame=manifest();issues=[];checks={};records=[]
    for path in sorted(RESULTS.glob('*.metrics.json')):
        rows=json.loads(path.read_text());records.extend(rows)
        species=[r for r in rows if r['scope']=='all' and r['level']=='species']
        if len(rows)!=6 or len(species)!=1:issues.append(f'incomplete metric records: {path.name}');continue
        row=species[0];labels=np.load(RUNS/(row['method']+'.labels.npy'))
        expected=row['n'] if row['family']=='subset' else len(frame)
        if len(labels)!=expected:issues.append(f'labels length: {row["method"]}')
        for r in rows:
            for key in ['pair_precision','pair_recall','pair_f1','nmi','assignment_coverage']:
                if not np.isfinite(r[key]) or not 0<=r[key]<=1+1e-9:issues.append(f'invalid metric {row["method"]} {key}')
    checks['metric_configurations']=len(records)//6
    jobs=[]
    for path in sorted(RUNS.glob('*/job.json')):
        job=json.loads(path.read_text());jobs.append(job)
        if 'returncode' not in job:issues.append(f'running job: {job["name"]}')
        if job.get('returncode')==0 and (job['name'].startswith('native_') or job['name'].startswith('scaling_')):
            members=[]
            with (path.parent/'clusters').open() as stream:
                for line in stream:
                    match=re.search(r'GC[AF]_\d+\.\d+',line)
                    if match:members.append(match.group())
            expected=len(frame)
            if job['name'].startswith('scaling_'):expected=int(re.search(r'_n(\d+)_',job['name']).group(1))
            if len(members)!=expected or len(set(members))!=expected:issues.append(f'native membership mapping {job["name"]}: {len(members)} / {expected}')
    checks['jobs']=len(jobs)
    checks['nonzero_exit_jobs']=[x['name'] for x in jobs if x.get('returncode',0)!=0]
    expected_jobs=104+int((RUNS/'strict_parent_audit/job.json').exists())
    checks['expected_process_count']=expected_jobs
    if len(jobs)!=expected_jobs:issues.append(f'expected {expected_jobs} measured processes, found {len(jobs)}')
    for marker in ['graph_queue_finished.json','extended_queue_finished.json','final_tasks_finished.json']:
        if not (RESULTS/marker).exists():issues.append(f'missing queue marker {marker}')
    input_paths=[REPO/'233.list',Path('/home/bigssd/zt/ref/233_species_groundtruth'),Path('/home/bigssd/zt/ref/233_genus_groundtruth')]
    audit=json.loads((DATA/'audit.json').read_text())
    current={str(p):digest(p) for p in input_paths}
    for path,value in current.items():
        if value!=audit['input_sha256'][path]:issues.append(f'input list/truth changed: {path}')
    scripts={str(p.relative_to(REPO)):digest(p) for p in sorted((REPO/'benchmark/233_evaluation').iterdir()) if p.is_file()}
    with tarfile.open(RESULTS/'experiment_source.tar.gz','w:gz') as archive:
        for name in sorted(scripts):archive.add(REPO/name,arcname=name)
        archive.add(REPO/'.gitignore',arcname='.gitignore')
    binaries=[ROOT/'build/greedy/clust-greedy',ROOT/'build/greedy/clust-containment',ROOT/'build/mst/clust-mst',ROOT/'build/dbscan/clust-dbscan',ROOT/'build/libdistance233.so',ROOT/'third_party/pSCAN/pscan']
    packages={}
    for package in ['numpy','pandas','scipy','scikit-learn','matplotlib','numba','igraph','leidenalg','banditpam','markov-clustering']:
        try:packages[package]=importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:packages[package]=None
    repro={'created_unix':time.time(),'python':platform.python_version(),'platform':platform.platform(),
        'packages':packages,'input_list_and_truth_sha256':current,'raw_genome_hashes':'not recomputed; paths and sizes audited, decompression had CRC validation',
        'final_script_sha256':scripts,'binaries_sha256':{str(p):digest(p) for p in binaries},
        'source_archive_sha256':digest(RESULTS/'experiment_source.tar.gz'),
        'git_head':command(['git','rev-parse','HEAD'],REPO),'submodules':command(['git','submodule','status','--recursive'],REPO),
        'git_status':command(['git','status','--short'],REPO),'tracked_source_diff':command(['git','diff'],REPO),
        'pscan_git_head':command(['git','rev-parse','HEAD'],ROOT/'third_party/pSCAN'),
        'banditpam_source_head':command(['git','rev-parse','HEAD'],ROOT/'third_party/BanditPAM'),
        'cpu':command(['lscpu']),'memory':Path('/proc/meminfo').read_text(),
        'protocol_audit_time_sha256':audit['input_sha256'][str(REPO/'benchmark/233_evaluation/PROTOCOL.md')],
        'protocol_final_sha256':digest(REPO/'benchmark/233_evaluation/PROTOCOL.md'),
        'protocol_note':'Final protocol includes explicitly labeled execution-time amendments.'}
    (RESULTS/'reproducibility.json').write_text(json.dumps(repro,indent=2)+'\n')
    checks.update(issues=issues,passed=not issues)
    (RESULTS/'integrity.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks,indent=2))
    if issues:raise SystemExit(1)

if __name__=='__main__':main()
