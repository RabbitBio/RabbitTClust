"""Run sequential, fully recorded performance cases; never overwrite a run."""
import argparse
import csv
import datetime
import hashlib
import json
import os
import pathlib
import subprocess
import time
from external_benchmark import legacy_command

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--binary',default='build-block/block-graph')
    p.add_argument('--source-provenance',help='Prior provenance JSON for an older binary; binary hash must match')
    p.add_argument('--input',required=True)
    p.add_argument('--output',required=True)
    p.add_argument('--compact-paths',action='store_true',help='Store lossless interval paths without expanding occurrence/edge TSVs')
    p.add_argument('--reference-search',action='store_true',help='Use sort-all search for an implementation ablation')
    p.add_argument('--no-query-reuse',action='store_true',help='Disable identical query reuse for ablation')
    p.add_argument('--sketch',choices=['none','bindash','kssd'],default='none')
    p.add_argument('--sketch-k',type=int,default=20)
    p.add_argument('--sketch-bins',type=int,default=4096)
    p.add_argument('--sketch-candidates',type=int,default=16)
    p.add_argument('--sketch-postings',type=int,default=256)
    p.add_argument('--kssd-drlevel',type=int,default=1)
    p.add_argument('--kssd-subk',type=int,default=4)
    p.add_argument('--cases',default='128:1:32,128:16:32,1000:16:32,10000:16:32',help='count:threads:batch tuples')
    a=p.parse_args();root=pathlib.Path(a.output);root.mkdir(parents=True,exist_ok=False)
    binary=pathlib.Path(a.binary).absolute();listing=pathlib.Path(a.input).absolute()
    source_root=pathlib.Path(__file__).resolve().parents[2]
    sources=['src/block_graph.cpp','src/block_graph.h','src/block_graph_index.h','src/block_graph_main.cpp',
             'src/block_graph_sketch.cpp','src/block_graph_sketch.h','src/block_graph_projection.h','RabbitSketch/src/BinDash.cpp',
             'RabbitSketch/src/BinDash.h','RabbitSketch/src/Kssd.cpp','RabbitSketch/src/Sketch.h','RabbitSketch/src/shuffle.cpp']
    source_paths={s:source_root/s for s in sources};prior=None
    if a.source_provenance:
        prior=json.loads(pathlib.Path(a.source_provenance).read_text())
        if prior['binary_sha256']!=hashlib.sha256(binary.read_bytes()).hexdigest():raise ValueError('prior provenance binary hash mismatch')
    def source_hashes():return prior['source_sha256'] if prior else {s:hashlib.sha256(path.read_bytes()).hexdigest() for s,path in source_paths.items()}
    provenance={'binary':str(binary),'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),
                'input':str(listing),'input_sha256':hashlib.sha256(listing.read_bytes()).hexdigest(),
                'source_sha256':source_hashes(),'source_paths':{} if prior else {s:str(path) for s,path in source_paths.items()},
                'source_provenance':a.source_provenance,
                'timestamp_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'scheduler_nice':os.getpriority(os.PRIO_PROCESS,0),
                'allowed_cpus':sorted(os.sched_getaffinity(0)),
                'openmp_environment':{k:os.environ.get(k) for k in ['OMP_PROC_BIND','OMP_PLACES','OMP_WAIT_POLICY','OMP_NUM_THREADS']},
                'cases':a.cases,'compact_paths':a.compact_paths,'reference_search_requested':a.reference_search,'no_query_reuse_requested':a.no_query_reuse,'note':'Sequential single trials on shared hardware; not statistical scaling estimates.'}
    provenance['sketch_arguments']={key:value for key,value in vars(a).items() if key.startswith(('sketch','kssd'))}
    (root/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    for spec in a.cases.split(','):
        n,threads,batch=map(int,spec.split(':'));name=f'n{n}_t{threads}_b{batch}'
        command=[str(binary),'-i',str(listing),'-o',str(root/name),'--limit',str(n),'-t',str(threads),'--batch',str(batch)]
        if a.compact_paths:command.append('--compact-paths')
        if a.reference_search:command.append('--reference-search')
        if a.no_query_reuse:command.append('--no-query-reuse')
        if a.sketch!='none':
            command+=['--sketch',a.sketch,'--sketch-k',str(a.sketch_k),'--sketch-bins',str(a.sketch_bins),
                      '--sketch-candidates',str(a.sketch_candidates),'--sketch-postings',str(a.sketch_postings),
                      '--kssd-drlevel',str(a.kssd_drlevel),'--kssd-subk',str(a.kssd_subk)]
        command=legacy_command(command)
        case_provenance={'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),
                         'source_sha256':source_hashes()}
        (root/(name+'.provenance.json')).write_text(json.dumps(case_provenance,indent=2)+'\n')
        (root/(name+'.command.json')).write_text(json.dumps(command,indent=2)+'\n')
        print('START',name,flush=True);start=time.monotonic()
        with (root/(name+'.log')).open('w') as f:
            subprocess.run(['/usr/bin/time','-v',*command],stdout=f,stderr=f,check=True)
        wall=time.monotonic()-start
        with (root/name/'metrics.tsv').open() as f:
            metrics={row['metric']:float(row['value']) for row in csv.DictReader(f,delimiter='\t')}
        for key,expected in [('genomes',n),('threads',threads),('batch_size',batch),('verified',1),('compact_paths',int(a.compact_paths))]:
            if metrics.get(key,0)!=expected:raise ValueError(f'{name}: {key} differs from requested configuration')
        for key,expected in [('reference_search',int(a.reference_search)),('query_reuse',int(not a.no_query_reuse))]:
            if key in metrics and metrics[key]!=expected:raise ValueError(f'{name}: {key} differs from requested configuration')
        if a.sketch!='none' and metrics.get('sketch_backend')!={'bindash':1,'kssd':2}[a.sketch]:
            raise ValueError(f'{name}: sketch backend differs from requested configuration')
        (root/(name+'.completed.json')).write_text(json.dumps({'runner_wall_seconds':wall,'verified':True,'compact_paths':a.compact_paths,
            'reference_search':metrics.get('reference_search'),'query_reuse':metrics.get('query_reuse')},indent=2)+'\n')
        print('DONE',name,round(wall,3),flush=True)

if __name__=='__main__':main()
