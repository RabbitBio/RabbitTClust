import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import time

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO.parent / 'experiments/RabbitTClust_233_20261102'
BUILD = ROOT / 'build'
LIST = ROOT / 'data/genomes.absolute.list'

def run(name, command, limit=1800, force=False):
    folder = ROOT / 'runs' / name
    folder.mkdir(parents=True, exist_ok=True)
    record = folder / 'job.json'
    if record.exists() and json.loads(record.read_text()).get('returncode') == 0 and not force:
        print('SKIP', name, flush=True)
        return
    if record.exists():
        old=json.loads(record.read_text())
        archive=folder/'attempts'/str(int(old.get('started',time.time())))
        archive.mkdir(parents=True,exist_ok=True)
        for filename in ['job.json','console.log','time.txt']:
            if (folder/filename).exists():
                shutil.copy2(folder/filename,archive/filename)
    env = dict(os.environ, OMP_NUM_THREADS='64', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    invocation = ['/usr/bin/time', '-v', '-o', str(folder / 'time.txt'),
                  'timeout', '--signal=TERM', '--kill-after=20s', str(limit)] + [str(x) for x in command]
    started = time.time()
    data = {'name': name, 'command': [str(x) for x in command], 'cwd': str(folder),
            'started': started, 'timeout_seconds': limit, 'memory_limit_GiB': 192}
    record.write_text(json.dumps(data, indent=2))
    def limits():
        resource.setrlimit(resource.RLIMIT_AS, (192 * 1024**3, 192 * 1024**3))
    with (folder / 'console.log').open('w') as log:
        process = subprocess.Popen(invocation, cwd=folder, env=env, stdout=log,
                                   stderr=subprocess.STDOUT, preexec_fn=limits)
        data['pid']=process.pid
        record.write_text(json.dumps(data,indent=2))
        print('START', name, process.pid, flush=True)
        while process.poll() is None:
            try:
                process.wait(timeout=30)
            except subprocess.TimeoutExpired:
                print('RUNNING', name, round(time.time()-started), 'seconds', flush=True)
    data.update(returncode=process.returncode, elapsed_seconds=time.time()-started)
    record.write_text(json.dumps(data, indent=2))
    print('FINISH', name, process.returncode, round(data['elapsed_seconds'], 2), flush=True)

if __name__ == '__main__':
    common = ['-l','-i',LIST,'-k','20','-t','64','-m','10000']
    run('native_containment_d020', [BUILD/'greedy/clust-containment', *common,
        '-o','clusters','-d','0.02','--scaled','10000', '--save-sketch',ROOT/'data/full.fmh'])
    run('candidate_graph', [BUILD/'greedy/clust-containment','--load-sketch',ROOT/'data/full.fmh',
        '-o','clusters','-d','0.08','-t','64','--max-candidates','512',
        '--max-neighbors','128','--write-edges','-e'])
    for algorithm in ['bindash','fastkmv','minhash','kssd']:
        run('native_greedy_'+algorithm,[BUILD/'greedy/clust-greedy',*common,
            '--sketch',algorithm,'-s','1000','-d','0.05','-o','clusters','-e'])
    run('native_mst_kssd',[BUILD/'mst/clust-mst',*common,
        '--sketch','kssd','-d','0.05','-o','clusters'])
    run('native_dbscan_kssd',[BUILD/'dbscan/clust-dbscan',*common,
        '--sketch','kssd','--eps','0.05','--minpts','5','-o','clusters','-e'])
    print('NATIVE_QUEUE_FINISHED', flush=True)
