import json
import subprocess
import time
from common import ROOT,REPO
from run_native import run

if __name__=='__main__':
    final=ROOT/'runs/native_dbscan_kssd/job.json'
    while not final.exists() or 'returncode' not in json.loads(final.read_text()):
        print('WAIT native queue',flush=True)
        time.sleep(30)
    paths=list((ROOT/'runs/native_mst_kssd').glob('*/edge.mst'))
    if len(paths)!=1:
        raise RuntimeError(f'Expected one saved MST, found {paths}')
    cache=paths[0].parent
    for threshold in [.02,.03,.08]:
        suffix=f'd{round(threshold*1000):03d}'
        run('native_mst_kssd_'+suffix,[ROOT/'build/mst/clust-mst',
            '--sketch','kssd','--premsted',cache,'-d',threshold,'-t','64','-o','clusters','-e'])
        run('native_greedy_kssd_'+suffix,[ROOT/'build/greedy/clust-greedy',
            '--sketch','kssd','--presketched',cache,'-d',threshold,'-t','64','-o','clusters','-e'])
    subprocess.run([str(ROOT/'venv/bin/python'),str(REPO/'benchmark/233_evaluation/common.py')],check=True)
    subprocess.run([str(ROOT/'venv/bin/python'),'-u',str(REPO/'benchmark/233_evaluation/run_graph.py')],check=True)
    print('FOLLOWUP_GRAPH_QUEUE_FINISHED',flush=True)
