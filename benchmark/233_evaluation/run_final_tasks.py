"""Finish predeclared sensitivity checks after the main serial queue."""
import json
import time
import numpy as np
from common import ROOT, DATA, RESULTS, REPO, manifest, consolidate
from run_native import run
from run_graph import case

if __name__=='__main__':
    while not (RESULTS/'extended_queue_finished.json').exists():
        print('WAIT extended queue',flush=True);time.sleep(30)
    # Only calibration labels of seed 42 choose graph settings.
    for kind in ['leiden','louvain']:
        choices=[]
        for path in RESULTS.glob(f'graph_{kind}_*_s42.metrics.json'):
            choices.extend(r for r in json.loads(path.read_text()) if r['scope']=='calibration' and r['level']=='species')
        if choices:
            best=sorted(choices,key=lambda r:(-r['pair_f1'],r['method']))[0]
            (RESULTS/f'{kind}_seed_repeat_selection.json').write_text(json.dumps(best,indent=2)+'\n')
            for seed in [123,2026]:case(kind,d=best['graph_distance'],res=best['resolution'],seed=seed)
    # A small fixed input isolates thread overhead; larger subsets measure input scaling.
    frame=manifest();rng=np.random.default_rng(20261104)
    order=rng.permutation(len(frame))
    for size in [2000,10000,50000,100000]:
        path=DATA/f'scaling_{size}.list'
        path.write_text(''.join(frame.path.iloc[np.sort(order[:size])]+'\n'))
        for threads in ([1,8,32,64] if size==2000 else [64]):
            name=f'scaling_kssd_n{size}_t{threads}'
            run(name,[ROOT/'build/greedy/clust-greedy','-l','-i',path,'-k','20',
                      '--sketch','kssd','-d','.05','-m','10000','-t',threads,'-o','clusters','-e'],limit=900)
    consolidate()
    (RESULTS/'final_tasks_finished.json').write_text(json.dumps({'finished':time.time()})+'\n')
    print('FINAL_TASKS_FINISHED',flush=True)
