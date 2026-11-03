import json
import time
from common import ROOT,REPO,consolidate
from run_native import run

python=ROOT/'venv/bin/python'
scripts=REPO/'benchmark/233_evaluation'

if __name__=='__main__':
    # The graph controller writes its marker only after all measured jobs end.
    while not (ROOT/'reports/graph_queue_finished.json').exists():
        print('WAIT graph queue',flush=True);time.sleep(30)
    run('graph_recall_audit',[python,scripts/'audit_graph.py'],limit=900)
    for seed in [42,123,2026]:
        maximum=1000 if seed==42 else 200
        for method in ['farthest','random','sample_medoids']:
            maximum_method=min(maximum,200) if method=='sample_medoids' else maximum
            run(f'representatives_{method}_s{seed}',[python,scripts/'representatives.py',method,
                '--seed',seed,'--maximum',maximum_method,'--pool','4000'],limit=1800)
    run('local_complete',[python,scripts/'local_complete.py'],limit=1800)
    for panel in ['random','balanced']:
        run('subset_'+panel,[python,scripts/'subsets.py',panel],limit=1800)
    consolidate()
    (ROOT/'reports/extended_queue_finished.json').write_text(json.dumps({'finished':time.time()})+'\n')
    print('EXTENDED_QUEUE_FINISHED',flush=True)
