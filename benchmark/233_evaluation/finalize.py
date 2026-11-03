import json
import shutil
import subprocess
import sys
import time
from common import ROOT, RESULTS, REPO, RUNS
from run_native import run

if __name__=='__main__':
    while not (RESULTS/'final_tasks_finished.json').exists():time.sleep(30)
    for seed in [42,123,2026]:
        name=f'representatives_sample_medoids_s{seed}'
        folder=RUNS/name;check=folder/'k50.optimizer_check.json'
        valid=check.exists() and json.loads(check.read_text()).get('parallelize') is False
        force=not valid
        if force and (folder/'job.json').exists():
            old=json.loads((folder/'job.json').read_text())
            archive=folder/'attempts'/str(int(old['started']))/'superseded_results'
            archive.mkdir(parents=True,exist_ok=True)
            for path in RESULTS.glob(name+'*'):
                if path.is_file():shutil.move(str(path),str(archive/path.name))
        run(name,[sys.executable,REPO/'benchmark/233_evaluation/representatives.py','sample_medoids',
                  '--seed',seed,'--maximum',200,'--pool',4000],limit=1800,force=force)
    for script in ['common.py','analyze.py','report.py']:
        print('FINALIZE',script,flush=True)
        subprocess.run([sys.executable,REPO/'benchmark/233_evaluation'/script],check=True)
    with (ROOT/'logs/final_tests.log').open('w') as log:
        subprocess.run(['ctest','--test-dir',str(ROOT/'build/greedy'),'--output-on-failure'],stdout=log,stderr=subprocess.STDOUT,check=True)
        subprocess.run([sys.executable,REPO/'benchmark/233_evaluation/test_validation.py'],stdout=log,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,REPO/'benchmark/233_evaluation/verify_artifacts.py'],check=True)
    (RESULTS/'finalization_finished.json').write_text(json.dumps({'finished':time.time()})+'\n')
    print('FINALIZATION_FINISHED',flush=True)
