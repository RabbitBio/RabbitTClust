"""Wait for a previously launched serial full-workflow queue, then finish validation."""
import argparse
import json
import os
import subprocess
import sys
import time
from run import ROOT,REPO,run

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--wait-pid',type=int,required=True);args=parser.parse_args()
    while True:
        try:os.kill(args.wait_pid,0)
        except ProcessLookupError:break
        time.sleep(10)
    expected=['mst_full_r3','budget_full_k200_a0_r3','strict_full_d005_r3','budget_full_k200_a05_r3']
    for name in expected:
        assert json.loads((ROOT/'runs'/name/'job.json').read_text())['returncode']==0,name
    # The first budget raw run overlapped a small CLI rebuild. Keep it visible,
    # and obtain a third unconfounded repetition for the timing summary.
    run('budget_full_k200_a0_r4','clust-budget',['-K','200'],raw=True)
    commands=[('fastani',['cases.py','run']),('budget_suite',['run.py','budget']),
              ('strict_suite',['run.py','strict']),('ablation',['run.py','ablation']),
              ('audit_balanced',['audit.py','budget','budget_cached_k200_a05_s42']),
              ('audit_k1000',['audit.py','budget','budget_cached_k1000_a0_s42']),
              ('audit_strict003',['audit.py','strict','strict_cached_d003']),
              ('audit_strict008',['audit.py','strict','strict_cached_d008']),
              ('audit_kssd_parents',['audit.py','strict','strict_kssd_parents']),
              ('score_final',['score.py'])]
    for name,args in commands:
        print('PHASE',name,flush=True)
        with (ROOT/'logs'/(name+'.log')).open('w') as output:
            subprocess.run([sys.executable,str(REPO/'benchmark/233_indexed'/args[0]),*args[1:]],
                           cwd=REPO,stdout=output,stderr=subprocess.STDOUT,check=True)
    print('FOLLOWUP_QUEUE_FINISHED',flush=True)

if __name__=='__main__':main()
