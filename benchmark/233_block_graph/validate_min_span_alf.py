"""One untouched public case: fixed native baseline/min-span versus PanGraph.

No outcome-driven parameter changes, no automatic next case, no new simulations.
"""
import argparse
import datetime
import json
import pathlib
import subprocess
import sys

from external_benchmark import dump,sha
from public_alf_compare import freeze,prepare,run
from real_graph_compare import require

HERE=pathlib.Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    p.add_argument('--case',required=True,type=int)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    require(a.case>3,'PAM3 is development, not untouched validation')
    require(sha(a.archive)=='7379021afeb90ef49079777d6b9c63005ddc2e615bef1458b4e6b6c09f4f31c2','archive changed')
    spec=HERE/'min_span_alf_arms.json'
    plan=dict(created=datetime.datetime.now().astimezone().isoformat(),published_case='PAM'+str(a.case),
        role='Previously unscored public case for the fixed min-span option; do not tune after observing it',
        native_arms=json.loads(spec.read_text()),native_arm_spec_sha256=sha(spec),
        comparison='PanGraph 1.4.0 default and native original/min-span on identical FASTA records; full truth-column position pairs',
        constraints='No change to sketch bins, candidates, anchors, similarity, terminal window, batch or graph merging; only existing min-span partition flag',
        after_validation='Report both native arms even if one regresses. No automatic adoption, next scenario, density tuning or threshold changes.',
        provenance='Same published archive but different scenario; this is a held-out case, not an independent simulator or sufficient evidence of general robustness')
    dump(out/'holdout_plan.json',plan)
    (out/'download').mkdir();(out/'download/bacteria_sim.tar.gz').symlink_to(a.archive.resolve())
    freeze(out,a.case);prepare(out);run(out)
    result=subprocess.run([sys.executable,str(HERE/'search_mechanism_ablation.py'),'--baseline',str(out),
        '--output',str(out/'native_min_span'),'--arms-file',str(spec)])
    require(result.returncode==0,'fixed native arm evaluation failed')
    report=json.loads((out/'comparison.json').read_text())['public_truth_comparison']
    native=json.loads((out/'native_min_span/summary.json').read_text())
    dump(out/'three_way_comparison.json',dict(case='PAM'+str(a.case),original_native=native['baseline'],
        min_span_native=native['min_span_tiles'],pangraph=report['pangraph'],
        plan_sha256=sha(out/'holdout_plan.json'),default_changed=False,
        note='Native timing in native_min_span uses the paired rerun; PanGraph is not rerun. All are single timing measurements.'))
    print('Complete: '+str(out/'three_way_comparison.json'),flush=True)


if __name__=='__main__':main()
