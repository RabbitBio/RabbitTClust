"""One predeclared untouched public case for a frozen core and optional consensus.

No sweep, no new simulation, no feedback from this case into parameter choice.
Compare original frozen native, current core, optional consensus, and PanGraph.
"""
import argparse
import datetime
import gzip
import json
import pathlib
import shutil

from external_benchmark import dump,environment,legacy_command,measured,sha
from public_alf_compare import freeze,prepare,run
from real_graph_compare import require
from search_mechanism_ablation import evaluate_graph


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',required=True,type=pathlib.Path)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--case',required=True,type=int)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    require(a.case>6,'PAM3 development and PAM6 previously observed; select an untouched case')
    require(sha(a.archive)=='7379021afeb90ef49079777d6b9c63005ddc2e615bef1458b4e6b6c09f4f31c2','archive changed')
    freeze(out,a.case)
    shutil.copy2(a.baseline/'frozen/native',out/'frozen/original_native')
    spec=json.loads((out/'protocol.json').read_text());flags=spec['native_flags']
    plan=dict(created=datetime.datetime.now().astimezone().isoformat(),case='PAM'+str(a.case),
        role='Previously unscored complete public case; same published simulator family, not an independent simulator',
        arms={'original':flags,'core':flags,'consensus':[*flags,'--representative-consensus'],
              'pangraph':spec['pangraph_flags']},
        original_binary_sha256=sha(out/'frozen/original_native'),
        current_binary_sha256=sha(out/'frozen/native'),
        constraints='No thresholds, anchors, Sketch settings, tiling, input order or batch changes. Consensus remains optional.',
        stop='Evaluate this one case once. Report failures or regressions. No parameter update from these outcomes.',
        reconstruction='Independently reconstruct every original sequence; score full truth-position pairs including substitutions and short/repeated regions')
    dump(out/'holdout_plan.json',plan)
    (out/'download').mkdir();(out/'download/bacteria_sim.tar.gz').symlink_to(a.archive.resolve())
    prepare(out);run(out)
    comparison=json.loads((out/'comparison.json').read_text())['public_truth_comparison']
    results={'core':comparison['native'],'pangraph':comparison['pangraph']}
    dataset=out/'dataset'
    with gzip.open(dataset/'truth_coordinates.json.gz','rt') as f:truth=json.load(f)
    for name,binary in [('original',out/'frozen/original_native'),('consensus',out/'frozen/native')]:
        arm=out/name;arm.mkdir()
        result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(arm/'graph'),*plan['arms'][name]]),
                        arm/'build',environment('native',binary,128),600,32)
        require(result['status']=='success','held-out construction failed: '+name)
        quality,structure,metrics=evaluate_graph(arm/'graph',dataset,truth,binary,arm)
        results[name]=dict(**quality,construct_seconds=result['gnu_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20,
            blocks=structure['blocks'],block_n50=structure['block_length_n50'],exact_reconstruction=True,
            consensus_changed_bases=metrics.get('consensus_changed_bases',0))
        dump(out/'four_way_comparison.json',dict(case=plan['case'],results=results,
            holdout_plan_sha256=sha(out/'holdout_plan.json'),default_consensus=False))
        print(name,json.dumps(results[name]),flush=True)


if __name__=='__main__':main()
