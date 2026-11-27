"""Fixed real100 external check; reuse completed PanGraph, never call it truth."""
import argparse
import datetime
import json
import pathlib
import subprocess
import sys

from external_benchmark import dump,environment,legacy_command,measured,sha
from real_graph_compare import require
from core_mechanism_compare import payload_hash

HERE=pathlib.Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiment',required=True,type=pathlib.Path)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--dataset',required=True,type=pathlib.Path)
    p.add_argument('--input-list',required=True,type=pathlib.Path)
    p.add_argument('--old-native-graph',required=True,type=pathlib.Path)
    p.add_argument('--pangraph-analysis',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    spec=json.loads((a.experiment/'protocol.json').read_text())
    candidate=a.experiment.resolve()/'frozen/native';baseline=a.baseline.resolve()/'frozen/native'
    require(sha(candidate)==spec['candidate_binary_sha256'],'candidate binary changed')
    require(sha(baseline)==spec['baseline_binary_sha256'],'baseline binary changed')
    dump(out/'protocol.json',dict(created=datetime.datetime.now().astimezone().isoformat(),
        experiment_protocol_sha256=sha(a.experiment/'protocol.json'),flags=spec['baseline_flags'],
        input_list_sha256=sha(a.input_list),dataset_contigs_sha256=sha(a.dataset/'contigs.tsv'),
        interpretation='Fixed real100 development set; all 4950 record pairs; PanGraph agreement, NOT truth accuracy',
        no_new_tuning=True,timing='One paired run, sequential; independent extraction/comparison not construction time'))
    summary={}
    for name,binary in [('baseline',baseline),('candidate',candidate)]:
        arm=out/name;arm.mkdir()
        flags=spec.get('candidate_flags',spec['baseline_flags']) if name=='candidate' else spec['baseline_flags']
        result=measured(legacy_command([str(binary),'-i',str(a.input_list.resolve()),'-o',str(arm/'graph'),
                        *flags]),arm/'build',environment('native',binary,128),600,32)
        require(result['status']=='success','real construction failed: '+name)
        summary[name]=dict(construct_seconds=result['gnu_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20)
        dump(out/'performance.json',summary)
        print(json.dumps(dict(arm=name,**summary[name])),flush=True)
    files=['blocks.fa.gz','intervals.tsv.gz']
    hashes={n:payload_hash(out/'baseline/graph'/n) for n in files}
    require(hashes=={n:payload_hash(a.old_native_graph/n) for n in files},'real baseline payload changed')
    dump(out/'baseline_equivalence.json',hashes)
    audit=measured([sys.executable,str(HERE/'audit.py'),str(out/'candidate/graph'),'--genomes','100'],
                   out/'independent_reconstruction',environment('external',candidate,128),600,32)
    require(audit['status']=='success','independent real reconstruction failed')
    commands=[
        [sys.executable,str(HERE/'real_graph_compare.py'),'extract','--tool','native',
         '--graph',str(out/'candidate/graph'),'--dataset',str(a.dataset.resolve()),
         '--output',str(out/'candidate_analysis')],
        [sys.executable,str(HERE/'real_graph_all_pairs.py'),'--reference',str(a.pangraph_analysis.resolve()),
         '--candidates',str(out/'candidate_analysis'),'--output',str(out/'agreement')]]
    for command in commands:
        subprocess.run(command,check=True)
    dump(out/'completion.json',dict(performance=summary,
        agreement=json.loads((out/'agreement/summary.json').read_text()),
        structure=json.loads((out/'candidate_analysis/structure.json').read_text()),
        reconstruction='all 100 real input sequences independently reconstructed by audit.py'))


if __name__=='__main__':main()
