"""Freeze a core replacement and compare it to the archived PAM3 development baseline.

Construction never sees truth. A failed replacement is retained as an experiment,
not made a new parameter. The optional thread-1 arm tests deterministic output.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import pathlib
import shutil

from external_benchmark import ROOT, dump, environment, legacy_command, measured, sha
from real_graph_compare import require
from search_mechanism_ablation import evaluate_graph, replace_flags


def payload_hash(path):
    h=hashlib.sha256()
    with gzip.open(path,'rb') as f:
        for data in iter(lambda:f.read(1<<20),b''): h.update(data)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    p.add_argument('--hypothesis',required=True)
    p.add_argument('--thread-check',action='store_true')
    p.add_argument('--candidate-flag',action='append',default=[],help='Explicit candidate-only boolean option')
    p.add_argument('--control-experiment',type=pathlib.Path,help='Frozen preceding mechanism for disabled-mode equivalence')
    a=p.parse_args();base=a.baseline.resolve();out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    frozen=out/'frozen';frozen.mkdir();(frozen/'source').mkdir()
    shutil.copy2(ROOT/'build-block-recall/block-graph',frozen/'native')
    for path in (ROOT/'src').glob('block_graph*'):
        if path.is_file(): shutil.copy2(path,frozen/'source'/path.name)
    for path in (ROOT/'tests').glob('block_graph*'):
        if path.is_file(): shutil.copy2(path,frozen/'source'/path.name)
    dataset=base/'dataset'
    flags=json.loads((base/'protocol.json').read_text())['native_flags']
    protocol=dict(created=datetime.datetime.now().astimezone().isoformat(),
        dataset_role='PAM3 development only; not independent validation',
        hypothesis=a.hypothesis,baseline_flags=flags,
        candidate_flags=[*flags,*a.candidate_flag],
        baseline_binary_sha256=sha(base/'frozen/native'),candidate_binary_sha256=sha(frozen/'native'),
        input_sha256=sha(dataset/'input.fa'),truth_sha256=sha(dataset/'truth_coordinates.json.gz'),
        source_sha256={p.name:sha(p) for p in (frozen/'source').iterdir()},
        acceptance='Same sketch, anchors, candidate budgets, length, edit and terminal thresholds',
        stop_rule='One run per arm; 600 seconds/16 GiB; no parameter sweep',
        future='No held-out outcome may be used to tune this candidate. Report negative outcomes.')
    dump(out/'protocol.json',protocol)
    with gzip.open(dataset/'truth_coordinates.json.gz','rt') as f: truth=json.load(f)
    summary={}
    arms=[('baseline',base/'frozen/native',128,flags)]
    if a.control_experiment:arms.append(('control',frozen/'native',128,flags))
    arms.append(('candidate',frozen/'native',128,protocol['candidate_flags']))
    if a.thread_check: arms.append(('candidate_thread1',frozen/'native',1,protocol['candidate_flags']))
    for name,binary,threads,arm_flags in arms:
        arm=out/name;arm.mkdir()
        print(json.dumps(dict(starting=name)),flush=True)
        result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(arm/'graph'),
                         *replace_flags(arm_flags,{'-t':str(threads)})]),
                        arm/'build',environment('native',binary,threads),600,16)
        require(result['status']=='success','construction failed: '+name)
        quality,structure,metrics=evaluate_graph(arm/'graph',dataset,truth,binary,arm)
        summary[name]=dict(**quality,construct_seconds=result['gnu_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20,
            blocks=structure['blocks'],block_n50=structure['block_length_n50'],
            alignments=metrics['alignment_calls'],aligned_bases=metrics['alignment_input_bases'],
            consensus_changed_bases=metrics.get('consensus_changed_bases',0),
            consensus_profile_buffer_bytes=metrics.get('consensus_profile_buffer_bytes',0),
            exact_reconstruction=True)
        dump(out/'summary.json',summary)
        print(json.dumps(dict(arm=name,result=summary[name])),flush=True)
    old=json.loads((base/'native_quality.json').read_text())['totals']
    require(all(summary['baseline'][k]==v for k,v in old.items()),'frozen baseline changed')
    if a.control_experiment:
        expected=a.control_experiment/'candidate/graph'
        for name in ['blocks.fa.gz','intervals.tsv.gz']:
            require(payload_hash(out/'control/graph'/name)==payload_hash(expected/name),
                    'disabled optional mechanism changed preceding graph')
        dump(out/'control_equivalence.json',dict(reference=str(expected.resolve()),
             disabled_graph_identical=True))
    if a.thread_check:
        names=['blocks.fa.gz','intervals.tsv.gz']
        first={n:payload_hash(out/'candidate/graph'/n) for n in names}
        require(first=={n:payload_hash(out/'candidate_thread1/graph'/n) for n in names},
                'thread-dependent output')
        dump(out/'thread_equivalence.json',first)
    with (out/'summary.tsv').open('x') as f:
        w=csv.DictWriter(f,fieldnames=['arm',*summary['baseline']],delimiter='\t')
        w.writeheader()
        for name,result in summary.items():w.writerow(dict(arm=name,**result))


if __name__=='__main__':main()
