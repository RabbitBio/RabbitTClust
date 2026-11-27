"""Freeze and evaluate one opt-in flank extension mechanism; no parameter sweep."""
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
    p.add_argument('--implementation',required=True,type=pathlib.Path,
                   help='Archived frozen experiment directory containing native and source; failed extension is no longer in production')
    a=p.parse_args();base=a.baseline.resolve();out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    frozen=out/'frozen';frozen.mkdir()
    shutil.copy2(a.implementation/'native',frozen/'native')
    shutil.copytree(a.implementation/'source',frozen/'source')
    flags=json.loads((base/'protocol.json').read_text())['native_flags']
    dataset=base/'dataset';binary=frozen/'native'
    protocol=dict(created=datetime.datetime.now().astimezone().isoformat(),
        dataset_role='PAM3 development/diagnostic; no claim of independent validation',
        binary_sha256=sha(binary),input_sha256=sha(dataset/'input.fa'),baseline_flags=flags,
        arms=['disabled','progressive_extension','progressive_extension_thread1'],
        mechanism='After failed joint extension and successful verified core alignment, try each flank with bounded midpoint retries; re-align and terminal-check the combined proposal; never concatenate unverified homology',
        limitations='Equal endpoint increments retain the core diagonal. Bounded retries are heuristic because acceptance can be nonmonotone.',
        no_tuning='One mechanism, no new numerical parameters, no changed acceptance thresholds; no truth in construction',
        future_rule='Do not enable by default from this case. Any quality regression must be reported. Freeze this binary before untouched public/real validation.',
        source_sha256={str(p.relative_to(frozen/'source')):sha(p) for p in (frozen/'source').rglob('*') if p.is_file()})
    dump(out/'protocol.json',protocol)
    with gzip.open(dataset/'truth_coordinates.json.gz','rt') as f: truth=json.load(f)
    summary={}
    for name in protocol['arms']:
        arm=out/name;arm.mkdir()
        args=flags if name=='disabled' else [*flags,'--progressive-extension']
        threads=1 if name.endswith('thread1') else 128
        args=replace_flags(args,{'-t':str(threads)})
        print(json.dumps(dict(starting=name)),flush=True)
        result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(arm/'graph'),*args]),
                        arm/'build',environment('native',binary,threads),600,16)
        require(result['status']=='success','construction failed '+name)
        quality,structure,metrics=evaluate_graph(arm/'graph',dataset,truth,binary,arm)
        summary[name]=dict(**quality,construct_seconds=result['gnu_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20,
            blocks=structure['blocks'],block_n50=structure['block_length_n50'],
            alignments=metrics['alignment_calls'],extension_retries=metrics['extension_retries'],
            extension_improved_candidates=metrics['extension_improved_candidates'],
            extension_added_candidate_bases=metrics['extension_added_candidate_bases'],exact_reconstruction=True)
        dump(out/'summary.json',summary)
        print(json.dumps(dict(arm=name,result=summary[name])),flush=True)
    names=['blocks.fa.gz','intervals.tsv.gz']
    compatibility={n:payload_hash(base/'native_graph'/n) for n in names}
    require(compatibility=={n:payload_hash(out/'disabled/graph'/n) for n in names},'disabled behavior changed')
    enabled={n:payload_hash(out/'progressive_extension/graph'/n) for n in names}
    require(enabled=={n:payload_hash(out/'progressive_extension_thread1/graph'/n) for n in names},'thread-dependent graph')
    dump(out/'equivalence.json',dict(disabled_matches_frozen_baseline=compatibility,threads_1_128_identical=enabled))
    with (out/'summary.tsv').open('x') as f:
        w=csv.DictWriter(f,fieldnames=['arm',*next(iter(summary.values()))],delimiter='\t')
        w.writeheader()
        for name,r in summary.items():w.writerow(dict(arm=name,**r))


if __name__=='__main__':main()
