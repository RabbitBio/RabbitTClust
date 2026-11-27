"""Fixed batch-semantics check on the development case; no parameter selection."""
import argparse
import datetime
import gzip
import json
import pathlib

from external_benchmark import dump,environment,legacy_command,measured,sha
from real_graph_compare import require
from search_mechanism_ablation import evaluate_graph,replace_flags


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiment',required=True,type=pathlib.Path)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    spec=json.loads((a.experiment/'protocol.json').read_text());base=a.baseline.resolve()
    binaries={'baseline':base/'frozen/native','candidate':a.experiment.resolve()/'frozen/native'}
    for name,binary in binaries.items():require(sha(binary)==spec[name+'_binary_sha256'],'binary changed')
    dump(out/'protocol.json',dict(created=datetime.datetime.now().astimezone().isoformat(),
        batches=[1,4,32],arms=list(binaries),
        meaning='Development-only sensitivity check; no best-batch adoption and no new sequence generation',
        fixed_flags=spec['baseline_flags'],experiment_sha256=sha(a.experiment/'protocol.json')))
    dataset=base/'dataset'
    with gzip.open(dataset/'truth_coordinates.json.gz','rt') as f:truth=json.load(f)
    results={}
    for name,binary in binaries.items():
        for batch in [1,4,32]:
            key=f'{name}_batch{batch}';arm=out/key;arm.mkdir()
            flags=replace_flags(spec.get('candidate_flags',spec['baseline_flags']) if name=='candidate' else spec['baseline_flags'],
                                {'--batch':str(batch)})
            result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(arm/'graph'),*flags]),
                            arm/'build',environment('native',binary,128),600,16)
            require(result['status']=='success','batch construction failed')
            quality,structure,metrics=evaluate_graph(arm/'graph',dataset,truth,binary,arm)
            results[key]=dict(**quality,construct_seconds=result['gnu_wall_seconds'],
                peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20,
                blocks=structure['blocks'],representatives=metrics['representatives'],
                exact_reconstruction=True)
            dump(out/'summary.json',results);print(key,json.dumps(results[key]),flush=True)


if __name__=='__main__':main()
