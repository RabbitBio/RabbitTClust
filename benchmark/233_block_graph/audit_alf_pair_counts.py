"""Independent dense-column histogram check of the interval-based ALF scores.

No interval intersections or pairwise graph joins: count pairs in equivalence
classes, subtract within-record pairs, and use joint (prediction,truth) classes
for true positives. Includes substitutions; never filters by base identity.
"""
import argparse
from array import array
from collections import Counter
import gzip
import json
import pathlib
import time

from external_benchmark import dump, fasta, sha


def dense(path, sequences):
    with gzip.open(path,'rt') as f:maps=json.load(f)
    assert set(maps)==set(sequences)
    lengths={}
    for mapping in maps.values():
        for block,runs in mapping.items():
            lengths[block]=max(lengths.get(block,0),max(r[1] for r in runs))
    starts={};end=0
    for block in sorted(lengths):
        starts[block]=end;end+=lengths[block]
    assert end<2**31
    result={}
    for name,seq in sequences.items():
        values=array('i',[-1])*len(seq)
        for block,runs in maps[name].items():
            shift=starts[block]
            for lo,hi,sign,off in runs:
                if sign==1:
                    a,b=lo+off,hi+off;labels=range(shift+lo,shift+hi)
                else:
                    a,b=off-hi+1,off-lo+1;labels=range(shift+hi-1,shift+lo-1,-1)
                assert 0<=a<b<=len(seq) and all(x==-1 for x in values[a:b])
                values[a:b]=array('i',labels)
        result[name]=values
    return result


def choose_pairs(counts):
    return sum(n*(n-1)//2 for n in counts.values())


def counts(labels, truth=None):
    total=Counter();within=0
    for name,values in labels.items():
        keys=(x for x in values if x>=0) if truth is None else (
            (x,t) for x,t in zip(values,truth[name]) if x>=0 and t>=0)
        local=Counter(keys)
        within+=choose_pairs(local)
        total.update(local)
    return choose_pairs(total)-within


def main():
    p=argparse.ArgumentParser();p.add_argument('experiment',type=pathlib.Path)
    p.add_argument('--extra-arm',action='append',type=pathlib.Path,default=[],
                   help='Additional evaluated native arm with coordinates.json.gz and quality.json')
    p.add_argument('--output',type=pathlib.Path,help='New audit report path; preserve prior audit results')
    a=p.parse_args()
    out=a.experiment;start=time.monotonic()
    report=a.output or out/'independent_pair_count_audit.json'
    assert not report.exists(),'refuse to overwrite prior audit'
    seqs=dict(fasta(out/'dataset/input.fa'))
    truth=dense(out/'dataset/truth_coordinates.json.gz',seqs)
    assert all(all(x>=0 for x in row) for row in truth.values()),'this audit requires complete truth'
    nt=counts(truth);results={}
    arms=[(tool,out/(tool+'_coordinates.json.gz'),out/(tool+'_quality.json')) for tool in ['native','pangraph']]
    arms += [(folder.name,folder/'coordinates.json.gz',folder/'quality.json') for folder in a.extra_arm]
    assert len({name for name,_,_ in arms})==len(arms),'duplicate arm name'
    for tool,coordinates,quality in arms:
        predicted=dense(coordinates,seqs)
        np=counts(predicted);tp=counts(predicted,truth)
        got=dict(truth_pairs=nt,predicted_pairs=np,correct_pairs=tp)
        expected=json.loads(quality.read_text())['totals']
        assert all(expected[k]==v for k,v in got.items()),(tool,got,expected)
        results[tool]=got
        print(tool,json.dumps(got),flush=True)
    dump(report,dict(passed=True,results=results,
        method='dense original-position column labels; global class choose-two minus within-record choose-two; joint prediction/truth classes for correct pairs',
        elapsed_seconds=time.monotonic()-start,script_sha256=sha(__file__)))


if __name__=='__main__':main()
