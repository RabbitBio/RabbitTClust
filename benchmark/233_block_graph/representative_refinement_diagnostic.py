"""One graph-independent representative recheck; report potential, not a built graph.

Only representative DNA is used in discovery. This is a bounded diagnostic of
whether newly created representatives missed each other in the initial batch.
Compose coordinate maps offline, preserving old columns omitted as insertions
in the recheck. No graph/path file is changed and truth is only used for scoring.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import pathlib

from external_benchmark import dump,environment,fasta,legacy_command,measured,sha
from real_graph_compare import check_mapping,expected_records,native,require,compare
from public_alf_compare import score_maps
from search_mechanism_ablation import replace_flags


def compose(original, refined, lengths):
    result={name:{} for name in original}
    transforms={}
    for parent,length in lengths.items():
        spans=[]
        for new,runs in refined['p'+parent].items():
            for lo,hi,sign,offset in runs:
                begin,end=(lo+offset,hi+offset) if sign==1 else (offset-hi+1,offset-lo+1)
                spans.append((begin,end,'new:'+new,sign,offset))
        spans.sort()
        cursor=0;complete=[]
        for begin,end,new,sign,offset in spans:
            require(begin>=cursor,'noninjective source representation')
            if cursor<begin:complete.append((cursor,begin,'old:'+parent,1,0))
            complete.append((begin,end,new,sign,offset));cursor=end
        if cursor<length:complete.append((cursor,length,'old:'+parent,1,0))
        transforms[parent]=complete
    for name,parents in original.items():
        for parent,runs in parents.items():
            for lo,hi,sign,offset in runs:
                for begin,end,new,step,shift in transforms[parent]:
                    a,b=max(lo,begin),min(hi,end)
                    if a>=b:continue
                    # old = step*new+shift; original = sign*old+offset.
                    left,right=(a-shift,b-shift) if step==1 else (shift-b+1,shift-a+1)
                    result[name].setdefault(new,[]).append([left,right,sign*step,sign*shift+offset])
        for runs in result[name].values():runs.sort()
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiment',required=True,type=pathlib.Path)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    experiment=a.experiment.resolve();base=a.baseline.resolve()
    binary=experiment/'frozen/native';spec=json.loads((experiment/'protocol.json').read_text())
    require(sha(binary)==spec['candidate_binary_sha256'],'frozen binary changed')
    parents={}
    for header,sequence in fasta(experiment/'candidate/graph/blocks.fa.gz'):
        _,parent,bounds=header.split();parent=parent.split('=')[1]
        lo,hi=map(int,bounds.split('=')[1].split(':'))
        require(lo==len(parents.get(parent,'')) and hi-lo==len(sequence),'invalid parent slices')
        parents[parent]=parents.get(parent,'')+sequence
    lengths={key:len(seq) for key,seq in parents.items()}
    dataset=out/'dataset';dataset.mkdir()
    with (dataset/'input.fa').open('x') as f,(dataset/'contigs.tsv').open('x') as meta:
        w=csv.DictWriter(meta,fieldnames=['name','length','sha256'],delimiter='\t');w.writeheader()
        for parent,seq in parents.items():
            name='p'+parent;f.write('>'+name+'\n'+seq+'\n')
            w.writerow(dict(name=name,length=len(seq),sha256=hashlib.sha256(seq.encode()).hexdigest()))
    (dataset/'input.list').write_text(str(dataset/'input.fa')+'\n')
    flags=replace_flags(spec['baseline_flags'],{'--batch':str(len(parents))})
    dump(out/'protocol.json',dict(created=datetime.datetime.now().astimezone().isoformat(),
        hypothesis='One recheck of representative DNA after initial construction; no new retrieval or acceptance heuristic',
        role='PAM3 development diagnostic only; coordinate potential, NOT a completed/refined graph',
        discovery_inputs='Frozen graph representative strings only, no truth or original homology annotations',
        batch_semantics='All representative records in one immutable snapshot; not a new genome-batch setting',
        binary_sha256=sha(binary),input_sha256=sha(dataset/'input.fa'),flags=flags,
        parent_count=len(parents),parent_bases=sum(lengths.values()),
        conservation='Unencoded insertions get private old-parent columns; all original coordinate relations must be retained'))
    result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(out/'graph'),*flags]),
                    out/'build',environment('native',binary,128),600,16)
    require(result['status']=='success','representative recheck failed')
    refined,structure=native(out/'graph',expected_records(dataset))
    with gzip.open(experiment/'candidate/coordinates.json.gz','rt') as f: original=json.load(f)
    composed=compose(original,refined,lengths)
    expected=expected_records(base/'dataset')
    for name,groups in composed.items():check_mapping(groups,expected[name][0])
    with gzip.open(base/'dataset/truth_coordinates.json.gz','rt') as f:truth=json.load(f)
    quality=score_maps(truth,composed)
    names=sorted(original);pairs=[(x,y) for i,x in enumerate(names) for y in names[i+1:]]
    conservation=compare(original,composed,pairs)
    require(conservation['totals']['pangraph_only']==0,'recheck lost original graph relations')
    with gzip.open(out/'coordinates.json.gz','wt',compresslevel=1) as f:json.dump(composed,f,separators=(',',':'))
    dump(out/'quality.json',quality);dump(out/'conservation.json',conservation)
    dump(out/'summary.json',dict(**quality['totals'],recheck_seconds=result['gnu_wall_seconds'],
        original_relations_preserved=True,graph_materialized=False,structure=structure))
    print(json.dumps(quality['totals']),flush=True)


if __name__=='__main__':main()
