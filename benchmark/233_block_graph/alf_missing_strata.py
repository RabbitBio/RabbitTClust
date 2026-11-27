"""Read-only, complete-coordinate ALF error strata; not causal stage attribution.

Uses the same validated MAF and independently visits its columns. Annotation
block lengths are not maximal homologous lengths. MAF-path edit fractions are
not necessarily minimum edit distances. Neither is an algorithm oracle.
"""
import argparse
from array import array
from collections import Counter, defaultdict
import csv
import gzip
import itertools
import json
import pathlib
import time

from audit_alf_pair_counts import dense
from external_benchmark import dump, fasta, sha
from real_graph_compare import require


def maf_blocks(path):
    block=[]
    with open(path) as f:
        for line in f:
            fields=line.split()
            if not fields or fields[0].startswith('#'): continue
            if fields[0]=='a':
                if block: yield block
                block=[]
            elif fields[0]=='s': block.append(fields[1:])
    if block: yield block


def parent_labels(path):
    with gzip.open(path,'rt') as f: mapping=json.load(f)
    lengths={}
    for m in mapping.values():
        for parent,runs in m.items():
            lengths[parent]=max(lengths.get(parent,0),max(r[1] for r in runs))
    result=array('i')
    for i,key in enumerate(sorted(lengths)):
        result.extend(array('i',[i])*lengths[key])
    return result


def add(counter,other):
    counter.update(other)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();base=a.baseline.resolve();out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    dataset=base/'dataset';meta=json.loads((dataset/'dataset.json').read_text())
    maf=pathlib.Path(meta['truth_maf'])
    require(sha(maf)==meta['truth_maf_sha256'],'MAF changed')
    seqs=dict(fasta(dataset/'input.fa'));aliases=json.loads((dataset/'aliases.json').read_text())
    coords=base/'native_coordinates.json.gz'
    predicted=dense(coords,seqs);parents=parent_labels(coords)
    totals=Counter();by_length=defaultdict(Counter);by_identity=defaultdict(Counter);joint=defaultdict(Counter)
    blocks=0
    for block in maf_blocks(maf):
        records=[]
        for source,start_at,size,strand,length,text in block:
            name=aliases[source];start_at,size,length=map(int,(start_at,size,length));text=text.upper()
            require(length==len(seqs[name]),'source length differs')
            values=array('i');pos=start_at if strand=='+' else length-start_at-1
            direction=1 if strand=='+' else -1
            for basechar in text:
                if basechar=='-': values.append(-2)
                else: values.append(predicted[name][pos]);pos+=direction
            records.append((name,size,text,values))
        for first,second in itertools.combinations(records,2):
            n1,l1,s1,v1=first;n2,l2,s2,v2=second
            if n1==n2: continue
            require(len(s1)==len(s2),'MAF width differs')
            count=Counter();errors=0
            for c1,c2,x,y in zip(s1,s2,v1,v2):
                errors += c1!=c2
                if x==-2 or y==-2: continue
                count['truth_pairs']+=1
                if x>=0 and x==y:
                    count['correct_pairs']+=1
                elif x<0 or y<0:
                    count['both_endpoints_unencoded' if x<0 and y<0 else 'one_endpoint_unencoded']+=1
                elif parents[x]==parents[y]:
                    count['same_representative_different_column']+=1
                else:
                    count['different_representatives']+=1
            span=min(l1,l2)
            length_bin='<128' if span<128 else '128-511' if span<512 else '512-2047' if span<2048 else '>=2048'
            identity=1-errors/max(l1,l2)
            identity_bin='<95%' if identity<.95 else '95-97%' if identity<.97 else '97-99%' if identity<.99 else '>=99%'
            add(totals,count);add(by_length[length_bin],count);add(by_identity[identity_bin],count)
            add(joint[(length_bin,identity_bin)],count)
        blocks+=1
        if blocks%300==0: print(json.dumps(dict(maf_blocks=blocks,truth_pairs=totals['truth_pairs'])),flush=True)
    expected=json.loads((base/'native_quality.json').read_text())['totals']
    require(all(totals[k]==expected[k] for k in ('truth_pairs','correct_pairs')),
            'independent MAF-column totals differ from interval evaluator')
    fields=['truth_pairs','correct_pairs','one_endpoint_unencoded','both_endpoints_unencoded',
            'same_representative_different_column','different_representatives']
    def report(c):
        r={k:c[k] for k in fields};r['missed_pairs']=r['truth_pairs']-r['correct_pairs']
        require(r['missed_pairs']==sum(r[k] for k in fields[2:]),'missing categories do not partition')
        r['recall']=r['correct_pairs']/r['truth_pairs'] if r['truth_pairs'] else None
        return r
    result=dict(totals=report(totals),by_annotated_block_min_span={k:report(v) for k,v in by_length.items()},
        by_annotated_pair_edit_identity={k:report(v) for k,v in by_identity.items()},
        caveats=__doc__,missing_category_meaning={
            'unencoded':'At least one original base is an insertion relative to its stored representative; there is no predicted homology column for that base.',
            'same_representative_different_column':'Both positions map to the same canonical representative but different columns; alignment or projection differs from truth.',
            'different_representatives':'Both have encoded columns, in distinct representatives. This describes final graph separation, NOT proof of why search/merging missed it.'},
        maf_blocks=blocks,elapsed_seconds=time.monotonic()-start,
        maf_sha256=sha(maf),coordinates_sha256=sha(coords),script_sha256=sha(__file__))
    dump(out/'strata.json',result)
    with (out/'strata.tsv').open('x') as f:
        writer=csv.DictWriter(f,fieldnames=['annotated_min_span','annotated_edit_identity',*report(Counter())],delimiter='\t')
        writer.writeheader()
        for (length,identity),counter in sorted(joint.items()):
            writer.writerow(dict(annotated_min_span=length,annotated_edit_identity=identity,**report(counter)))
    print(json.dumps(result),flush=True)


if __name__=='__main__':main()
