"""Historical substitution-consensus control, never used by production search.

Replay accepted within-batch observations in commit order. At each rejection,
freeze a column majority from PREVIOUS accepted members (ties keep the actual
representative), and ask the unchanged direct verifier to align against it.
No truth, future members, changed threshold or graph write enters this control.
"""
import argparse
import array
import collections
import csv
import json
import pathlib
import re

from core_mechanism_compare import payload_hash
from external_benchmark import ROOT,dump,environment,fasta,legacy_command,measured,rc,sha
from real_graph_compare import require

HERE=pathlib.Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiment',required=True,type=pathlib.Path)
    p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    spec=json.loads((a.experiment/'protocol.json').read_text())
    binary=a.experiment.resolve()/'frozen/native';dataset=a.baseline.resolve()/'dataset'
    require(sha(binary)==spec['candidate_binary_sha256'],'frozen binary changed')
    dna=[seq for _,seq in fasta(dataset/'input.fa')]
    flags=[*spec['baseline_flags'],'--trace-contigs',','.join(map(str,range(len(dna))))]
    dump(out/'protocol.json',dict(experiment_sha256=sha(a.experiment/'protocol.json'),
        input_sha256=sha(dataset/'input.fa'),hypothesis=__doc__,flags=flags,
        constraints='One fixed diagnostic. Same 95% direct identity, 128 edit cap and 64/0.8 terminal guard. No graph mutation or truth-guided acceptance.'))
    result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(out/'trace_graph'),*flags]),
                    out/'trace_build',environment('native',binary,128),600,16)
    require(result['status']=='success','trace construction failed')
    for name in ['blocks.fa.gz','intervals.tsv.gz']:
        require(payload_hash(out/'trace_graph'/name)==payload_hash(a.experiment/'candidate/graph'/name),
                'tracing changed production graph')
    sequences={}
    with (out/'trace_graph/trace_origins.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            seq=dna[int(r['contig'])][int(r['start']):int(r['end'])]
            sequences[r['node']]=rc(seq) if r['strand']=='-' else seq
    profiles={};observations=collections.Counter();requests=[];panel={};cache={};skipped_short=0
    bases='ACGT';codes={b:i for i,b in enumerate(bases)}
    def profile(node):
        if node not in profiles:
            seq=sequences[node];counts=array.array('I',[0])*(len(seq)*4)
            for pos,base in enumerate(seq):counts[pos*4+codes[base]]=1
            profiles[node]=counts
        return profiles[node]
    def consensus(node,lo,hi):
        counts=profile(node);old=sequences[node];result=[]
        for pos in range(lo,hi):
            winner=codes[old[pos]]
            for base in range(4):
                if counts[pos*4+base]>counts[pos*4+winner]:winner=base
            result.append(bases[winner])
        return ''.join(result)
    def sequence_id(seq):
        if seq not in cache:
            name='s'+str(len(cache));cache[seq]=name;panel[name]=seq
        return cache[seq]
    with (out/'trace_graph/trace_search.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if not row['query'].startswith('L') or row['target_space']!='R':continue
            if row['stage'] not in ['project_rejected','committed']:continue
            node='R'+row['block'];qb,qe,rb,re_=map(int,(row[k] for k in ['qb','qe','rb','re']))
            query=sequences[row['query']][qb:qe]
            if row['strand']=='-':query=rc(query)
            if row['stage']=='project_rejected':
                if min(qe-qb,re_-rb)<128:
                    skipped_short+=1
                    continue
                old=sequences[node][rb:re_];proposed=consensus(node,rb,re_)
                requests.append(dict(query=sequence_id(query),old=sequence_id(old),consensus=sequence_id(proposed),
                    changed_bases=sum(a!=b for a,b in zip(old,proposed)),query_length=len(query),
                    previous_observations=observations[node],source=row))
            else:
                counts=profile(node);q=0;r=rb
                for count,op in re.findall(r'(\d+)([=XID])',row['cigar']):
                    n=int(count)
                    if op in '=X':
                        for j in range(n):counts[(r+j)*4+codes[query[q+j]]]+=1
                    if op!='D':q+=n
                    if op!='I':r+=n
                require(q==len(query) and r==re_,'profile replay consumption mismatch')
                observations[node]+=1
    require(len(requests)*2<=20000 and sum(map(len,panel.values()))<=64000000,'diagnostic bounds exceeded')
    dump(out/'requests.json',requests)
    with (out/'panel.fa').open('x') as f:
        for name,seq in panel.items():f.write('>'+name+'\n'+seq+'\n')
    with (out/'requests.tsv').open('x') as f:
        f.write('id\tquery\treference\tqb\tqe\trb\tre\treverse\n')
        for i,r in enumerate(requests):
            for mode in ['old','consensus']:
                f.write(f'{i}_{mode}\t{r["query"]}\t{r[mode]}\t0\t{len(panel[r["query"]])}\t0\t{len(panel[r[mode]])}\t0\n')
    probe=ROOT/'build-block-recall/block-graph-interval-probe'
    result=measured([str(probe),'--panel',str(out/'panel.fa'),'--requests',str(out/'requests.tsv'),
        '--output',str(out/'verifications.tsv'),'--k','19','--min-match','128','--max-edits','128',
        '--identity','.95','--terminal-window','64','--terminal-identity','.8'],
        out/'direct_control',environment('external',probe,1),600,16)
    require(result['status']=='success','counterfactual direct verification failed')
    rows={}
    with (out/'verifications.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):rows[r['id']]=r
    statuses=collections.Counter();changed=recovered=0
    for i,r in enumerate(requests):
        old=rows[str(i)+'_old'];new=rows[str(i)+'_consensus']
        require(old['status']=='alignment_rejected','old target rejection did not replay')
        changed+=r['changed_bases']>0
        statuses[new['status']]+=1
        if new['status']=='aligned':recovered+=int(new['qe'])-int(new['qb'])
    summary=dict(rejections=len(requests),skipped_short_rejections=skipped_short,different_consensus=changed,consensus_status=dict(statuses),
        recovered_query_bases_with_multiplicity=recovered,graph_modified=False,
        interpretation='Diagnostic acceptance only, not new homologous pair recall. No final graph and no claim of accuracy improvement.',
        short_interval_note='Only intervals >=128 tested, with identical production length and terminal-trim limits; short context projections excluded.',
        consensus='Substitutions only, no insertion/deletion consensus; previous accepted distinct residuals only; actual-representative base wins ties')
    dump(out/'summary.json',summary);print(json.dumps(summary),flush=True)


if __name__=='__main__':main()
