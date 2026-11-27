"""Paired same-query-interval member vs canonical-target diagnostic.

Uses frozen real WGA contexts for offline controls only. Not an allele index.
"""
import argparse
import collections
import csv
import json
import pathlib
from external_benchmark import dump,fasta,rc,sha
from real_pair_diagnose import FIRST,union,subtract,delta_segments,mappings,execute
from real_bridge_diagnose import load_representatives,compose,invert,intersect,count,decode
from real_pair_trace_analysis import event_alignment
from real_remaining_diagnose import alignment_blocks,read_pairs,write_pairs
from real_graph_compare import require


def prepare(a):
    require(not a.output.exists(),'refuse existing representative control')
    a.output.mkdir(parents=True)
    strat=json.loads((a.remaining/'stratification.json').read_text());diagnosis=pathlib.Path(strat['diagnosis'])
    seqs=[next(fasta(diagnosis/n))[1] for n in ('reference.fa','query.fa')]
    _,stats=delta_segments(diagnosis/'whole.delta',seqs);blocks=alignment_blocks(diagnosis/'whole.delta',stats)
    reps=load_representatives(diagnosis/'trace_graph')
    cases=json.loads((a.remaining/'cases.json').read_text());panel={};requests=[]
    for c in cases:
        lo=c['task_start']+c['qb'];hi=c['task_start']+c['qe']
        projected=compose([[lo,hi,1,0]],invert(blocks[c['alignment_id']]['segments']))
        require(projected,'missing member interval')
        reverse=projected[0][2]<0;ref=invert(projected)
        rb=min(s[0] for s in ref);re=max(s[1] for s in ref)
        qname='Q'+c['task'];rname='R'+str(c['target']);mname='M'+c['id']
        panel[qname]=seqs[1][c['task_start']:c['task_end']]
        panel[rname]=reps[str(c['target'])];panel[mname]=seqs[0][rb:re]
        c.update(member_offset=rb,member_end=re,member_reverse=reverse)
        requests.append([c['id']+':canonical',qname,rname,c['qb'],c['qe'],c['rb'],c['re'],int(c['reverse'])])
        requests.append([c['id']+':member',qname,mname,c['qb'],c['qe'],0,re-rb,int(reverse)])
    with (a.output/'panel.fa').open('w') as f:
        for name,seq in panel.items():f.write('>'+name+'\n'+seq+'\n')
    with (a.output/'requests.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['id','query','reference','qb','qe','rb','re','reverse']);w.writerows(requests)
    dump(a.output/'cases.json',cases)
    dump(a.output/'manifest.json',dict(remaining=str(a.remaining.resolve()),native=strat['native'],
        cases=len(cases),requests=len(requests),panel_bases=sum(map(len,panel.values())),
        panel_sha256=sha(a.output/'panel.fa'),requests_sha256=sha(a.output/'requests.tsv'),
        options={'k':19,'min-match':128,'max-edits':128,'identity':.95,'terminal-window':64,'terminal-identity':.8},
        intervention='Same original query interval; compare frozen canonical representative vs actual ED1a member interval from same WGA context. No production algorithm access to WGA, no graph updates.'))


def run(a):
    require(not (a.output/'result.json').exists(),'refuse existing paired results')
    meta=json.loads((a.output/'manifest.json').read_text());remaining=pathlib.Path(meta['remaining'])
    require(sha(a.output/'panel.fa')==meta['panel_sha256'] and sha(a.output/'requests.tsv')==meta['requests_sha256'],'input changed')
    command=[str(a.binary.resolve()),'--panel',str((a.output/'panel.fa').resolve()),'--requests',str((a.output/'requests.tsv').resolve()),
             '--output',str((a.output/'verified.tsv').resolve())]
    for k,v in meta['options'].items():command+=['--'+k,str(v)]
    seconds=execute(command,a.output,'direct_intervals')
    cases={c['id']:c for c in json.loads((a.output/'cases.json').read_text())}
    panel={h.split()[0]:s for h,s in fasta(a.output/'panel.fa')};first=mappings(pathlib.Path(meta['native']))[FIRST]
    old={}
    with (remaining/'shadow_graph/snapshot_probe.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['mode']=='direct':old[r['id']]=r
    status=collections.Counter();relations=collections.defaultdict(list);bycase=collections.defaultdict(dict);verified=0
    with (a.output/'verified.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            id,mode=r['id'].split(':');c=cases[id];status[mode+':'+r['status']]+=1
            if mode=='canonical':
                require(r['status']==old[id]['status'],'canonical status replay changed')
                if r['status']=='aligned':
                    require(all(r[k]==old[id][k] for k in ('qb','qe','rb','re','strand','cigar','edits')),'canonical CIGAR replay changed')
            found=[]
            if r['status']=='aligned':
                q=panel['Q'+c['task']];ref=panel[('R'+str(c['target'])) if mode=='canonical' else 'M'+id]
                decoded=decode(ref[int(r['rb']):int(r['re'])],r['cigar'],'' if r['edits']=='.' else r['edits'])
                if r['strand']=='-':decoded=rc(decoded)
                require(decoded==q[int(r['qb']):int(r['qe'])],'paired control reconstruction failed');verified+=1
                row=dict(r)
                if mode=='member':row['rb']=int(row['rb'])+c['member_offset']
                mapped=union(event_alignment(row,1,c['task_start']))
                original=invert(mapped) if mode=='member' else compose(invert(union(first[str(c['target'])])),invert(mapped))
                found=intersect(original,c['expected']);relations[mode]+=found
            bycase[id][mode]=dict(status=r['status'],recovered=count(found))
    relations={k:union(v) for k,v in relations.items()}
    require(relations['canonical']==read_pairs(remaining/'stage_direct_aligned_exact_coordinates.tsv.gz'),'canonical recovered coordinates changed')
    budget=read_pairs(remaining/'stage_direct_alignment_rejected.tsv.gz')
    for name in ('forced_split','forced_aligned','direct_alignment_passed_interval','direct_interval_short'):
        budget=subtract(budget,read_pairs(remaining/('stage_'+name+'.tsv.gz')))
    require(count(budget)==190512,'edit-budget focus differs from frozen diagnosis')
    recovered=intersect(budget,relations['member'])
    report=dict(cases=len(cases),status_counts=dict(status),same_query_interval=True,canonical_replay_identical=True,
        accepted_reconstructions_verified=verified,canonical_exact_pairs=count(relations['canonical']),
        member_exact_pairs=count(relations['member']),
        member_only_exact_pairs=count(subtract(relations['member'],relations['canonical'])),
        canonical_only_exact_pairs=count(subtract(relations['canonical'],relations['member'])),
        earliest_budget_rejected_pairs=count(budget),budget_rejected_recovered_with_original_member=count(recovered),
        budget_rejected_not_recovered_with_member=count(subtract(budget,recovered)),
        direct_probe_seconds=seconds,binary_sha256=sha(a.binary),graph_updates=0,
        interpretation='Diagnostic member advantage does not validate transitive canonical merging or promise final graph recovery. Failing member controls may reflect local divergence, projected endpoints, coordinate ambiguity or the fixed edit model. No thresholds were changed.')
    dump(a.output/'result.json',report);dump(a.output/'case_results.json',bycase)
    write_pairs(a.output/'member_rescued_budget_pairs.tsv.gz',recovered)
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','run'])
    p.add_argument('--output',type=pathlib.Path,required=True);p.add_argument('--remaining',type=pathlib.Path);p.add_argument('--binary',type=pathlib.Path)
    a=p.parse_args()
    if a.action=='prepare' and a.remaining is None:p.error('--remaining required')
    if a.action=='run' and a.binary is None:p.error('--binary required')
    {'prepare':prepare,'run':run}[a.action](a)
