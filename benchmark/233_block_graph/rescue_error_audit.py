"""Compare wrong original-coordinate pairs, then inspect actual traced evidence.

Truth is used offline only. Final pair differences are not a causal assignment:
rescue changes later representatives as well as adding direct alignments.
"""
import argparse
import collections
import csv
import json
import pathlib
import re

from external_benchmark import dump, fasta, rc, sha
from external_quality import native, score
from truth_probe import cigar_pairs


def mix(x):
    x ^= x >> 30
    x = x * 0xbf58476d1ce4e5b9 & ((1 << 64) - 1)
    x ^= x >> 27
    x = x * 0x94d049bb133111eb & ((1 << 64) - 1)
    return x ^ (x >> 31)


def seeds(s, scale=8, k=19):
    a = b = valid = 0
    mask = (1 << (2*k)) - 1
    for p, c in enumerate(s):
        v = 'ACGT'.find(c)
        if v < 0:
            a = b = valid = 0
            continue
        a = ((a << 2) | v) & mask
        b = (b >> 2) | ((3-v) << (2*(k-1)))
        valid += 1
        key = min(a,b)
        if valid >= k and mix(key) % scale == 0:
            yield key,p+1-k,b<a


def pair_key(a,b):
    return tuple(sorted((a,b)))


def wrong_pairs(columns, ids, truth):
    wrong = set()
    for positions in columns.values():
        groups = collections.defaultdict(list)
        for n,p in positions:
            g = ids[n]
            groups[truth[g][p]].append((g,p))
        groups = list(groups.values())
        for i,a in enumerate(groups):
            for b in groups[i+1:]:
                for x in a:
                    for y in b:
                        if x[0] != y[0]: wrong.add(pair_key(x,y))
        if len(wrong) > 1000000:
            raise ValueError('diagnostic wrong-pair limit exceeded')
    return wrong


def canonical_positions(graph, columns, ids):
    """Map input positions to the original input base chosen as representative.

    Unlike block/representative IDs this remains comparable across two builds.
    """
    with (graph/'trace_origins.tsv').open() as f:
        origins = {r['node']:(int(r['contig']),int(r['start']),int(r['end']),r['strand']=='-')
                   for r in csv.DictReader(f,delimiter='\t')}
    blocks={}
    for header,_ in fasta(graph/'blocks.fa.gz'):
        m=re.fullmatch(r'b(\d+) parent=(\d+) range=(\d+):(\d+)',header)
        if not m:raise ValueError('invalid block header')
        b,r,lo,hi=map(int,m.groups());blocks[b]=(r,lo)
    result={}
    for (block,offset),positions in columns.items():
        rep,lo=blocks[block];g,start,end,rev=origins['R'+str(rep)]
        canonical=(g,end-1-lo-offset if rev else start+lo+offset)
        for n,p in positions:result[ids[n],p]=canonical
    return result


def screen_rules(rows):
    """Offline feature discrimination only; not a rebuilt graph ablation."""
    rules={
        'two_unique_query_target_anchors':lambda r:r['unique_query_target_anchors']>=2,
        'two_library_unique_anchors':lambda r:r['library_unique_anchors']>=2,
        'anchor_span_80_percent':lambda r:r['anchor_span_fraction']>=.8,
        'anchor_span_90_percent':lambda r:r['anchor_span_fraction']>=.9,
        'chain_span_margin_5_percent':lambda r:not r['competitor_targets'] or
            r['chain_span_gap']!='' and r['chain_span_gap']>=.05*r['chain_span'],
    }
    result={}
    for name,keep in rules.items():
        rejected=[r for r in rows if r['stage']=='rescue_aligned' and not keep(r)]
        result[name]=dict(rejected_events=len(rejected),
                         rejected_error_free_events=sum(r['direct_wrong']==0 for r in rejected),
                         removed_direct_wrong=sum(r['direct_wrong'] for r in rejected),
                         removed_direct_correct=sum(r['direct_pairs']-r['direct_wrong'] for r in rejected))
    return result


def audit(dataset, baseline, graph, output):
    meta = json.loads((dataset/'dataset.json').read_text())
    if meta['bases'] > 2000000 or meta['genomes'] != meta['contigs']:
        raise ValueError('requires <=2 Mb and one contig per assembly')
    records = list(fasta(dataset/'input.fa'))
    names, sequences = zip(*records)
    ids = {n:i for i,n in enumerate(names)}
    truth = [[tuple(x) for x in row] for row in json.loads((dataset/'truth.json').read_text())]
    output.mkdir(parents=True,exist_ok=False)
    wrong, qualities, canonical = [], [], []
    for g in [baseline,graph]:
        decoded,columns,_ = native(g,names)
        assert decoded == dict(records)
        qualities.append(score(columns,names,truth))
        wrong.append(wrong_pairs(columns,ids,truth))
        canonical.append(canonical_positions(g,columns,ids))
        assert len(wrong[-1]) == qualities[-1]['wrong_pairs']
    added,removed = wrong[1]-wrong[0],wrong[0]-wrong[1]
    final_at = {}
    for col,positions in columns.items():
        for n,p in positions: final_at[ids[n],p] = col
    added_endpoints = {p for pair in added for p in pair}
    old_endpoints={p for pair in wrong[0] for p in pair}
    amplification=collections.Counter();family_pairs=collections.Counter()
    for a,b in added:
        c=canonical[1][a];assert c==canonical[1][b]
        bad=[z for z in [a,b] if truth[z[0]][z[1]]!=truth[c[0]][c[1]]]
        unchanged=any(canonical[0].get(z)==c for z in bad)
        amplification['unchanged_wrong_canonical_mapping' if unchanged else 'changed_wrong_canonical_mapping']+=1
        if any(z in old_endpoints for z in bad):amplification['wrong_endpoint_already_in_baseline_errors']+=1
        family_pairs['/'.join(sorted((truth[a[0]][a[1]][0],truth[b[0]][b[1]][0])))]+=1
    with (output/'added_wrong_pairs.tsv').open('w') as f:
        f.write('genome1\tpos1\tgenome2\tpos2\tfamily1\tcoord1\tfamily2\tcoord2\n')
        for (g,p),(h,q) in sorted(added):
            f.write('\t'.join(map(str,[g,p,h,q,*truth[g][p],*truth[h][q]]))+'\n')
    with (graph/'trace_origins.tsv').open() as f:
        origins = {r['node']:(int(r['contig']),int(r['start']),int(r['end']),r['strand']=='-')
                   for r in csv.DictReader(f,delimiter='\t')}
    def position(node,p):
        g,lo,hi,reverse = origins[node]
        return g,hi-1-p if reverse else lo+p
    def sequence(node):
        g,lo,hi,reverse = origins[node]
        s = sequences[g][lo:hi]
        return rc(s) if reverse else s
    seed_cache = {n:list(seeds(sequence(n))) for n in origins}
    frequency_cache={}
    with (graph/'trace_batches.tsv').open() as f:
        snapshot={int(r['batch']):int(r['snapshot_representatives']) for r in csv.DictReader(f,delimiter='\t')}
    def library_frequency(qnode,rnode):
        batch=int(qnode[1:].split('_')[0])
        prefix='R' if rnode.startswith('R') else rnode.rsplit('_',1)[0]+'_'
        before=snapshot[batch] if prefix=='R' else int(qnode.rsplit('_',1)[1])
        key=(prefix,before)
        if key not in frequency_cache:
            # Diagnostic only: exact occurrences, before posting truncation.
            counts=collections.Counter()
            for i in range(before):counts.update(k for k,p,s in seed_cache[prefix+str(i)])
            frequency_cache[key]=counts
        return frequency_cache[key]
    boundary_cache={}
    repeat_cache={}
    for g,t in enumerate(truth):
        boundary_cache[g]=[i for i in range(1,len(t)) if t[i][0]!=t[i-1][0] or abs(t[i][1]-t[i-1][1])!=1]
        repeat_cache[g]=collections.Counter(t)
    with (graph/'trace_search.tsv').open() as f:
        trace=list(csv.DictReader(f,delimiter='\t'))
    attempt_matches=collections.defaultdict(list);chains_by_query=collections.defaultdict(list)
    for e in trace:
        if e['stage']=='rescue_attempt_aligned':
            key=tuple(e[k] for k in ['query','target_space','qb','qe','block','rb','re','strand','cigar'])
            attempt_matches[key].append(e)
        elif e['stage']=='rescue_attempt_chain':chains_by_query[e['query']].append(e)
    rows = []
    counts = collections.Counter()
    stage_pairs = collections.defaultdict(set)
    for event_id,r in enumerate(trace):
            if r['stage'] not in ['aligned','rescue_aligned','committed','rescue_committed'] or r['cigar']=='.':continue
            qnode,rnode = r['query'],r['target_space']+r['block']
            qb,qe,rb,re_ = [int(r[k]) for k in ['qb','qe','rb','re']]
            rev = r['strand']=='-'
            pairs = list(cigar_pairs(qb,qe,rb,rev,r['cigar']))
            direct = [(position(qnode,q),position(rnode,p)) for q,p in pairs]
            bad = [i for i,(a,b) in enumerate(direct) if truth[a[0]][a[1]]!=truth[b[0]][b[1]]]
            final_bad = [i for i in bad if direct[i][0][0]!=direct[i][1][0]
                         and pair_key(*direct[i]) in added]
            stage_pairs[r['stage']].update(pair_key(*direct[i]) for i in final_bad)
            qseq,rseq = sequence(qnode),sequence(rnode)
            qpart = qseq[qb:qe]
            if rev:qpart=rc(qpart)
            rpart = rseq[rb:re_]
            qfreq=collections.Counter(k for k,p,s in seed_cache[qnode])
            rfreq=collections.Counter(k for k,p,s in seed_cache[rnode])
            qseeds = {(p,k,s) for k,p,s in seeds(qpart)}
            rseeds = {(p,k,s) for k,p,s in seeds(rpart)}
            # Shared exact k-mers consistent with the accepted CIGAR, not all
            # raw hit combinations or inferred DP-chain support.
            mapped = {qe-1-q if rev else q-qb:p-rb for q,p in pairs}
            anchor_positions=[]; keys=[]
            for p,k,s in qseeds:
                t=mapped.get(p)
                if t is not None and (t,k,s) in rseeds and all(mapped.get(p+j)==t+j for j in range(19)):
                    anchor_positions.append(p);keys.append(k)
            dense=len(keys);sparse=sum(mix(k)%64==0 for k in keys)
            unique=sum(qfreq[k]==1 and rfreq[k]==1 for k in keys)
            libfreq=library_frequency(qnode,rnode) if r['stage']=='rescue_aligned' else None
            span=(max(anchor_positions)-min(anchor_positions)+19) if dense else 0
            end_bad=sum((qe-1-pairs[i][0] if rev else pairs[i][0]-qb)<(min(anchor_positions) if dense else len(qpart))
                        or (qe-1-pairs[i][0] if rev else pairs[i][0]-qb)>=(max(anchor_positions)+19 if dense else 0)
                        for i in bad)
            edits=sum(int(n) for n,op in re.findall(r'(\d+)([=XID])',r['cigar']) if op!='=')
            max_run=max([int(n) for n,op in re.findall(r'(\d+)([=XID])',r['cigar']) if op=='='] or [0])
            key=tuple(r[k] for k in ['query','target_space','qb','qe','block','rb','re','strand','cigar'])
            attempts=attempt_matches.get(key,[])
            rank=int(attempts[0]['rank']) if attempts else 0
            support=int(attempts[0]['support']) if attempts else 0
            competitors=[c for c in chains_by_query[qnode] if int(c['qb'])<qe and int(c['qe'])>qb
                         and (c['block']!=r['block'] or c['strand']!=r['strand'])]
            competitors.sort(key=lambda c:int(c['rank']))
            winner=[c for c in chains_by_query[qnode] if int(c['rank'])==rank and c['block']==r['block']
                    and c['strand']==r['strand'] and int(c['qb'])<qe and int(c['qe'])>qb]
            best_span=min(int(winner[0]['qe'])-int(winner[0]['qb']),int(winner[0]['re'])-int(winner[0]['rb'])) if winner else 0
            runner_span=min(int(competitors[0]['qe'])-int(competitors[0]['qb']),int(competitors[0]['re'])-int(competitors[0]['rb'])) if competitors else 0
            rawbad=[a for i in bad for a in direct[i]]
            boundary_distance=min([min(abs(p-b) for b in boundary_cache[g]) for g,p in rawbad if boundary_cache[g]] or [-1])
            row=dict(event=event_id,query=qnode,target=rnode,stage=r['stage'],qb=qb,qe=qe,rb=rb,re=re_,
                     reverse=int(rev),cigar=r['cigar'],length=min(qe-qb,re_-rb),edits=edits,
                     identity=1-edits/max(qe-qb,re_-rb),direct_pairs=len(pairs),direct_wrong=len(bad),
                     newly_wrong_retained=len(final_bad),dense_aligned_anchors=dense,sparse_aligned_anchors=sparse,
                     unique_query_target_anchors=unique,anchor_span=span,anchor_span_fraction=span/len(qpart),
                     library_unique_anchors=sum(libfreq[k]==1 for k in keys) if libfreq is not None else -1,
                     library_max_frequency=max([libfreq[k] for k in keys] or [0]) if libfreq is not None else -1,
                     query_max_frequency=max([qfreq[k] for k in keys] or [0]),
                     target_max_frequency=max([rfreq[k] for k in keys] or [0]),
                     chain_rank=rank,chain_support=support,chain_span=best_span,runner_span=runner_span,
                     chain_span_gap=best_span-runner_span if competitors and winner else '',
                     competitor_targets=len({c['block'] for c in competitors}),
                     wrong_nearest_structural_boundary=boundary_distance,
                     wrong_repeated_endpoint_bases=sum(repeat_cache[g][truth[g][p]]>1 for g,p in rawbad),
                     bad_outside_anchor_span=end_bad,max_exact_run=max_run,
                     query_boundary=min(qb,len(qseq)-qe),target_boundary=min(rb,len(rseq)-re_),
                     affected_added_endpoints=sum(a in added_endpoints or b in added_endpoints for a,b in direct))
            rows.append(row)
            counts[r['stage']+'_events']+=1;counts[r['stage']+'_wrong_direct_bases']+=len(bad)
    with (output/'events.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
    summary=dict(baseline=qualities[0],rescue=qualities[1],added_wrong_pairs=len(added),removed_wrong_pairs=len(removed),
                 unchanged_wrong_pairs=len(wrong[0]&wrong[1]),added_wrong_endpoint_bases=len(added_endpoints),
                 amplification=dict(amplification),added_wrong_family_pairs=dict(family_pairs),
                 event_counts=dict(counts),direct_added_wrong_pairs_by_stage={k:len(v) for k,v in stage_pairs.items()},
                 offline_screening_rules=screen_rules(rows),
                 note='Direct trace evidence is not exclusive causal attribution; transitive graph pairs can amplify one wrong edge.',
                 provenance=dict(dataset=str(dataset),baseline=str(baseline),graph=str(graph),script_sha256=sha(__file__),
                                 truth_sha256=sha(dataset/'truth.json'),
                                 trace_sha256=sha(graph/'trace_search.tsv'),
                                 baseline_trace_sha256=sha(baseline/'trace_search.tsv')))
    dump(output/'summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k not in ['baseline','rescue']},indent=2))
    print('Largest wrong rescue events:')
    for r in sorted((r for r in rows if r['stage']=='rescue_aligned' and r['direct_wrong']),key=lambda r:r['direct_wrong'],reverse=True)[:8]:print(r)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ['dataset','baseline','graph','output']:p.add_argument('--'+arg,type=pathlib.Path,required=True)
    a=p.parse_args();audit(a.dataset.resolve(),a.baseline.resolve(),a.graph.resolve(),a.output.resolve())
