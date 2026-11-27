"""Exhaustive missing-coordinate-pair audit; counterfactuals never update a graph.

Search probes use a prefix of final canonical representatives (origin assembly
earlier than query), not the historical batch snapshot or its variant anchors.
Thus recoverable evidence is NOT an achieved recall, nor a unique causal label.
"""
import argparse
import bisect
import collections
import csv
import gzip
import json
import pathlib
import re
import subprocess

from external_benchmark import dump, fasta, rc, sha
from external_quality import native, score


def cigar_pairs(qb, qe, rb, reverse, cigar):
    q, r = 0, rb
    for n, op in re.findall(r'(\d+)([=XID])', cigar):
        n = int(n)
        if op in '=X':
            for j in range(n):
                yield (qe - 1 - q - j if reverse else qb + q + j), r + j
        if op != 'D': q += n
        if op != 'I': r += n
    assert q == qe - qb


def runs(mapping):
    """Monotone family runs, allowing short indels but separating repeat copies."""
    families = collections.defaultdict(list)
    for pos, (family, coordinate) in enumerate(mapping):
        families[family].append((pos, coordinate))
    result, lookup = [], [None] * len(mapping)
    for family, positions in families.items():
        current, direction = [], 0
        for pos, coordinate in positions:
            if current:
                last, old = current[-1]
                delta = coordinate - old
                sign = 1 if delta > 0 else -1
                if not delta or abs(delta) > 32 or pos - last > 32 or direction and sign != direction:
                    result.append((family, dict((c, p) for p, c in current)))
                    current, direction = [], 0
                else: direction = sign
            if not current: index = len(result)
            current.append((pos, coordinate)); lookup[pos] = index
        if current: result.append((family, dict((c, p) for p, c in current)))
    return result, lookup


def audit(dataset, graph, output, binary):
    output.mkdir(parents=True, exist_ok=False)
    meta = json.loads((dataset / 'dataset.json').read_text())
    if meta['bases'] > 2000000 or meta['genomes'] != meta['contigs']:
        raise ValueError('requires <=2 Mb, one contig per assembly')
    sequences = [seq for _, seq in fasta(dataset / 'input.fa')]
    names = [name for name, _ in fasta(dataset / 'input.fa')]
    truth = [[tuple(t) for t in row] for row in json.loads((dataset / 'truth.json').read_text())]
    decoded, final, _ = native(graph, names)
    assert decoded == dict(zip(names, sequences))
    quality = score(final, names, truth)
    dump(output / 'quality.json', quality)
    with (graph / 'trace_origins.tsv').open() as f:
        origins = {r['node']: (int(r['contig']), int(r['start']), int(r['end']), r['strand'] == '-')
                   for r in csv.DictReader(f, delimiter='\t')}
    def origin_data(key):
        g, lo, hi, reverse = origins[key]
        s, t = sequences[g][lo:hi], truth[g][lo:hi]
        return (rc(s), t[::-1]) if reverse else (s, t)
    representative_ids = sorted(int(k[1:]) for k in origins if k.startswith('R'))
    assert representative_ids == list(range(len(representative_ids)))
    reps, rep_truth = zip(*(origin_data('R'+str(i)) for i in representative_ids))
    rep_owners = [origins['R'+str(i)][0] for i in representative_ids]
    assert sorted(rep_owners) == rep_owners
    with (output / 'panel.fa').open('w') as f:
        for i, s in enumerate(reps): f.write(f'>{i}\n{s}\n')
    # Verify representative origins against the independently exported blocks.
    block_location = {}
    for header, seq in fasta(graph / 'blocks.fa.gz'):
        m = re.fullmatch(r'b(\d+) parent=(\d+) range=(\d+):(\d+)', header)
        assert m, header
        b, parent, lo, hi = map(int, m.groups())
        assert reps[parent][lo:hi] == seq
        block_location[b] = (parent, lo)
    pre = [[None]*len(s) for s in sequences]
    members = collections.defaultdict(list)
    with gzip.open(graph / 'intervals.tsv.gz', 'rt') as f:
        for line in f:
            g, qb, qe, r, rb, re_, strand, cigar, _ = line.rstrip('\n').split('\t')
            g, qb, qe, r, rb, re_ = map(int, [g, qb, qe, r, rb, re_])
            pairs = dict((rp, qp) for qp, rp in cigar_pairs(qb, qe, rb, strand == '-', cigar))
            for rp, qp in pairs.items():
                assert pre[g][qp] is None
                pre[g][qp] = (r, rp)
            members[r].append((g, qb, qe, strand == '-', pairs))
    post = [[None]*len(s) for s in sequences]
    name_ids = {n:i for i,n in enumerate(names)}
    for (block, offset), positions in final.items():
        parent, lo = block_location[block]
        for name, p in positions: post[name_ids[name]][p] = (parent, lo+offset)
    assert pre == post, 'final splitting changed encoded coordinate relations'
    tasks = {k:origin_data(k) for k in origins if k.startswith('T')}
    task_at = [[None]*len(s) for s in sequences]
    for k in tasks:
        g, lo, hi, reverse = origins[k]; assert not reverse
        task_at[g][lo:hi] = [k]*(hi-lo)
    q_runs = {k:runs(t) for k, (_,t) in tasks.items()}
    r_runs = [runs(t) for t in rep_truth]
    columns = collections.defaultdict(list)
    for g, mapping in enumerate(truth):
        for p, label in enumerate(mapping): columns[label].append((g,p))
    missing = collections.Counter(); groups = collections.defaultdict(collections.Counter)
    wrong_endpoints = set()
    for positions in final.values():
        counts = collections.Counter((name_ids[n],truth[name_ids[n]][p]) for n,p in positions)
        total = len(positions); by_g = collections.Counter(); by_label = collections.Counter()
        for (g,label), count in counts.items(): by_g[g]+=count; by_label[label]+=count
        for n,p in positions:
            g=name_ids[n]; label=truth[g][p]
            if total-by_g[g]-by_label[label]+counts[g,label]>0: wrong_endpoints.add((g,p))
    for label, positions in columns.items():
        for i, (h,p) in enumerate(positions):
            for g,q in positions[i+1:]:
                if g == h: continue
                assert g > h
                target = pre[h][p]
                if target is not None and target == pre[g][q]: continue
                missing['all'] += 1
                if target is None: missing['target_insertion_without_column'] += 1; continue
                r,rp = target
                if rep_truth[r][rp] != label:
                    missing['target_wrong_canonical_coordinate'] += 1; continue
                task = task_at[g][q]; qp = q-origins[task][1]
                qrun = q_runs[task][1][qp]; rrun = r_runs[r][1][rp]
                groups[task,r,qrun,rrun][qp,rp] += 1
    assert missing['all'] == quality['true_pairs']-quality['correct_pairs']
    del columns, final, post
    cases, request_meta = [], {}
    with (output / 'requests.tsv').open('w') as out:
        for key, weights in sorted(groups.items()):
            task,r,qrun,rrun = key; query,qtruth = tasks[task]
            family,qcoords = q_runs[task][0][qrun]
            rfamily,rcoords = r_runs[r][0][rrun]; assert family == rfamily
            shared = qcoords.keys() & rcoords.keys()
            qp = [qcoords[c] for c in shared]; rp = [rcoords[c] for c in shared]
            qb,qe,rb,re_ = min(qp),max(qp)+1,min(rp),max(rp)+1
            left,right = min(shared),max(shared)
            reverse = (qcoords[left]>qcoords[right]) != (rcoords[left]>rcoords[right])
            case = dict(id=str(len(cases)), task=task, target=r, family=family,
                        qb=qb,qe=qe,rb=rb,re=re_,reverse=reverse,
                        weight=sum(weights.values()),weights=weights)
            cases.append(case); request_meta[case['id']] = (case,None)
            before = bisect.bisect_left(rep_owners, origins[task][0])
            assert r < before
            out.write('\t'.join(map(str,[case['id'],'search',r,before,qb,qe,rb,re_,int(reverse),query,'.']))+'\n')
            # Every member that covers both canonical endpoints is tested;
            # no sketch-selected approximation to "closest member" is used.
            seen = {reps[r][rb:re_]}
            for g,mqb,mqe,mreverse,mapping in members[r]:
                if g == origins[task][0] or rb not in mapping or re_-1 not in mapping: continue
                lo,hi = sorted([mapping[rb],mapping[re_-1]])
                seq = sequences[g][lo:hi+1]
                if mreverse: seq = rc(seq)
                if seq in seen: continue
                seen.add(seq)
                reference_to_canonical = {hi-p if mreverse else p-lo: j for j,p in mapping.items() if lo<=p<=hi}
                mid = case['id']+'m'+str(len(seen))
                request_meta[mid] = (case,reference_to_canonical)
                out.write('\t'.join(map(str,[mid,'direct',r,before,qb,qe,0,len(seq),int(reverse),query,seq]))+'\n')
    print(json.dumps(dict(event='prepared',cases=len(cases),requests=len(request_meta),missing=missing)),flush=True)
    subprocess.run([str(binary),str(output/'panel.fa'),str(output/'requests.tsv'),str(output/'responses.tsv')],check=True)
    results = collections.defaultdict(dict)
    with (output/'responses.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            case, projection = request_meta[row['id']]; found=set()
            if row['matches'] != '.':
                for match in row['matches'].split(';'):
                    block,qb,qe,rb,re_,reverse,cigar = match.split(',')
                    if int(block) != case['target']: continue
                    for qp,rp in cigar_pairs(int(qb),int(qe),int(rb),int(reverse),cigar):
                        if projection is not None: rp=projection.get(rp)
                        if (qp,rp) in case['weights']: found.add((qp,rp))
            if row['mode'] == 'member':
                result=results[case['id']]
                result.setdefault('member_union',set()).update(found)
                if row['matches'] != '.':
                    # Closest passing non-representative allele by normalized
                    # unit edit distance, not truth-guided per-base cherry-picking.
                    m=row['matches'].split(';')[0].split(',')
                    edits=sum(int(n) for n,op in re.findall(r'(\d+)([=XID])',m[6]) if op!='=')
                    distance=(edits/max(int(m[2])-int(m[1]),int(m[4])-int(m[3])),edits,row['id'])
                    if distance<result.get('member_distance',(float('inf'),)):
                        result['member_distance']=distance; result['member']=found
            else:
                results[case['id']][row['mode']] = found
                results[case['id']][row['mode']+'_hits'] = int(row['hits'])
                results[case['id']][row['mode']+'_chains'] = row['chain_detail']
    recovered=collections.Counter(); classification=collections.Counter(); length_bins=collections.Counter()
    with (output/'cases.tsv').open('w') as f:
        fields=['id','task','target','family','qb','qe','rb','re','weight','min_length','hits','chains',
                'normal','forced','isolated','all_chains','dense','oracle','member']
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t');writer.writeheader()
        for c in cases:
            r=results[c['id']]; weights=c['weights']; n=min(c['qe']-c['qb'],c['re']-c['rb'])
            row={k:c[k] for k in fields if k in c}
            row.update(min_length=n,hits=r['isolated_hits'],chains=r['isolated_chains'])
            for mode in ['normal','forced','isolated','all_chains','dense','oracle','member']:
                row[mode]=sum(weights[p] for p in r.get(mode,set())); recovered[mode]+=row[mode]
            writer.writerow(row)
            length_bins['<128' if n<128 else '128-255' if n<256 else '256-511' if n<512 else '512+']+=c['weight']
            # Mutually exclusive earliest recovery labels for these isolated
            # interventions, not a claim of unique biological root causes.
            for pair,w in weights.items():
                if pair in r['normal']: label='prefix_search_recovers'
                elif pair in r['forced']: label='forced_candidate_recovers'
                elif pair in r['all_chains']: label='lift_chain_candidate_cap'
                elif pair in r['isolated']: label='remove_other_target_competition'
                elif n<128: label='oracle_region_below_min_length'
                elif pair in r['dense']: label='denser_anchors_recovers'
                elif pair in r['oracle']:
                    label='oracle_only_fewer_than_3_hits' if r['isolated_hits']<3 else 'oracle_only_chain_or_endpoints'
                elif pair in r.get('member',set()): label='member_only_recovers'
                else: label='oracle_and_tested_members_unresolved'
                classification[label]+=w
    # Inspect actual pre-commit evidence and actual committed mappings in raw
    # input coordinates. Aligned proposals can legitimately lose a competition.
    trace_lost=collections.defaultdict(set); trace_correct=collections.Counter()
    offsets=[0]
    for s in sequences: offsets.append(offsets[-1]+len(s))
    with (graph/'trace_search.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            stage=row['stage']
            if stage not in ['aligned','committed'] or row['cigar']=='.': continue
            target=row['target_space']+row['block']
            if target not in origins: raise ValueError('missing trace target '+target)
            a=origins[row['query']]; b=origins[target]
            if a[0]==b[0]: continue
            for q,r in cigar_pairs(int(row['qb']),int(row['qe']),int(row['rb']),row['strand']=='-',row['cigar']):
                qp=a[2]-1-q if a[3] else a[1]+q; rp=b[2]-1-r if b[3] else b[1]+r
                if truth[a[0]][qp]!=truth[b[0]][rp]: continue
                trace_correct[stage]+=1
                if pre[a[0]][qp] is None or pre[a[0]][qp]!=pre[b[0]][rp]:
                    x,y=sorted([offsets[a[0]]+qp,offsets[b[0]]+rp]); trace_lost[stage].add((x<<21)|y)
    result=dict(quality=quality,wrong_endpoint_bases=len(wrong_endpoints),missing=dict(missing),
                diagnosed_pair_bases=sum(c['weight'] for c in cases),cases=len(cases),
                length_bins=dict(length_bins),counterfactual_recovered_pair_bases=dict(recovered),
                earliest_recovery_classification=dict(classification),
                actual_trace_correct_attempt_bases=dict(trace_correct),
                actual_trace_distinct_correct_pairs_absent_in_final={k:len(v) for k,v in trace_lost.items()},
                pre_post_coordinate_projection_identical=True,
                note='Prefix of final canonical representatives; no historical variant seeds. Counterfactuals do not change graph or prove unique causes.',
                provenance=dict(binary_sha256=sha(binary),script_sha256=sha(__file__),
                                truth_sha256=sha(dataset/'truth.json'),graph=str(graph),dataset=str(dataset)))
    dump(output/'summary.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='quality'}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ['dataset','graph','output','binary']:p.add_argument('--'+arg,required=True,type=pathlib.Path)
    a=p.parse_args();audit(a.dataset.resolve(),a.graph.resolve(),a.output.resolve(),a.binary.resolve())
