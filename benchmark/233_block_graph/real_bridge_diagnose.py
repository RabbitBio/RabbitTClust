"""Offline representative bridge experiment on frozen real100 traces.

Prepare ALL snapshot-overlap conflicts of record84 without reading PanGraph or
MUMmer. Verify each A<->B projection with the production edit/terminal routines.
Only then evaluate one-hop added coordinate relations; never merge a graph or
compute unchecked transitive closure. The prior 63,728 count is POSITION PAIRS,
not a number of candidates. Repeat and partial-overlap flags are nonexclusive.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import shutil
import sys
import time
from external_benchmark import dump, fasta, rc, sha
from real_graph_compare import intersection, relation_segments, require
from real_pair_diagnose import FIRST, SECOND, delta_segments, execute, mappings, multiple_targets, subtract, union
from real_pair_trace_analysis import event_alignment


REQUEST_HEADER = ['id','query','a','aqb','aqe','arb','are','astrand','acigar',
                  'b','bqb','bqe','brb','bre','bstrand','bcigar']


def count(segments): return sum(hi-lo for lo,hi,_,_ in segments)


def intersect(left,right): return subtract(left,subtract(left,right))


def invert(segments):
    return union([[lo+off,hi+off,s,-s*off] if s == 1 else
                  [off-hi+1,off-lo+1,s,-s*off] for lo,hi,s,off in segments])


def compose(first,second):
    """x->y and y->z -> x->z, preserving all repeat partners, only matched columns."""
    out = []
    for lo,hi,s,off in first:
        ylo,yhi = (lo+off,hi+off) if s == 1 else (off-hi+1,off-lo+1)
        for a,b,t,c in second:
            if a >= yhi: break
            if b <= ylo: continue
            left,right = max(a,ylo),min(b,yhi)
            x0,x1 = (left-off,right-off) if s == 1 else (off-right+1,off-left+1)
            out.append([x0,x1,t*s,t*off+c])
    return union(out)


def metrics(path):
    with path.open() as f: return {r['metric']:r['value'] for r in csv.DictReader(f,delimiter='\t')}


def decode(reference,cigar,edits):
    r=e=0; pieces=[]
    for n,op in re.findall(r'(\d+)([=XID])',cigar):
        n=int(n)
        if op == '=': pieces.append(reference[r:r+n])
        if op in 'XI': pieces.append(edits[e:e+n]); e+=n
        if op != 'I': r+=n
    require(r == len(reference) and e == len(edits),'CIGAR consumption mismatch')
    return ''.join(pieces)


def payload_sha(path):
    h=hashlib.sha256()
    with gzip.open(path,'rb') as f:
        while chunk := f.read(1<<20): h.update(chunk)
    return h.hexdigest()


def load_representatives(graph):
    parts=collections.defaultdict(list); ends=collections.defaultdict(int)
    for header,sequence in fasta(graph/'blocks.fa.gz'):
        _,parent,span=header.split(); parent=parent.split('=')[1]
        lo,hi=map(int,span.split('=')[1].split(':'))
        require(lo==ends[parent] and hi-lo==len(sequence),'invalid native parent fragments')
        parts[parent].append(sequence); ends[parent]=hi
    return {p:''.join(s) for p,s in parts.items()}


def prepare(a):
    require(not a.output.exists(),'refuse existing experiment directory')
    trace=a.diagnosis/'trace_graph'
    equivalent=json.loads((a.diagnosis/'trace_equivalence.json').read_text())
    originals={name:payload_sha(trace/name) for name in ('blocks.fa.gz','intervals.tsv.gz')}
    require(originals==equivalent['decompressed_payloads_identical'],'trace no longer equals frozen baseline')
    names={}
    with (trace/'contigs.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'): names[int(row['contig'])]=row['name']
    require(names[84]==SECOND,'unexpected original record ID')
    origins={}
    with (trace/'trace_origins.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['node'].startswith('T') and int(row['contig'])==84:
                origins[row['node']]={k:int(row[k]) for k in ('start','end','contig')}
    accepted=collections.defaultdict(list); rejections=[]; conflicts=[]
    with (trace/'trace_search.tsv').open() as f:
        for lineno,row in enumerate(csv.DictReader(f,delimiter='\t'),2):
            if row['query'] not in origins or row['target_space']!='R': continue
            stage=row['stage']
            if stage not in ('accepted','rescue_attempt_accepted','overlap_rejected','rescue_attempt_overlap_rejected'): continue
            for k in ('qb','qe','rb','re','block','support','rank'): row[k]=int(row[k])
            row['line']=lineno
            phase='dense' if stage.startswith('rescue_attempt_') else 'sparse'
            key=row['query'],phase
            if stage.endswith('accepted'):
                accepted[key].append(row); continue
            rid='rejected_'+str(lineno); partners=[]
            for old in accepted[key]:
                lo,hi=max(old['qb'],row['qb']),min(old['qe'],row['qe'])
                if lo>=hi: continue
                cid='bridge_'+str(len(conflicts))
                conflicts.append(dict(id=cid,rejected_id=rid,query=row['query'],phase=phase,
                    query_origin=origins[row['query']],a=old,b=row,overlap=[lo,hi],
                    orientation='same' if old['strand']==row['strand'] else 'reverse',
                    partial_overlap=(lo>row['qb'] or hi<row['qe']),
                    same_parent=(old['block']==row['block'])))
                partners.append(cid)
            require(partners,'rejected candidate has no previously accepted overlapping match')
            rejections.append(dict(id=rid,event=row,phase=phase,conflicts=partners,query_origin=origins[row['query']]))
    require(len(rejections)==658,'frozen snapshot rejection count changed')
    # No PanGraph/MUMmer data has been opened above. Panel/requests are derived
    # only from real input DNA, native representatives and the chronological log.
    query_header,query_sequence=next(fasta(a.diagnosis/'query.fa'))
    require(query_header.split()[0]==SECOND,'wrong query FASTA')
    representatives=load_representatives(trace)
    targets={str(row[side]['block']) for row in conflicts for side in ('a','b')}
    queries={row['query'] for row in conflicts}
    a.output.mkdir(parents=True)
    with (a.output/'panel.fa').open('w') as f:
        for target in sorted(targets,key=int): f.write('>R'+target+'\n'+representatives[target]+'\n')
        for query in sorted(queries):
            origin=origins[query]
            f.write('>'+query+'\n'+query_sequence[origin['start']:origin['end']]+'\n')
    with (a.output/'requests.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n'); writer.writerow(REQUEST_HEADER)
        for row in conflicts:
            fields=[row['id'],row['query']]
            for side in ('a','b'):
                m=row[side]; fields += ['R'+str(m['block'])]+[m[k] for k in ('qb','qe','rb','re','strand','cigar')]
            writer.writerow(fields)
    dump(a.output/'conflicts.json',conflicts); dump(a.output/'rejections.json',rejections)
    frozen=metrics(trace/'metrics.tsv')
    options={k:frozen[k] for k in ('k','min_match','max_edits','identity','terminal_window','terminal_identity')}
    manifest=dict(diagnosis=str(a.diagnosis.resolve()),graph=str(trace.resolve()),
        representative_conflicts=len(conflicts),rejected_candidates=len(rejections),query_tiles=len(queries),
        representatives_in_panel=len(targets),parameters=options,baseline_payload_sha256=originals,
        trace_sha256=sha(trace/'trace_search.tsv'),origins_sha256=sha(trace/'trace_origins.tsv'),
        panel_sha256=sha(a.output/'panel.fa'),requests_sha256=sha(a.output/'requests.tsv'),
        preparation_uses_pangraph_or_mummer=False,graph_updates=0,
        note='All record84 snapshot overlap rejections, generated before comparison annotation. 63728 is a coordinate-pair count.')
    dump(a.output/'manifest.json',manifest); print(json.dumps(manifest),flush=True)


def verify(a):
    manifest=json.loads((a.output/'manifest.json').read_text())
    require(sha(a.output/'panel.fa')==manifest['panel_sha256'] and sha(a.output/'requests.tsv')==manifest['requests_sha256'],
            'prepared inputs changed')
    require(not (a.output/'verified.tsv').exists(),'refuse existing direct results')
    command=[str(a.binary.resolve()),'--panel',str((a.output/'panel.fa').resolve()),
             '--requests',str((a.output/'requests.tsv').resolve()),'--output',str((a.output/'verified.tsv').resolve())]
    for name,value in manifest['parameters'].items(): command += ['--'+name.replace('_','-'),value]
    wall=execute(command,a.output,'direct_verification')
    # Independent reconstruction of every accepted bridge, including clipped
    # reverse intervals. No comparison tool participates in accepting a row.
    panel={h.split()[0]:s for h,s in fasta(a.output/'panel.fa')}; statuses=collections.Counter()
    verified=0
    with (a.output/'verified.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            statuses[row['status']]+=1
            if row['status'] not in ('accepted','reflexive'): continue
            ab,ae,bb,be=map(int,(row['ab'],row['ae'],row['bb'],row['be']))
            sequence=decode(panel[row['b']][bb:be],row['cigar'],'' if row['edits']=='.' else row['edits'])
            if row['reverse']=='1': sequence=rc(sequence)
            require(sequence==panel[row['a']][ab:ae],'independent bridge reconstruction failed')
            error=sum(int(n) for n,op in re.findall(r'(\d+)([=XID])',row['cigar']) if op!='=')
            require(error==int(row['distance']),'direct edit distance disagrees with CIGAR')
            verified+=1
    dump(a.output/'verification.json',dict(statuses=dict(statuses),reconstructed_verified_rows=verified,
         seconds=wall,binary_sha256=sha(a.binary),result_sha256=sha(a.output/'verified.tsv'),
         parameters=manifest['parameters'],comparison_tools_consulted=False,graph_updates=0))
    print(json.dumps(dict(statuses=statuses,seconds=wall)),flush=True)


def bridge_segments(row):
    # event_alignment maps query(A)->reference(B), including reverse query.
    return union(event_alignment(dict(qb=row['ab'],qe=row['ae'],rb=row['bb'],
        strand='-' if row['reverse']=='1' else '+',cigar=row['cigar']),1,0))


def lift_bridge(a_to_b,pa,pb,first,second):
    # Native maps are parent-column->original position. Compose first-position
    # ->parent A->parent B->second-position, and the other representative order.
    out=[]
    for bridge,x,y in ((a_to_b,pa,pb),(invert(a_to_b),pb,pa)):
        am=union(first.get(x,[])); bm=union(second.get(y,[]))
        if am and bm: out += compose(compose(invert(am),bridge),bm)
    return union(out)


def evaluation(a):
    require(not (a.output/'evaluation.json').exists(),'refuse existing evaluation')
    manifest=json.loads((a.output/'manifest.json').read_text())
    verified=json.loads((a.output/'verification.json').read_text())
    require(verified['result_sha256']==sha(a.output/'verified.tsv'),'direct results changed')
    native=mappings(a.native); first=native[FIRST]; second=native[SECOND]
    old=relation_segments(first,second)
    conflicts=json.loads((a.output/'conflicts.json').read_text())
    rejected=json.loads((a.output/'rejections.json').read_text())
    with (a.output/'verified.tsv').open() as f:
        results={r['id']:r for r in csv.DictReader(f,delimiter='\t')}
    require(len(results)==len(conflicts),'incomplete verification results')
    diagnosis=pathlib.Path(manifest['diagnosis'])
    differences=[]
    with gzip.open(diagnosis/'pangraph_only.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            differences.append(list(map(int,(r['first_start'],r['first_end'],r['strand'],r['second_offset']))))
    differences=union(differences)
    sequences=(next(fasta(diagnosis/'reference.fa'))[1],next(fasta(diagnosis/'query.fa'))[1])
    wga,_=delta_segments(diagnosis/'whole.delta',sequences)
    one,_=delta_segments(diagnosis/'one_to_one.stdout',sequences)
    ambiguous=multiple_targets(invert(wga))
    focus=[]; focus_by_rejected={}; supported_focus_by_rejected={}
    for r in rejected:
        event=r['event']; p=str(event['block'])
        query_to_parent=union(event_alignment(event,1,r['query_origin']['start']))
        relation=compose(invert(union(first.get(p,[]))),invert(query_to_parent))
        missing=intersect(relation,differences)
        focus += missing; focus_by_rejected[r['id']]=missing
        supported_focus_by_rejected[r['id']]=intersect(missing,wga)
    focus=union(focus)
    require(count(focus)==63728,'did not reproduce original 63728 coordinate-pair cohort')
    supported_focus=intersect(focus,wga)
    by_category=collections.defaultdict(list); all_edges=[]; projected_edges=[]; detail=[]
    dedup_keys=set(); accepted_keys=set(); input_pair_columns=output_pair_columns=0
    verified_source_columns=collections.defaultdict(list)
    for c in conflicts:
        r=results[c['id']]; pa,pb=str(c['a']['block']),str(c['b']['block'])
        a_map=union(event_alignment(c['a'],1,0)); b_map=union(event_alignment(c['b'],1,0))
        projected=compose(invert(a_map),b_map)
        projected_edges += lift_bridge(projected,pa,pb,first,second)
        require(count(projected)==int(r['shared_query_columns']),'C++/Python shared-query projection disagrees')
        key=(pa,pb,r['reverse'],r['projected_ab'],r['projected_ae'],r['projected_bb'],r['projected_be'])
        dedup_keys.add(key)
        start=c['query_origin']['start']; qlo,qhi=c['overlap']
        repeat_pairs=intersection([[qlo+start,qhi+start,1,0]],ambiguous)
        categories=['orientation_'+c['orientation'], 'partial_overlap' if c['partial_overlap'] else 'rejected_fully_covered',
                    'wga_multiple_partners' if repeat_pairs else 'no_wga_multiple_partner_evidence',
                    'same_parent' if c['same_parent'] else 'different_parents']
        focus_rejection=focus_by_rejected[c['rejected_id']]
        if focus_rejection: categories.append('prior_63728_cohort')
        new=[]; edge=[]
        if r['status']=='accepted':
            edge=bridge_segments(r); accepted_keys.add(key)
            input_pair_columns += int(r['shared_query_columns']); output_pair_columns+=count(edge)
            verified_source_columns[pa].extend([[lo,hi,1,0] for lo,hi,_,_ in edge])
            verified_source_columns[pb].extend([[lo,hi,1,0] for lo,hi,_,_ in invert(edge)])
            new=subtract(lift_bridge(edge,pa,pb,first,second),old)
            all_edges+=new
        new=union(new)
        restored=intersect(new,differences); restored_focus=intersect(new,focus)
        supported=intersect(restored,wga)
        detail.append(dict(id=c['id'],rejected_id=c['rejected_id'],status=r['status'],
            a=pa,b=pb,categories=categories,projected_shared_query_columns=int(r['shared_query_columns']),
            verified_reference_column_pairs=count(edge),query_overlap=qhi-qlo,
            multiple_partner_query_bases=repeat_pairs,source_rejection_pg_only_pairs=count(focus_rejection),
            source_rejection_mummer_supported_pg_only_pairs=count(supported_focus_by_rejected[c['rejected_id']]),
            added_original_pairs=count(new),pg_only_recovered=count(restored),
            mummer_supported_pg_only_recovered=count(supported),prior_63728_recovered=count(restored_focus)))
        for category in categories: by_category[category].append((c,r,new))
    added=union(all_edges); projected_added=subtract(union(projected_edges),old)
    restored=intersect(added,differences); recovered_focus=intersect(added,focus)
    supported_recovery=intersect(restored,wga); supported_focus_recovery=intersect(recovered_focus,wga)
    def stats(group):
        cs=[c for c,_,_ in group]; rs=[r for _,r,_ in group]; segments=union([s for _,_,new in group for s in new])
        recover=intersect(segments,differences)
        return dict(conflict_pairs=len(cs),rejected_candidates=len({c['rejected_id'] for c in cs}),
            status_counts=dict(collections.Counter(r['status'] for r in rs)),
            projected_shared_columns_sum=sum(int(r['shared_query_columns']) for r in rs),
            verified_column_pairs_sum=sum(count(bridge_segments(r)) for r in rs if r['status']=='accepted'),
            added_original_pairs=count(segments),pg_only_recovered=count(recover),
            mummer_supported_pg_only_recovered=count(intersect(recover,wga)),
            prior_63728_recovered=count(intersect(segments,focus)))
    report=dict(all_conflicts=stats(by_category['orientation_same']+by_category['orientation_reverse']),
        categories={k:stats(v) for k,v in by_category.items()},
        unique_projected_interval_pairs=len(dedup_keys),unique_accepted_projected_intervals=len(accepted_keys),
        distinct_verified_representative_positions=sum(count(union(v)) for v in verified_source_columns.values()),
        prior_overlap_coordinate_pairs=count(focus),prior_overlap_mummer_supported=count(supported_focus),
        prior_overlap_restored=count(recovered_focus),prior_overlap_mummer_supported_restored=count(supported_focus_recovery),
        pg_only_total=count(differences),pg_only_mummer_supported=count(intersect(differences,wga)),
        pg_only_restored=count(restored),pg_only_mummer_supported_restored=count(supported_recovery),
        pg_only_one_to_one_supported_restored=count(intersect(restored,one)),
        added_original_pairs=count(added),added_pairs_mummer_supported=count(intersect(added,wga)),
        added_pairs_without_mummer_support=count(subtract(added,wga)),
        unchecked_projection_pg_only_potential=count(intersect(projected_added,differences)),
        unchecked_projection_focus_potential=count(intersect(projected_added,focus)),
        original_pangraph_common_pairs=3978219,pangraph_coordinate_pairs=4814810,
        diagnostic_one_hop_pangraph_coverage=(3978219+count(restored))/4814810,
        acceptance_uses_comparison_tools=False,graph_changed=False,transitive_closure_used=False,
        scope='One-hop projection through directly verified representative intervals, on ED1a/FORC_028 only. Not a rebuilt graph or accuracy score. Categories are nonexclusive; orientation is relative to stored representatives, not necessarily a biological inversion.',
        repeat_note='Multiple distinct WGA partners on the bridging query interval are ambiguity evidence, not certified repeat-copy errors.',
        source_coordinate_adapter_sha256=sha(pathlib.Path(__file__).parent/'real_graph_compare.py'))
    dump(a.output/'evaluation.json',report); dump(a.output/'conflict_evaluation.json',detail)
    for name,segments in [('overlap_focus',focus),('verified_one_hop_added',added),('verified_pg_only_recovered',restored),
                          ('verified_focus_recovered',recovered_focus),('unverified_projection_added',projected_added)]:
        with gzip.open(a.output/(name+'.tsv.gz'),'wt',compresslevel=1) as f:
            writer=csv.writer(f,delimiter='\t'); writer.writerow(['first_start','first_end','strand','second_offset']); writer.writerows(segments)
    print(json.dumps(report),flush=True)


def scalar_cigar(row):
    """Independent per-column oracle; deliberately no span/projection helpers."""
    reverse=row['strand']=='-'
    q=int(row['qe'])-1 if reverse else int(row['qb']); r=int(row['rb'])
    direction=-1 if reverse else 1; pairs={}
    for size,op in re.findall(r'(\d+)([=XID])',row['cigar']):
        for _ in range(int(size)):
            if op in '=X': pairs[q]=r
            if op!='D': q+=direction
            if op!='I': r+=1
    require(q==(int(row['qb'])-1 if reverse else int(row['qe'])) and r==int(row['re']),
            'scalar CIGAR consumption failed')
    return pairs


def points(segments):
    return {(x,s*x+off) for lo,hi,s,off in segments for x in range(lo,hi)}


def audit(a):
    require(not (a.output/'audit.json').exists(),'refuse existing audit')
    started=time.monotonic()
    conflicts=json.loads((a.output/'conflicts.json').read_text())
    with (a.output/'verified.tsv').open() as f:
        results={r['id']:r for r in csv.DictReader(f,delimiter='\t')}
    native=mappings(a.native); first=native[FIRST]; second=native[SECOND]
    report=json.loads((a.output/'evaluation.json').read_text())
    added_lift=set(); column_pairs=collections.defaultdict(set)
    accepted=trimmed=alignments=shared_columns=0
    for c in conflicts:
        r=results[c['id']]; am=scalar_cigar(c['a']); bm=scalar_cigar(c['b'])
        projected={(am[q],bm[q]) for q in am.keys() & bm.keys()}
        require(len(projected)==int(r['shared_query_columns']),'scalar shared-column mismatch')
        require(projected==points(compose(invert(union(event_alignment(c['a'],1,0))),
                                          union(event_alignment(c['b'],1,0)))), 'scalar projection mismatch')
        shared_columns+=len(projected); alignments+=int(r['alignment_calls'])
        if projected:
            bounds=(min(x for x,_ in projected),max(x for x,_ in projected)+1,
                    min(y for _,y in projected),max(y for _,y in projected)+1)
            require(bounds==tuple(int(r[k]) for k in ('projected_ab','projected_ae','projected_bb','projected_be')),
                    'scalar projected-boundary mismatch')
        if r['status']!='accepted': continue
        accepted+=1; trimmed+=int(r['terminal_trimmed'])
        edge=set(scalar_cigar(dict(qb=r['ab'],qe=r['ae'],rb=r['bb'],re=r['be'],
                                  strand='-' if r['reverse']=='1' else '+',cigar=r['cigar'])).items())
        require(edge==points(bridge_segments(r)),'scalar direct alignment mismatch')
        pa,pb=str(c['a']['block']),str(c['b']['block'])
        # Canonical unordered representative pair + exact reference coordinates.
        key=(pa,pb) if int(pa)<=int(pb) else (pb,pa)
        column_pairs[key].update(edge if key==(pa,pb) else {(y,x) for x,y in edge})
        lifted=set()
        for x,y in edge:
            for p1,pos1,p2,pos2 in ((pa,x,pb,y),(pb,y,pa,x)):
                aa={s*pos1+off for lo,hi,s,off in first.get(p1,[]) if lo<=pos1<hi}
                bb={s*pos2+off for lo,hi,s,off in second.get(p2,[]) if lo<=pos2<hi}
                lifted.update((i,j) for i in aa for j in bb)
        require(lifted==points(lift_bridge(bridge_segments(r),pa,pb,first,second)),
                'scalar original-coordinate lift mismatch')
        added_lift.update(lifted)
    # Check every lifted original pair against existing relation runs without
    # expanding the entire multi-megabase graph relation into Python tuples.
    old=relation_segments(first,second)
    added={pair for pair in added_lift if not any(lo<=pair[0]<hi and s*pair[0]+off==pair[1]
                                                for lo,hi,s,off in old)}
    with gzip.open(a.output/'verified_one_hop_added.tsv.gz','rt') as f:
        encoded=[list(map(int,(r['first_start'],r['first_end'],r['strand'],r['second_offset'])))
                 for r in csv.DictReader(f,delimiter='\t')]
    require(added==points(encoded) and len(added)==count(encoded)==report['added_original_pairs'],
            'scalar global union/difference mismatch')
    # Also detect any cross-diagonal duplicate coordinate pairs in reported sets.
    checked={}
    for name in ('overlap_focus','verified_pg_only_recovered','verified_focus_recovered','unverified_projection_added'):
        with gzip.open(a.output/(name+'.tsv.gz'),'rt') as f:
            segments=[list(map(int,(r['first_start'],r['first_end'],r['strand'],r['second_offset'])))
                      for r in csv.DictReader(f,delimiter='\t')]
        require(len(points(segments))==count(segments),'cross-diagonal duplicate in '+name)
        checked[name]=count(segments)
    result=dict(all_conflicts_scalar_projection_checked=len(conflicts),accepted_scalar_lift_checked=accepted,
        shared_query_columns=shared_columns,distinct_unordered_representative_pairs=len(column_pairs),
        distinct_direct_representative_coordinate_pairs=sum(len(v) for v in column_pairs.values()),
        accepted_terminal_trimmed=trimmed,alignment_calls=alignments,
        added_original_pairs_scalar_verified=len(added),coordinate_sets_no_cross_diagonal_duplicates=checked,
        native_coordinates_sha256=sha(a.native/'coordinates.json.gz'),
        seconds=time.monotonic()-started,graph_updates=0,biological_simulation_used=False)
    dump(a.output/'audit.json',result); print(json.dumps(result),flush=True)


def finalize(a):
    require(not (a.output/'completion.json').exists(),'refuse existing completion')
    documents={name:json.loads((a.output/(name+'.json')).read_text()) for name in
               ('manifest','verification','evaluation','audit')}
    manifest=documents['manifest']; graph=pathlib.Path(manifest['graph'])
    for filename,expected in manifest['baseline_payload_sha256'].items():
        require(payload_sha(graph/filename)==expected,'baseline graph changed')
    require(sha(graph/'trace_search.tsv')==manifest['trace_sha256'] and
            sha(graph/'trace_origins.tsv')==manifest['origins_sha256'],'source traces changed')
    require(sha(a.binary)==documents['verification']['binary_sha256'],'verification binary changed')
    require(sha(a.output/'verified.tsv')==documents['verification']['result_sha256'],'verification output changed')
    require(sha(a.output/'panel.fa')==manifest['panel_sha256'] and
            sha(a.output/'requests.tsv')==manifest['requests_sha256'],'prepared input changed')
    here=pathlib.Path(__file__).resolve().parent; root=here.parents[1]
    source=a.output/'analysis_source'; source.mkdir()
    paths=[here/name for name in ('real_bridge_diagnose.py','bridge_probe_main.cpp','test_real_bridge_diagnose.py',
           'real_pair_diagnose.py','real_pair_trace_analysis.py','real_graph_compare.py','external_benchmark.py')]
    paths += [root/'src'/name for name in ('block_graph.cpp','block_graph.h','block_graph_bridge_probe.inc',
              'block_graph_projection.h','block_graph_terminal.h','block_graph_coalesce.inc',
              'block_graph_sketch.cpp','block_graph_sketch.h','block_graph_index.h')]
    paths += [root/'CMakeLists.txt']
    for path in paths: shutil.copy2(path,source/path.name)
    diagnosis=pathlib.Path(manifest['diagnosis'])
    documents.update(complete=True,baseline_graph_payload_unchanged=True,
        production_matching_rules_changed=False,graph_updates=0,simulated_or_stress_data_used=False,
        source_sha256={p.name:sha(p) for p in source.iterdir()},
        evaluation_input_sha256={name:sha(diagnosis/name) for name in
            ('pangraph_only.tsv.gz','whole.delta','one_to_one.stdout','reference.fa','query.fa')},
        artifacts_sha256={p.name:sha(p) for p in a.output.iterdir() if p.is_file()},
        interpretation='Offline single-edge diagnostic only. No graph update, unchecked transitive closure, or biological accuracy claim.')
    dump(a.output/'completion.json',documents)
    print('Completed offline bridge diagnostic; graph_updates=0',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','verify','evaluate','audit','finalize'])
    p.add_argument('--output',type=pathlib.Path,required=True)
    p.add_argument('--diagnosis',type=pathlib.Path)
    p.add_argument('--binary',type=pathlib.Path)
    p.add_argument('--native',type=pathlib.Path)
    a=p.parse_args()
    for name in dict(prepare=['diagnosis'],verify=['binary'],evaluate=['native'],audit=['native'],finalize=['binary'])[a.action]:
        if getattr(a,name) is None: p.error('--'+name+' is required for '+a.action)
    {'prepare':prepare,'verify':verify,'evaluate':evaluation,'audit':audit,'finalize':finalize}[a.action](a)
