"""Real-pair remainder stratification and historical-snapshot shadow injection.

MUMmer is independent evidence, never truth. No injected result enters a graph.
Categories count exact original-coordinate pairs, not alignment rows.
"""
import argparse
import bisect
import collections
import csv
import gzip
import json
import pathlib
import re
import shutil
import time
from external_benchmark import dump, fasta, legacy_command, sha
from real_graph_compare import require, relation_segments
from real_pair_diagnose import FIRST, SECOND, union, subtract, multiple_targets, delta_segments, mappings, execute
from real_bridge_diagnose import count, intersect, compose, invert, payload_sha, points, decode, load_representatives
from external_benchmark import rc
from real_pair_trace_analysis import event_alignment, position_spans


def read_pairs(path):
    with gzip.open(path,'rt') as f:
        return union([list(map(int,(r['first_start'],r['first_end'],r['strand'],r['second_offset'])))
                      for r in csv.DictReader(f,delimiter='\t')])


def write_pairs(path,segments):
    with gzip.open(path,'wt',compresslevel=1) as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['first_start','first_end','strand','second_offset']);w.writerows(segments)


def alignment_blocks(path,stats):
    """Read each delta block, retaining long consecutive indels separately."""
    lines=iter(path.read_text().splitlines());next(lines);require(next(lines)=='NUCMER','wrong delta')
    result=[]
    for line in lines:
        if not line or line.startswith('>'): continue
        r0,r1,q0,q1,errors,_,_=map(int,line.split())
        direction=1 if q0<=q1 else -1; r=r0-1;q=q0-1;segments=[];gaps=[]
        while True:
            d=int(next(lines))
            if not d: break
            n=abs(d)-1
            if n: segments.append([r,r+n,direction,q-direction*r])
            r+=n;q+=direction*n
            op='D' if d>0 else 'I'
            if n==0 and gaps and gaps[-1]['op']==op:
                gaps[-1]['length']+=1
            else: gaps.append(dict(reference=r,query=q,op=op,length=1))
            if d>0:r+=1
            else:q+=direction
        n=r1-r
        if n:segments.append([r,r+n,direction,q-direction*r])
        st=dict(stats[len(result)]);require(st['edit_distance']==errors,'delta stats mismatch')
        length=min(r1-r0+1,abs(q1-q0)+1)
        unit_identity=1-errors/max(r1-r0+1,abs(q1-q0)+1)
        st.update(id=len(result),segments=union(segments),gap_runs=gaps,min_span=length,
                  unit_identity=unit_identity,max_gap=max((g['length'] for g in gaps),default=0))
        result.append(st)
    require(len(result)==len(stats),'delta block count mismatch')
    return result


def mask_pairs(segments,first_mask,second_mask):
    return union(compose(first_mask,segments)+compose(segments,second_mask))


def near_boundaries(boundaries,length,radius=5):
    return union([[max(0,b-radius),min(length,b+radius),1,0] for b in boundaries
                  if max(0,b-radius)<min(length,b+radius)])


def monotone_groups(segments):
    """Separate non-monotone/repeated reference visits; retain ordinary indels."""
    groups=[]
    for seg in union(segments):
        lo,hi,s,off=seg
        if groups:
            a,b,t,c=groups[-1][-1]
            if s==t and lo>=b and s*(s*lo+off-(t*(b-1)+c))>0:
                groups[-1].append(seg);continue
        groups.append([seg])
    return groups


def prepare(a):
    require(not a.output.exists(),'refuse existing experiment directory')
    diagnosis=a.diagnosis; graph=diagnosis/'trace_graph'
    baseline=json.loads((diagnosis/'trace_equivalence.json').read_text())['decompressed_payloads_identical']
    require({n:payload_sha(graph/n) for n in baseline}==baseline,'frozen graph changed')
    native=mappings(a.native); first=native[FIRST]; second=native[SECOND]
    pg_only=read_pairs(diagnosis/'pangraph_only.tsv.gz')
    recovered=read_pairs(a.bridge/'verified_pg_only_recovered.tsv.gz')
    remaining=subtract(pg_only,recovered)
    require(count(remaining)==781225,'unexpected frozen remainder')
    seqs=[next(fasta(diagnosis/n))[1] for n in ('reference.fa','query.fa')]
    wga,stats=delta_segments(diagnosis/'whole.delta',seqs)
    blocks=alignment_blocks(diagnosis/'whole.delta',stats)
    require(union([s for b in blocks for s in b['segments']])==wga,'delta parsing differs')
    supported=intersect(remaining,wga)
    short=union([s for b in blocks if b['min_span']<128 for s in b['segments']])
    long=union([s for b in blocks if b['min_span']>=128 for s in b['segments']])
    high=union([s for b in blocks if b['min_span']>=128 and b['unit_identity']>=.95 for s in b['segments']])
    ma,mb=multiple_targets(wga),multiple_targets(invert(wga))
    ambiguous=mask_pairs(remaining,ma,mb)
    unique_high=subtract(intersect(remaining,high),ambiguous)
    primary={
        'no_mummer_exact_coordinate_support':subtract(remaining,supported),
        'only_short_alignment_support':subtract(supported,long),
        'long_support_but_no_high_identity_support':subtract(intersect(remaining,long),high),
        'long_high_identity_multiple_partners':intersect(intersect(remaining,high),ambiguous),
        'long_high_identity_unique_both_sides':unique_high}
    require(sum(count(v) for v in primary.values())==count(remaining),'stratification not a partition')
    tiles={16:[],84:[]}
    with (graph/'trace_origins.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            c=int(r['contig'])
            if r['node'].startswith('T') and c in tiles:
                require(r['strand']=='+','unexpected reversed query task')
                tiles[c].append((int(r['start']),int(r['end']),r['node']))
    for v in tiles.values():v.sort()
    cuts=collections.defaultdict(set)
    for h,_ in fasta(graph/'blocks.fa.gz'):
        _,p,span=h.split();cuts[p.split('=')[1]].update(map(int,span.split('=')[1].split(':')))
    bounds=[]
    for record in (FIRST,SECOND):
        found=set()
        for p,runs in native[record].items():
            cc=sorted(cuts[p])
            for lo,hi,s,off in runs:
                for x in cc[bisect.bisect_left(cc,lo):bisect.bisect_right(cc,hi)]:
                    found.add(x+off if s==1 else off-x+1)
        bounds.append(found)
    cross={
        'any_short_alignment_support':intersect(remaining,short),
        'multiple_partners_either_side':ambiguous,
        'reverse_alignment_support':intersect(remaining,union([s for b in blocks if b['strand']==-1 for s in b['segments']])),
        'alignment_contains_gap_run_ge50':intersect(remaining,union([s for b in blocks if b['max_gap']>=50 for s in b['segments']])),
        'within_5bp_final_block_boundary':mask_pairs(remaining,*[near_boundaries(b,len(s)) for b,s in zip(bounds,seqs)]),
        'within_5bp_working_tile_boundary':mask_pairs(remaining,*[near_boundaries({x for lo,hi,_ in tiles[c] for x in (lo,hi)},len(s))
                                                               for c,s in zip((16,84),seqs)]),
        'full_alignment_exceeds_128_edits':intersect(remaining,union([s for b in blocks if b['edit_distance']>128 for s in b['segments']]))}
    # A boundary-only difference run is a representation flag, not proof that
    # boundary trimming caused the difference or that the homolog is short.
    boundary=cross['within_5bp_final_block_boundary']
    cross['entire_difference_run_within_boundary_mask']=union([s for s in remaining if not subtract([s],boundary)])
    a.output.mkdir(parents=True)
    write_pairs(a.output/'remaining.tsv.gz',remaining)
    write_pairs(a.output/'unique_high_quality.tsv.gz',unique_high)
    for name,segments in primary.items():write_pairs(a.output/(name+'.tsv.gz'),segments)
    rows=[]
    for b in blocks:
        n=count(intersect(remaining,b['segments']))
        if n:rows.append({k:v for k,v in b.items() if k not in ('segments','gap_runs')}|dict(remaining_pairs=n))
    dump(a.output/'supporting_alignments.json',rows)
    # Use full supporting alignment context, not the small difference run,
    # to derive representative intervals clipped only at actual task/parent limits.
    requests=[]; covered=[]; qtiles=tiles[84]
    for b in blocks:
        desired=intersect(unique_high,b['segments'])
        if not desired or b['min_span']<128 or b['unit_identity']<.95:continue
        q_to_x=invert(b['segments'])
        for parent,parent_map in first.items():
            context=compose(q_to_x,invert(union(parent_map)))
            if not context:continue
            for tl,th,task in qtiles:
                clipped=compose([[tl,th,1,0]],context)
                if not clipped:continue
                for group in monotone_groups(clipped):
                    original=compose(invert(union(parent_map)),invert(group))
                    expected=intersect(desired,original)
                    if not expected:continue
                    lo=min(s[0] for s in group);hi=max(s[1] for s in group)
                    rev=group[0][2]<0;ref=invert(group)
                    rb=min(s[0] for s in ref);re_=max(s[1] for s in ref)
                    req=dict(id='case_'+str(len(requests)),task=task,target=int(parent),
                        qb=lo-tl,qe=hi-tl,rb=rb,re=re_,reverse=rev,task_start=tl,task_end=th,
                        alignment_id=b['id'],expected=expected,
                        expected_query_parent=compose(invert(expected),invert(union(parent_map))))
                    requests.append(req);covered+=expected
    require(len(requests)<=10000,'too many requests for bounded snapshot diagnosis')
    covered=union(covered)
    dump(a.output/'cases.json',requests)
    with (a.output/'requests.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['id','task','target','qb','qe','rb','re','reverse'])
        for r in requests:w.writerow([r[k] for k in ('id','task','target','qb','qe','rb','re')]+[int(r['reverse'])])
    partition={k:count(v) for k,v in primary.items()}
    report=dict(remaining_pairs=count(remaining),removed_verified_one_hop_pairs=count(recovered),
        supported_remaining_pairs=count(supported),exclusive_partition=partition,
        overlapping_attributes={k:count(v) for k,v in cross.items()},
        unique_high_quality_attribute_cross={k:count(intersect(unique_high,v)) for k,v in cross.items()},
        probe_cases=len(requests),probe_query_tasks=len({r['task'] for r in requests}),
        unique_hq_with_projectable_target=count(intersect(unique_high,covered)),
        unique_hq_without_projectable_target=count(subtract(unique_high,covered)),
        baseline_payload_sha256=baseline,diagnosis=str(diagnosis.resolve()),native=str(a.native.resolve()),
        bridge=str(a.bridge.resolve()),requests_sha256=sha(a.output/'requests.tsv'),
        parameters=dict(min_match=128,identity=.95,max_edits=128,long_gap=50,boundary_radius=5),
        definition='High quality means at least one full MUMmer alignment has min(span)>=128 and 1-edit_distance/max(spans)>=0.95. Uniqueness counts distinct exact WGA partners on both sides. Attributes overlap and are not causal labels. Full-alignment identity does not imply local representative acceptance; reverse orientation is not an inversion call.',
        comparison_ground_truth=False,production_graph_mutated=False)
    dump(a.output/'stratification.json',report);print(json.dumps(report),flush=True)


def run(a):
    require(not (a.output/'shadow_graph').exists(),'refuse existing shadow run')
    source=json.loads((a.source.parent/'build/command.json').read_text())
    source[0]=str(a.binary.resolve());source[source.index('-o')+1]=str((a.output/'shadow_graph').resolve())
    source+=['--snapshot-probe',str((a.output/'requests.tsv').resolve())]
    source=legacy_command(source)
    seconds=execute(source,a.output,'snapshot_probe')
    expected=json.loads((a.output/'stratification.json').read_text())['baseline_payload_sha256']
    for n,h in expected.items():
        require(payload_sha(a.output/'shadow_graph'/n)==h==payload_sha(a.source/n),'shadow diagnostics changed baseline graph')
    dump(a.output/'run.json',dict(seconds=seconds,binary_sha256=sha(a.binary),graph_payload_unchanged=expected,
         full_historical_index=True,graph_updates_from_probes=0,performance_measurement=False))


def evaluate(a):
    require(not (a.output/'injection.json').exists(),'refuse existing injection evaluation')
    strat=json.loads((a.output/'stratification.json').read_text())
    require(json.loads((a.output/'run.json').read_text())['graph_updates_from_probes']==0,'invalid shadow run')
    native=mappings(pathlib.Path(strat['native']));first=native[FIRST]
    cases={r['id']:r for r in json.loads((a.output/'cases.json').read_text())}
    query_to_first={p:invert(union(v)) for p,v in first.items()}
    stages=collections.defaultdict(list); by_case=collections.defaultdict(lambda:collections.defaultdict(list))
    status=collections.Counter();seen=set(); raw_before=collections.defaultdict(list);raw_after=collections.defaultdict(list)
    def original(row,case):
        if row['block']=='.' or row['cigar']=='.':return []
        projection=union(event_alignment(row,1,case['task_start']))
        return compose(query_to_first.get(row['block'],[]),invert(projection))
    def add(label,row,case):
        found=intersect(original(row,case),case['expected'])
        stages[label].extend(found);by_case[case['id']][label].extend(found)
    graph=a.output/'shadow_graph'
    with (graph/'snapshot_probe.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            c=cases[row['id']];seen.add(c['id']);mode=row['mode'];state=row['status']
            status[mode+':'+state]+=1
            if mode in ('normal','forced') and state=='selected':add(mode+'_selected',row,c)
            elif mode in ('forced_split','direct_split'):add(mode,row,c)
            elif mode=='direct':
                if state=='aligned':
                    add('direct_aligned_exact_coordinates',row,c)
                    stages['direct_alignment_passed_interval'].extend(c['expected'])
                    by_case[c['id']]['direct_alignment_passed_interval'].extend(c['expected'])
                else:
                    stages['direct_'+state].extend(c['expected'])
                    by_case[c['id']]['direct_'+state].extend(c['expected'])
            elif mode=='direct_append':add('direct_append_'+state,row,c)
            if row['block']!='.' and mode in ('forced','forced_split','direct_append','direct_split'):
                relation=union(event_alignment(row,1,c['task_start']))
                key=c['id'],row['block'],'forced' if mode.startswith('forced') else 'direct'
                if mode in ('forced_split','direct_split'):raw_after[key]+=relation
                elif state=='selected':raw_before[key]+=relation
    require(seen==cases.keys(),'not all cases returned')
    for key,value in raw_before.items():
        require(union(value)==union(raw_after[key]),'shadow split changed canonical coordinates')
    require(set(raw_before)==set(raw_after),'split emitted missing/extra mappings')
    # Full preselection alignment evidence, including both sparse and dense stages.
    with (graph/'snapshot_probe_events.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            stage=row['stage']
            if stage in ('aligned','rescue_attempt_aligned','exact','rescue_attempt_exact'):
                add(row['mode']+'_aligned',row,cases[row['id']])
    stages={k:union(v) for k,v in stages.items()}
    require(not stages.get('normal_selected'),'baseline selected missing pairs unexpectedly')
    require(stages.get('forced_selected',[])==stages.get('forced_split',[]),'forced split lost expected positions')
    require(stages.get('direct_append_selected',[])==stages.get('direct_split',[]),'direct split lost expected positions')
    unique=read_pairs(a.output/'unique_high_quality.tsv.gz')
    covered=union([s for c in cases.values() for s in c['expected']])
    todo=covered;partition={}
    # Union over all contexts first. The first successful evidence is a
    # counterfactual diagnostic, not a unique biological cause attribution.
    for label,source in (
        ('forced_candidate_selected_and_split','forced_split'),
        ('forced_alignment_found_but_not_selected','forced_aligned'),
        ('direct_interval_recovers_but_forced_search_does_not','direct_aligned_exact_coordinates'),
        ('direct_alignment_passes_but_requested_coordinates_absent','direct_alignment_passed_interval'),
        ('projected_context_shorter_than_128','direct_interval_short'),
        ('direct_terminal_rejected','direct_terminal_rejected'),
        ('direct_edit_budget_rejected','direct_alignment_rejected')):
        matched=intersect(todo,stages.get(source,[]));partition[label]=count(matched);todo=subtract(todo,matched)
    require(not todo,'unclassified shadow positions')
    partition['no_ED1a_reference_column']=count(subtract(unique,covered))
    require(sum(partition.values())==count(unique),'injection partition incomplete')
    direct_only=subtract(stages.get('direct_aligned_exact_coordinates',[]),stages.get('forced_aligned',[]))
    detail=[]
    for id,c in cases.items():
        detail.append(dict(id=id,task=c['task'],target=c['target'],alignment_id=c['alignment_id'],
            projected_query_length=c['qe']-c['qb'],projected_reference_length=c['re']-c['rb'],
            expected_pairs=count(c['expected']),recovered={k:count(union(v)) for k,v in by_case[id].items()}))
    report=dict(unique_high_quality_pairs=count(unique),projectable_pairs=count(covered),cases=len(cases),
        exclusive_earliest_counterfactual_evidence=partition,
        nonexclusive_stage_recovered={k:count(v) for k,v in stages.items()},
        direct_only_that_survive_append_conflicts=count(intersect(direct_only,stages.get('direct_split',[]))),
        direct_only_that_overlap_baseline_selection=count(intersect(direct_only,stages.get('direct_append_overlap_rejected',[]))),
        row_status_counts=dict(status),normal_snapshot_replay_equal_to_actual=True,
        canonical_mapping_split_equivalence_checked=len(raw_before),shadow_split_coordinate_loss=0,
        full_graph_rebuilt_with_injected_results=False,production_graph_unchanged=True,
        caveat='Candidate injection uses the actual historical index including member-variant postings and normal ranking/rescue/conflict selection. Direct intervals are appended after baseline selections, not assigned an invented chain rank. Split checks run production splitOccurrence on copied cuts; no injected graph, new representatives, or cross-case transitive closure is constructed. Whole-alignment WGA properties are evidence, not truth or local acceptance guarantees.')
    dump(a.output/'injection.json',report);dump(a.output/'injection_cases.json',detail)
    for k,v in stages.items():write_pairs(a.output/('stage_'+k+'.tsv.gz'),v)
    print(json.dumps(report),flush=True)


def audit(a):
    require(not (a.output/'audit.json').exists(),'refuse existing audit')
    started=time.monotonic();strat=json.loads((a.output/'stratification.json').read_text())
    cases={r['id']:r for r in json.loads((a.output/'cases.json').read_text())}
    diagnosis=pathlib.Path(strat['diagnosis']);native=mappings(pathlib.Path(strat['native']))
    parents=load_representatives(a.output/'shadow_graph')
    query=next(fasta(diagnosis/'query.fa'))[1]
    remaining=points(read_pairs(a.output/'remaining.tsv.gz'));classified=set();sizes={}
    for k,n in strat['exclusive_partition'].items():
        actual=points(read_pairs(a.output/(k+'.tsv.gz')))
        require(len(actual)==n and not (actual & classified),'category count/overlap mismatch')
        classified.update(actual);sizes[k]=len(actual)
    require(classified==remaining,'category partition differs from scalar pair set')
    covered=set().union(*(points(c['expected']) for c in cases.values()))
    require(len(covered)==strat['unique_hq_with_projectable_target'],'case union mismatch')
    statuses={};checked=0;features=collections.defaultdict(list)
    with (a.output/'shadow_graph'/'snapshot_probe.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            c=cases[r['id']]
            if r['mode']=='direct':statuses[r['id']]=r['status']
            if r['cigar']=='.':continue
            qb,qe,rb,re_=map(int,(r['qb'],r['qe'],r['rb'],r['re']))
            seq=decode(parents[r['block']][rb:re_],r['cigar'],'' if r['edits']=='.' else r['edits'])
            if r['strand']=='-':seq=rc(seq)
            require(seq==query[c['task_start']+qb:c['task_start']+qe],'independent shadow DNA reconstruction failed')
            checked+=1
    for c in cases.values():
        qn,rn=c['qe']-c['qb'],c['re']-c['rb'];budget=min(128,int(.05*max(qn,rn)+1e-9))
        state=statuses[c['id']]
        if state=='interval_short':
            labels=[]
            if c['task_end']-c['task_start']<128:labels.append('whole_query_tile_short')
            if len(parents[str(c['target'])])<128:labels.append('whole_target_representative_short')
            if not labels:labels.append('clipped_context_short_despite_both_full_units_long')
            for label in labels:features[label]+=c['expected']
        if state=='alignment_rejected':
            features['length_difference_exceeds_edit_budget' if abs(qn-rn)>budget else
                     'length_difference_fits_but_alignment_exceeds_budget']+=c['expected']
            if .05*max(qn,rn)>=129:features['128_cap_is_binding_on_failed_context']+=c['expected']
    stage_report=json.loads((a.output/'injection.json').read_text())
    stage_checked={}
    for name,n in stage_report['nonexclusive_stage_recovered'].items():
        segments=read_pairs(a.output/('stage_'+name+'.tsv.gz'))
        require(len(points(segments))==count(segments)==n,'stage double-counts exact pairs')
        stage_checked[name]=n
    sequences=(next(fasta(diagnosis/'reference.fa'))[1],query)
    wga,_=delta_segments(diagnosis/'whole.delta',sequences)
    remaining_runs=read_pairs(a.output/'remaining.tsv.gz')
    first_multi=compose(multiple_targets(wga),remaining_runs)
    second_multi=compose(remaining_runs,multiple_targets(invert(wga)))
    repeat_sides=dict(first_side_only=count(subtract(first_multi,second_multi)),
                      second_side_only=count(subtract(second_multi,first_multi)),
                      both_sides=count(intersect(first_multi,second_multi)),
                      either_side=count(union(first_multi+second_multi)))
    require(repeat_sides['either_side']==strat['overlapping_attributes']['multiple_partners_either_side'],
            'repeat side accounting mismatch')
    # Earliest partition gives priority to successful contexts; failure attributes
    # below are nonexclusive and do not replace that partition.
    result=dict(scalar_partition=sizes,scalar_case_coverage=len(covered),
        independently_reconstructed_shadow_rows=checked,stage_scalar_counts=stage_checked,
        multiple_partner_sides=repeat_sides,
        failure_context_attributes_nonexclusive={k:count(union(v)) for k,v in features.items()},
        diagnostic_requests_sha256=sha(a.output/'requests.tsv'),
        native_coordinates_sha256=sha(pathlib.Path(strat['native'])/'coordinates.json.gz'),
        seconds=time.monotonic()-started,no_biological_simulation=True)
    dump(a.output/'audit.json',result);print(json.dumps(result),flush=True)


def finalize(a):
    require(not (a.output/'completion.json').exists(),'refuse existing completion')
    result={name:json.loads((a.output/(name+'.json')).read_text()) for name in
            ('stratification','run','injection','audit')}
    require(sha(a.binary)==result['run']['binary_sha256'],'binary changed')
    require(sha(a.output/'requests.tsv')==result['stratification']['requests_sha256'],'requests changed')
    for name,h in result['run']['graph_payload_unchanged'].items():
        require(payload_sha(a.output/'shadow_graph'/name)==payload_sha(a.source/name)==h,'baseline payload changed')
    here=pathlib.Path(__file__).resolve().parent;root=here.parents[1]
    dest=a.output/'analysis_source';dest.mkdir()
    scripts=['real_remaining_diagnose.py','test_real_remaining_diagnose.py','real_bridge_diagnose.py',
             'real_pair_diagnose.py','real_pair_trace_analysis.py','real_graph_compare.py','external_benchmark.py']
    sources=['block_graph.cpp','block_graph.h','block_graph_main.cpp','block_graph_snapshot_probe.inc',
             'block_graph_bridge_probe.inc','block_graph_coalesce.inc','block_graph_projection.h',
             'block_graph_terminal.h','block_graph_index.h','block_graph_sketch.cpp','block_graph_sketch.h']
    for path in [here/n for n in scripts]+[root/'src'/n for n in sources]+[root/'CMakeLists.txt']:
        shutil.copy2(path,dest/path.name)
    diagnosis=pathlib.Path(result['stratification']['diagnosis'])
    result.update(complete=True,production_graph_unchanged=True,simulated_or_stress_data_used=False,
        source_sha256={p.name:sha(p) for p in dest.iterdir()},
        artifacts_sha256={p.name:sha(p) for p in a.output.iterdir() if p.is_file()},
        source_evidence_sha256={n:sha(diagnosis/n) for n in ('whole.delta','pangraph_only.tsv.gz','reference.fa','query.fa')},
        diagnostic_outputs_sha256={n:sha(a.output/'shadow_graph'/n) for n in ('snapshot_probe.tsv','snapshot_probe_events.tsv')},
        note='Only original real100 and its worst pair. Offline bridge recovery was subtracted for diagnostic stratification, not written to the baseline graph. Stage injections are independent shadow queries, not a new graph or a precision/recall evaluation.')
    dump(a.output/'completion.json',result);print('Completed real remainder / historical snapshot diagnostic',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','run','evaluate','audit','finalize'])
    p.add_argument('--output',type=pathlib.Path,required=True)
    for name in ('diagnosis','bridge','native','source','binary'):p.add_argument('--'+name,type=pathlib.Path)
    a=p.parse_args()
    for name in dict(prepare=['diagnosis','bridge','native'],run=['source','binary'],evaluate=[],audit=[],finalize=['source','binary'])[a.action]:
        if getattr(a,name) is None:p.error('--'+name+' is required')
    {'prepare':prepare,'run':run,'evaluate':evaluate,'audit':audit,'finalize':finalize}[a.action](a)
