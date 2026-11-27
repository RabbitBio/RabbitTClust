"""Read-only historical within-batch probes on systematically sampled ALF misses.

One possible direct route is tested per missed position pair. Its absence does
not prove that every indirect route failed at the same stage. An actually
selected direct edge absent from the final graph IS evidence of downstream
loss. No truth-informed result is committed to a production graph.
"""
import argparse
import bisect
from collections import Counter, defaultdict
import csv
import datetime
import gzip
import itertools
import json
import pathlib
import re
import shutil

from external_benchmark import ROOT, dump, environment, legacy_command, measured, sha
from extension_mechanism_ablation import payload_hash
from alf_missing_strata import maf_blocks
from public_alf_compare import restrict_to_domain
from generalization_ablation import exact_union
from real_graph_compare import add_run, relation_segments, require
from real_pair_diagnose import subtract


def read_json_gz(path):
    with gzip.open(path,'rt') as f:return json.load(f)


def index_intervals(items):
    items.sort(key=lambda x:x['lo'])
    require(all(a['hi']<=b['lo'] for a,b in zip(items,items[1:])), 'overlapping source intervals')
    return ([x['lo'] for x in items],items)


def containing(index,pos):
    starts,items=index;i=bisect.bisect_right(starts,pos)-1
    require(i>=0 and items[i]['lo']<=pos<items[i]['hi'],'source position missing')
    return items[i]


def source_rows(maf,aliases):
    records=defaultdict(list)
    for block_id,block in enumerate(maf_blocks(maf)):
        for source,start,size,strand,length,text in block:
            start,size,length=map(int,(start,size,length));name=aliases[source]
            lo=start if strand=='+' else length-start-size
            mapping={};q=0;sign=1 if strand=='+' else -1
            for match in re.finditer('[^-]+',text):
                a,b=match.span();off=start+q-a if sign==1 else length-start-1-q+a
                add_run(mapping,block_id,a,b,sign,off);q+=b-a
            require(q==size,'MAF size differs')
            records[name].append(dict(lo=lo,hi=lo+size,mapping=mapping,block=block_id))
    return {n:index_intervals(v) for n,v in records.items()}


def local_aliases(graph):
    with (graph/'contigs.tsv').open() as f:names={int(r['contig']):r['name'] for r in csv.DictReader(f,delimiter='\t')}
    with (graph/'trace_origins.tsv').open() as f:origins={r['node']:r for r in csv.DictReader(f,delimiter='\t')}
    aliases=defaultdict(list)
    with (graph/'trace_search.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if not (r['query'].startswith('T') and r['stage']=='exact' and r['target_space'].startswith('L')):continue
            o=origins[r['query']];lo=int(o['start'])+int(r['qb']);hi=int(o['start'])+int(r['qe'])
            require(o['strand']=='+' and int(r['rb'])==0 and r['cigar']==str(hi-lo)+'=', 'alias not full exact residual')
            sign=1 if r['strand']=='+' else -1
            aliases[names[int(o['contig'])]].append(dict(lo=lo,hi=hi,sign=sign,offset=lo if sign==1 else hi-1,
                node=r['target_space']+r['block'],id=int(r['block']),space=r['target_space']))
    return {n:index_intervals(v) for n,v in aliases.items()}


def localized(mapping,alias):
    trimmed=restrict_to_domain(mapping,[[alias['lo'],alias['hi']]])
    result={}
    for block,runs in trimmed.items():
        for lo,hi,sign,off in runs:
            add_run(result,block,lo,hi,alias['sign']*sign,alias['sign']*(off-alias['offset']))
    return result


def pair_in_alignment(row,qpoint,rpoint,target=None):
    if row['cigar']=='.' or (target is not None and row['block']!=str(target)):return False
    reverse=row['strand']=='-';q=int(row['qe'])-1 if reverse else int(row['qb']);r=int(row['rb'])
    direction=-1 if reverse else 1
    for count,op in re.findall(r'(\d+)([=XID])',row['cigar']):
        n=int(count)
        if op in '=X':
            offset=(qpoint-q)*direction
            if 0<=offset<n and r+offset==rpoint:return True
        if op!='D':q+=direction*n
        if op!='I':r+=n
    return False


def prepare(base,out,binary,samples):
    out.mkdir(parents=True,exist_ok=False);frozen=out/'frozen';frozen.mkdir()
    shutil.copy2(binary,frozen/'native');binary=frozen/'native'
    flags=json.loads((base/'protocol.json').read_text())['native_flags'];dataset=base/'dataset'
    meta=json.loads((dataset/'dataset.json').read_text())
    require(meta['genomes']<=int(flags[flags.index('--batch')+1]),'this audit requires one initial batch')
    protocol=dict(created=datetime.datetime.now().astimezone().isoformat(),sample_points=samples,baseline=str(base),
        sampling='Systematic midpoint ranks across the entire sorted missed-position-pair set; no selected bad sequence pair',
        dataset_role='PAM3 development/diagnostic',native_flags=flags,binary_sha256=sha(binary),
        input_sha256=sha(dataset/'input.fa'),truth_sha256=sha(dataset/'truth_coordinates.json.gz'),
        graph_changes='none; normal shadow replay must equal actual results and graph payloads must match the frozen original',
        caveat=__doc__)
    dump(out/'protocol.json',protocol)
    trace=out/'trace_graph';trace_flags=['--trace-contigs',','.join(map(str,range(meta['genomes'])))]
    result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(trace),*flags,*trace_flags]),
                    out/'trace_build',environment('native',binary,128),600,16)
    require(result['status']=='success','trace build failed')
    original={n:payload_hash(base/'native_graph'/n) for n in ['blocks.fa.gz','intervals.tsv.gz']}
    require(original=={n:payload_hash(trace/n) for n in original},'trace changes graph')
    dump(out/'trace_equivalence.json',original)
    truth=read_json_gz(dataset/'truth_coordinates.json.gz');predicted=read_json_gz(base/'native_coordinates.json.gz')
    misses=[];total=0
    for first,second in itertools.combinations(truth,2):
        t=exact_union(relation_segments(truth[first],truth[second]));p=exact_union(relation_segments(predicted[first],predicted[second]))
        spans=exact_union(subtract(t,p));n=sum(hi-lo for lo,hi,_,_ in spans)
        misses.append((first,second,spans));total+=n
    require(total==json.loads((base/'native_quality.json').read_text())['totals']['missed_pairs'],'miss set total differs')
    ranks=[(2*i+1)*total//(2*samples) for i in range(samples)];points=[];seen=0;j=0
    for first,second,spans in misses:
        for lo,hi,sign,off in spans:
            while j<len(ranks) and ranks[j]<seen+hi-lo:
                x=lo+ranks[j]-seen;points.append((first,x,second,sign*x+off));j+=1
            seen+=hi-lo
    require(j==samples,'sampling incomplete')
    aliases=local_aliases(trace)
    rows=source_rows(pathlib.Path(meta['truth_maf']),json.loads((dataset/'aliases.json').read_text()))
    requests={};sample_info=[];excluded=Counter()
    for ordinal,(first,x,second,y) in enumerate(points):
        aa,bb=containing(aliases[first],x),containing(aliases[second],y)
        info=dict(sample=ordinal,first=first,first_pos=x,second=second,second_pos=y)
        if aa['node']==bb['node']:
            excluded['same_exact_local_fragment']+=1;info['excluded']='same_exact_local_fragment';sample_info.append(info);continue
        require(aa['space']==bb['space'],'cross-batch sample')
        if aa['id']<bb['id']:first,x,second,y,aa,bb=second,y,first,x,bb,aa
        rowq,rowr=containing(rows[first],x),containing(rows[second],y)
        require(rowq['block']==rowr['block'],'sample is not true homologous columns')
        qmap=localized(rowq['mapping'],aa);rmap=localized(rowr['mapping'],bb)
        relations=exact_union(relation_segments(qmap,rmap))
        qpoint=aa['sign']*(x-aa['offset']);rpoint=bb['sign']*(y-bb['offset'])
        require(any(lo<=qpoint<hi and s*qpoint+o==rpoint for lo,hi,s,o in relations),'sample not in injection interval')
        directions={s for _,_,s,_ in relations};require(len(directions)==1,'row strand changed')
        qb=min(r[0] for r in relations);qe=max(r[1] for r in relations)
        endpoints=[s*p+off for lo,hi,s,off in relations for p in [lo,hi-1]]
        rb=min(endpoints);re_=max(endpoints)+1;reverse=int(next(iter(directions))<0)
        key=(aa['node'],bb['id'],qb,qe,rb,re_,reverse)
        if key not in requests:requests[key]=dict(id='p'+str(len(requests)),task=key[0],target=key[1],qb=qb,qe=qe,rb=rb,re=re_,reverse=reverse)
        info.update(request=requests[key]['id'],qpoint=qpoint,rpoint=rpoint,target=bb['id'],query_task=aa['node'],
                    query_original_name=first,query_original_pos=x,target_original_name=second,target_original_pos=y)
        sample_info.append(info)
    with (out/'requests.tsv').open('x') as f:
        w=csv.DictWriter(f,fieldnames=['id','task','target','qb','qe','rb','re','reverse'],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(requests.values())
    dump(out/'samples.json',sample_info)
    dump(out/'selection.json',dict(missing_pairs=total,sample_points=samples,unique_requests=len(requests),excluded=dict(excluded)))
    print(json.dumps(dict(stage='prepared',samples=samples,requests=len(requests),excluded=dict(excluded))),flush=True)
    replay=out/'replay_graph'
    result=measured(legacy_command([str(binary),'-i',str(dataset/'input.list'),'-o',str(replay),*flags,
                     '--snapshot-probe',str(out/'requests.tsv')]),out/'replay_build',environment('native',binary,128),600,16)
    require(result['status']=='success','shadow replay failed')
    require(original=={n:payload_hash(replay/n) for n in original},'shadow replay changes graph')
    dump(out/'replay_equivalence.json',original)
    summarize(out)


def summarize(out):
    samples=json.loads((out/'samples.json').read_text());events=defaultdict(list);responses=defaultdict(list)
    for path,dest in [('snapshot_probe_events.tsv',events),('snapshot_probe.tsv',responses)]:
        with (out/'replay_graph'/path).open() as f:
            for row in csv.DictReader(f,delimiter='\t'):dest[row['id']].append(row)
    counts=Counter();direct_status=Counter();selected_status=Counter();details=[]
    for sample in samples:
        if 'excluded' in sample:counts[sample['excluded']]+=1;continue
        q,r,target=sample['qpoint'],sample['rpoint'],sample['target'];key=sample['request']
        correct={mode:any(row['mode']==mode and row['status']=='selected' and pair_in_alignment(row,q,r,target)
                         for row in responses[key]) for mode in ['normal','forced','isolated_sparse','isolated_dense']}
        direct=next(row for row in responses[key] if row['mode']=='direct')
        dc=direct['status']=='aligned' and pair_in_alignment(direct,q,r,target)
        baseline_events=[row for row in events[key] if row['mode']=='normal' and row['block']==str(target)]
        aligned=any(row['stage'] in ['aligned','rescue_aligned','rescue_attempt_aligned','exact','rescue_attempt_exact']
                    and pair_in_alignment(row,q,r,target) for row in baseline_events)
        if correct['normal']:category='correct_direct_proposal_present_but_final_relation_missing'
        elif aligned:category='correct_direct_alignment_present_but_not_selected'
        elif correct['forced']:category='forced_candidate_recovers_sample'
        elif dc:category='direct_interval_recovers_but_forced_search_does_not'
        else:category='direct_interval_does_not_recover_sample'
        counts[category]+=1;direct_status[direct['status']]+=1
        if direct['status']=='aligned' and not dc:direct_status['aligned_but_wrong_or_trimmed_sample']+=1
        selected_status[str(correct['normal'])+'_'+str(correct['forced'])]+=1
        covering=[]
        for row in responses[key]:
            if row['mode']=='normal' and row['status']=='selected' and int(row['qb'])<=q<int(row['qe']):
                covering.append(int(row['block']))
        details.append(dict(**sample,category=category,direct_status=direct['status'],direct_correct=dc,
            normal_correct=correct['normal'],forced_correct=correct['forced'],
            isolated_sparse_correct=correct['isolated_sparse'],isolated_dense_correct=correct['isolated_dense'],
            normal_query_covered=bool(covering),normal_covering_targets=covering,
            observed_target_stages=sorted({row['stage'] for row in baseline_events})))
    require(sum(counts.values())==len(samples),'sample categories incomplete')
    isolation=defaultdict(Counter)
    for d in details:
        label=('sparse' if d['isolated_sparse_correct'] else 'dense' if d['isolated_dense_correct'] else
               'direct_only' if d['direct_correct'] else 'not_recovered')
        isolation[d['category']][label]+=1
        if d['normal_query_covered']:isolation[d['category']]['query_already_covered']+=1
    report=dict(sample_points=len(samples),sample_partition=dict(counts),direct_status=dict(direct_status),
        isolated_search_by_category={k:dict(v) for k,v in isolation.items()},
        selection=json.loads((out/'selection.json').read_text()),
        interpretation=__doc__,graph_payloads_unchanged=True,production_acceptance_changed=False,
        note='Counts are sampled position pairs, not all missed bases or independent alignment events; multiple samples may share one request.')
    dump(out/'summary.json',report);dump(out/'sample_details.json',details)
    commit_evidence(out,details)
    print(json.dumps(report),flush=True)


def commit_evidence(out,details):
    protocol=json.loads((out/'protocol.json').read_text());base=pathlib.Path(protocol['baseline'])
    native=read_json_gz(base/'native_coordinates.json.gz');spans={}
    for name,mapping in native.items():
        values=[]
        for parent,runs in mapping.items():
            for lo,hi,s,off in runs:
                a,b=(lo+off,hi+off) if s==1 else (off-hi+1,off-lo+1)
                values.append(dict(lo=a,hi=b,parent=int(parent),sign=s,offset=off))
        spans[name]=index_intervals(values)
    tasks={d['query_task'] for d in details};events=defaultdict(list)
    with (out/'trace_graph/trace_search.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['query'] in tasks and row['target_space']=='R':events[row['query']].append(row)
    totals=Counter();per_category=defaultdict(Counter);evidence=[]
    for d in details:
        starts,rows=spans[d['target_original_name']];pos=d['target_original_pos'];j=bisect.bisect_right(starts,pos)-1
        if j<0 or not rows[j]['lo']<=pos<rows[j]['hi']:
            label='mate_base_without_consensus_column';stages=[]
        else:
            target=rows[j];parent=target['parent'];column=target['sign']*(pos-target['offset']);q=d['qpoint']
            relevant=[r for r in events[d['query_task']] if r['block']==str(parent) and
                      int(r['qb'])<=q<int(r['qe']) and int(r['rb'])<=column<int(r['re'])]
            stages=sorted({r['stage'] for r in relevant})
            require(not any(r['stage']=='committed' and pair_in_alignment(r,q,column,parent) for r in relevant),
                    'sample marked missing despite correct committed edge')
            label='no_projection_evidence_to_mate_final_representative'
            for stage in ['project_interval_short','project_rejected','project_terminal_rejected','commit_overlap_rejected','projected']:
                if stage in stages:
                    label=stage;break
        totals[label]+=1;per_category[d['category']][label]+=1
        evidence.append(dict(sample=d['sample'],request=d['request'],classification=label,observed_stages=stages))
    report=dict(sample_counts=dict(totals),by_search_category={k:dict(v) for k,v in per_category.items()},
        caveat='Rejection rectangles cover the sample coordinates, but absent projection is not proof of a unique causal stage. Only evidence referring to the mate\'s final canonical representative is counted.')
    dump(out/'commit_evidence.json',report);dump(out/'commit_sample_details.json',evidence)
    print(json.dumps(dict(commit_evidence=report)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--baseline',required=True,type=pathlib.Path)
    p.add_argument('--output',required=True,type=pathlib.Path);p.add_argument('--binary',required=True,type=pathlib.Path)
    p.add_argument('--samples',type=int,default=1024);a=p.parse_args()
    require(0<a.samples<=10000,'sample budget outside 1..10000')
    prepare(a.baseline.resolve(),a.output.resolve(),a.binary.resolve(),a.samples)
