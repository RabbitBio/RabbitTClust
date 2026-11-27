"""Frozen native/PanGraph comparison on an independently published ALF dataset.

This is a small external-validation pilot, not a parameter sweep or a new
simulation campaign. Downloaded truth is used only by the offline evaluator.
"""
import argparse
import bisect
import csv
import datetime
import gzip
import hashlib
import itertools
import json
import pathlib
import re
import shutil
import subprocess
import sys
import tarfile
import time

from external_benchmark import ROOT, dump, environment, fasta, legacy_command, measured, rc, sha
from real_graph_compare import add_run, check_mapping, expected_records, native, pangraph, relation_segments, intersection, require
from generalization_ablation import exact_union

HERE = pathlib.Path(__file__).resolve().parent
URL = 'https://www.bx.psu.edu/medvedev_lab/sibeliaz/bacteria_sim.tar.gz'
FLAGS = ['--input-unit','record','--batch','32','-t','128','--compact-paths',
    '-k','19','--anchor-scale','64','--tile-scale','1024','--max-tile','4096',
    '--min-match','128','--min-anchors','3','--max-postings','64','--candidates','8',
    '--identity','0.95','--max-edits','128',
    '--sketch','bindash','--sketch-k','20','--sketch-bins','64',
    '--sketch-candidates','16','--sketch-postings','256','--batch-matching','verified',
    '--rescue-anchor-scale','8','--terminal-window','64','--terminal-identity','0.8']


def maf_columns(path, sequences, aliases):
    """Validate declared MAF coordinates against complete unmodified sequences.

    Every non-gap position, including substituted letters and singletons, is
    retained. The coverage domain is audited independently from pair scoring.
    """
    mapping = {name:{} for name in sequences}
    block, width = -1, None
    blocks = []
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        for lineno,line in enumerate(f,1):
            x=line.split()
            if not x or x[0].startswith('#'):continue
            if x[0]=='a':
                block+=1; width=None; blocks.append(dict(rows=0,columns=None));continue
            if x[0] in ('i','e','q'):continue
            require(x[0]=='s' and len(x)==7 and block>=0, f'unsupported MAF row at {lineno}')
            _, source, start, size, strand, length, text=x
            require(source in aliases, 'unknown MAF source '+source)
            name=aliases[source];seq=sequences[name]
            start,size,length=map(int,(start,size,length));text=text.upper()
            require(length==len(seq) and 0<=start<=start+size<=length and strand in ('+','-'), 'invalid MAF source interval')
            require(set(text)<=set('ACGTRYSWKMBDHVN-'), 'unsupported MAF alphabet')
            require(width is None or width==len(text), 'unequal MAF column widths')
            width=len(text);blocks[-1]['columns']=width;blocks[-1]['rows']+=1
            ungapped=text.replace('-','')
            oriented=seq if strand=='+' else rc(seq)
            require(len(ungapped)==size and ungapped==oriented[start:start+size], f'MAF sequence/coordinate mismatch at line {lineno}')
            q=0;sign=1 if strand=='+' else -1
            for match in re.finditer('[^-]+',text):
                lo,hi=match.span()
                offset=start+q-lo if sign==1 else length-start-1-q+lo
                add_run(mapping[name],block,lo,hi,sign,offset)
                q+=hi-lo
            require(q==size,'MAF consumed length differs')
    require(block>=0,'empty truth alignment')
    coverage={n:check_mapping(mapping[n],len(s)) for n,s in sequences.items()}
    return mapping,dict(blocks=len(blocks),coverage_bases=coverage,
        input_bases=sum(map(len,sequences.values())),covered_bases=sum(coverage.values()),
        complete=all(coverage[n]==len(s) for n,s in sequences.items()),
        blocks_below_128_columns=sum(b['columns']<128 for b in blocks),
        singleton_blocks=sum(b['rows']==1 for b in blocks))


def truth_domain(mapping):
    spans=[]
    for runs in mapping.values():
        for lo,hi,s,off in runs:
            spans.append((lo+off,hi+off) if s==1 else (off-hi+1,off-lo+1))
    spans.sort();merged=[]
    for lo,hi in spans:
        if merged and lo<=merged[-1][1]:merged[-1][1]=max(hi,merged[-1][1])
        else:merged.append([lo,hi])
    return merged


def restrict_to_domain(mapping, domain):
    result={};ends=[hi for _,hi in domain]
    for block,runs in mapping.items():
        for lo,hi,s,off in runs:
            a,b=(lo+off,hi+off) if s==1 else (off-hi+1,off-lo+1)
            j=bisect.bisect_right(ends,a)
            while j<len(domain) and domain[j][0]<b:
                left,right=max(a,domain[j][0]),min(b,domain[j][1])
                if left<right:
                    rb,re_=(left-off,right-off) if s==1 else (off-right+1,off-left+1)
                    add_run(result,block,rb,re_,s,off)
                j+=1
    return result


def score_maps(truth, predicted):
    """Exact full-column position-pair precision/recall; no ACGT equality filter."""
    domains={n:truth_domain(m) for n,m in truth.items()}
    scoped={n:restrict_to_domain(predicted[n],domains[n]) for n in truth}
    rows=[]
    for a,b in itertools.combinations(truth,2):
        t=exact_union(relation_segments(truth[a],truth[b]))
        p=exact_union(relation_segments(scoped[a],scoped[b]))
        nt=sum(hi-lo for lo,hi,_,_ in t);np=sum(hi-lo for lo,hi,_,_ in p)
        tp=intersection(t,p)
        require(0<=tp<=min(nt,np),'invalid pair counts')
        rows.append(dict(first=a,second=b,truth_pairs=nt,predicted_pairs=np,correct_pairs=tp))
    totals={k:sum(r[k] for r in rows) for k in ['truth_pairs','predicted_pairs','correct_pairs']}
    nt,np,tp=(totals[k] for k in ['truth_pairs','predicted_pairs','correct_pairs'])
    totals.update(false_pairs=np-tp,missed_pairs=nt-tp,precision=tp/np if np else None,
        recall=tp/nt if nt else None,f1=2*tp/(np+nt) if np+nt else None)
    return dict(totals=totals,per_pair=rows,record_pairs=len(rows),
        scope='cross-record column equivalence, including substitutions and all encoded copies; both endpoints restricted to validated truth-covered coordinates')


def freeze(out, selected_pam=None):
    require(not (out/'protocol.json').exists(), 'protocol already frozen')
    frozen = out/'frozen'; frozen.mkdir()
    bins = {'native':ROOT/'build-block-recall/block-graph',
            'pangraph':HERE/'external_20261126/tools/pangraph-gnu'}
    sources = [ROOT/'CMakeLists.txt', *sorted((ROOT/'src').glob('block_graph*'))]
    for source in sources:
        target = frozen/'source'/source.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source,target)
    for name, source in bins.items():
        shutil.copy2(source, frozen/name)
    protocol = dict(created_at=datetime.datetime.now().astimezone().isoformat(),
        public_data_url=URL, discovery='https://github.com/medvedevgroup/SibeliaZ/blob/master/DATA.txt',
        selected_pam=selected_pam,
        selection=('one complete published dataset with the smallest nominal PAM value' if selected_pam is None
                   else 'predeclared complete published PAM'+str(selected_pam)+' dataset')+
                   '; retain every extant genome and every truth-covered base; numeric record order',
        selection_reason='first bounded external-validation pilot in the near-related application range, not a representative summary of all ALF conditions',
        arms=['native frozen baseline batch32', 'PanGraph 1.4.0 default build'],
        native_flags=FLAGS, native_optional_min_span_tiles=False, native_optional_coalesce=False,
        pangraph_flags=['build','-j','128','--verify','--no-progress-bar','--verbosity','info'],
        construction_timeout_seconds_per_tool=1200, memory_budget_gib=32,
        queue_policy='two tools only, sequential; stop after this dataset; no automatic larger sweep or parameter changes',
        truth_policy='all cross-record pairs in supplied nucleotide alignment columns, including substitutions and repeated copies; no minimum homology-length filter',
        incomplete_truth='require and report truth coordinate coverage; do not treat unannotated sequence as false positive',
        reconstruction='independent full original-sequence reconstruction for both graph formats',
        evaluation='P=intersection/predicted, R=intersection/truth, F1=2*intersection/(predicted+truth); exhaustive distinct-record pairs',
        real_data='reuse the existing fixed real100 comparison; its support/coverage metrics are agreement, not absolute P/R',
        original_binaries={n:dict(path=str(p),sha256=sha(p)) for n,p in bins.items()},
        frozen_binaries={n:dict(path=str(frozen/n),sha256=sha(frozen/n)) for n in bins},
        source_sha256={str(p.relative_to(ROOT)):sha(p) for p in sources},
        repository_head=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip(),
        repository_note='worktree includes preexisting uncommitted code; binary digests and source snapshot, not HEAD alone, identify this experiment')
    dump(out/'protocol.json',protocol)
    print(json.dumps(protocol),flush=True)


def prepare(out):
    protocol=json.loads((out/'protocol.json').read_text())
    archive=out/'download/bacteria_sim.tar.gz'
    require(archive.stat().st_size==401168835,'download size differs from server response')
    require(not (out/'dataset').exists(),'refuse existing prepared input')
    with tarfile.open(archive,'r:gz') as tf:
        members=tf.getmembers()
        datasets=sorted({int(m.name.split('/')[2][3:]) for m in members
                         if re.fullmatch(r'bacteria_sim/results/PAM[0-9]+/alignment\.maf',m.name)})
        require(datasets,'no prepared public truth datasets')
        selected_pam=protocol.get('selected_pam')
        require(selected_pam is None or selected_pam in datasets,'predeclared PAM case absent from archive')
        selected='PAM'+str(datasets[0] if selected_pam is None else selected_pam)
        prefixes=[f'bacteria_sim/results/{selected}/']
        config=f'bacteria_sim/recipes/{selected}/used_alf-params.drw'
        chosen=[m for m in members if m.isfile() and
                (m.name.startswith(prefixes[0]) or m.name==config)]
        raw=out/'public';raw.mkdir()
        for m in chosen:
            part=pathlib.PurePosixPath(m.name)
            require(not part.is_absolute() and '..' not in part.parts,'unsafe archive member')
            target=raw/pathlib.Path(*part.parts)
            target.parent.mkdir(parents=True,exist_ok=True)
            with tf.extractfile(m) as src,target.open('xb') as dst:
                shutil.copyfileobj(src,dst)
    source_dir=raw/'bacteria_sim/results'/selected
    sources=sorted(source_dir.glob('SE*.fasta'),key=lambda p:int(re.search(r'SE(\d+)',p.name)[1]))
    require(len(sources)==10,'published case is not the expected ten complete genomes')
    dataset=out/'dataset';dataset.mkdir()
    sequences={};aliases={};records=[]
    start=time.monotonic()
    with (dataset/'input.fa').open('x') as fa,(dataset/'contigs.tsv').open('x') as tsv:
        writer=csv.writer(tsv,delimiter='\t');writer.writerow(['contig','genome','name','original_name','length','sha256'])
        for i,path in enumerate(sources):
            rr=list(fasta(path));require(len(rr)==1,'published file is not one complete record')
            original,seq=rr[0];name=f'g{i:06d}#1#c000000'
            require(seq,'empty genome');sequences[name]=seq
            for alias in {original,original.split()[0],path.stem}:
                require(alias not in aliases,'duplicate source identifier');aliases[alias]=name
            fa.write('>'+name+'\n'+seq+'\n')
            digest=hashlib.sha256(seq.encode()).hexdigest()
            writer.writerow([i,i,name,original,len(seq),digest])
            records.append(dict(name=name,source=str(path),source_sha256=sha(path),original_name=original,
                sequence_sha256=digest,length=len(seq)))
    (dataset/'input.list').write_text(str(dataset/'input.fa')+'\n')
    conversion=time.monotonic()-start
    truth,coverage=maf_columns(source_dir/'alignment.maf',sequences,aliases)
    with gzip.open(dataset/'truth_coordinates.json.gz','wt',compresslevel=1) as f:
        json.dump(truth,f,separators=(',',':'))
    dump(dataset/'aliases.json',aliases)
    dump(dataset/'truth_coverage.json',coverage)
    metadata=dict(source_url=URL,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
        published_cases_found=['PAM'+str(n) for n in datasets],selected_case=selected,
        selection=protocol['selection'],genomes=len(sources),contigs=len(sources),
        bases=sum(map(len,sequences.values())),fasta_sha256=sha(dataset/'input.fa'),
        truth_maf=str(source_dir/'alignment.maf'),truth_maf_sha256=sha(source_dir/'alignment.maf'),
        truth_coordinates_sha256=sha(dataset/'truth_coordinates.json.gz'),conversion_seconds=conversion,
        protocol_sha256=sha(out/'protocol.json'),source_records=records,
        no_sequence_edits=True,header_renaming_only=True,truth_complete=coverage['complete'],
        note='Public archived ALF scenario label is a simulation parameter, NOT measured nucleotide divergence.')
    dump(dataset/'dataset.json',metadata)
    print(json.dumps({k:v for k,v in metadata.items() if k!='source_records'}),flush=True)
    print(json.dumps(coverage),flush=True)


def run(out):
    protocol=json.loads((out/'protocol.json').read_text());dataset=out/'dataset'
    meta=json.loads((dataset/'dataset.json').read_text())
    require(sha(out/'protocol.json')==meta['protocol_sha256'],'protocol changed after input preparation')
    require(sha(dataset/'input.fa')==meta['fasta_sha256'],'input changed')
    for name,record in protocol['frozen_binaries'].items():
        require(sha(record['path'])==record['sha256'],'frozen binary changed: '+name)
    commands={
        'native':legacy_command([out/'frozen/native','-i',dataset/'input.list','-o',out/'native_graph',*protocol['native_flags']]),
        'pangraph':[out/'frozen/pangraph','build',dataset/'input.fa','-o',out/'pangraph.json.gz',
                    *protocol['pangraph_flags'][1:]]}
    results={}
    for name,command in commands.items():
        env=environment(name,out/'frozen'/name,128)
        print(json.dumps(dict(starting=name,command=list(map(str,command)))),flush=True)
        result=measured(list(map(str,command)),out/('build_'+name),env,
                        protocol['construction_timeout_seconds_per_tool'],protocol['memory_budget_gib'])
        results[name]=result;dump(out/'build_results.json',results)
        print(json.dumps(dict(finished=name,result=result)),flush=True)
    if all(r['status']=='success' for r in results.values()):evaluate(out)


def evaluate(out):
    require(not (out/'comparison.json').exists(),'refuse to overwrite scored external validation')
    dataset=out/'dataset';meta=json.loads((dataset/'dataset.json').read_text())
    results=json.loads((out/'build_results.json').read_text())
    require(all(r['status']=='success' for r in results.values()),'both complete graphs required')
    require(sha(dataset/'truth_coordinates.json.gz')==meta['truth_coordinates_sha256'],'truth changed')
    audit=measured([sys.executable,str(HERE/'audit.py'),str(out/'native_graph'),'--genomes',str(meta['genomes'])],
        out/'audit_native',environment('external',out/'frozen/pangraph',128),1200,32)
    require(audit['status']=='success','native independent reconstruction failed')
    expected=expected_records(dataset)
    with gzip.open(dataset/'truth_coordinates.json.gz','rt') as f:truth=json.load(f)
    comparison={}
    for name in ['native','pangraph']:
        start=time.monotonic()
        mapping,stats=native(out/'native_graph',expected) if name=='native' else pangraph(out/'pangraph.json.gz',expected)
        with gzip.open(out/(name+'_coordinates.json.gz'),'wt',compresslevel=1) as f:json.dump(mapping,f,separators=(',',':'))
        quality=score_maps(truth,mapping)
        dump(out/(name+'_quality.json'),quality)
        dump(out/(name+'_structure.json'),stats)
        comparison[name]=dict(**quality['totals'],construct_seconds=results[name]['gnu_wall_seconds'],
            conversion_seconds_common=meta['conversion_seconds'],
            total_seconds_with_common_conversion=results[name]['gnu_wall_seconds']+meta['conversion_seconds'],
            peak_rss_gib=int(results[name]['time']['Maximum resident set size (kbytes)'])/2**20,
            blocks=stats['blocks'],block_n50=stats['block_length_n50'],
            exact_reconstruction=True,analysis_seconds=time.monotonic()-start)
        print(json.dumps(dict(tool=name,results=comparison[name])),flush=True)
    real=json.loads((HERE/'pangraph_real100_20261127/comparison_all.json').read_text())
    report=dict(dataset=meta['selected_case'],records=meta['genomes'],bases=meta['bases'],
        truth_coverage=json.loads((dataset/'truth_coverage.json').read_text()),
        public_truth_comparison=comparison,record_pairs=meta['genomes']*(meta['genomes']-1)//2,
        meaning='Full encoded homology-column pairs including substitutions, all cross-record copies, no length cutoff. Public truth rather than tool agreement.',
        limitation='One predeclared public dataset; does not establish robustness across divergence levels or batch32 multi-batch behavior.',
        no_outcome_tuning=True,protocol_sha256=sha(out/'protocol.json'),
        evaluator_sha256={str(p.name):sha(p) for p in [pathlib.Path(__file__),HERE/'real_graph_compare.py',HERE/'real_pair_diagnose.py',HERE/'generalization_ablation.py']},
        existing_real100_comparison=real)
    dump(out/'comparison.json',report)
    with (out/'comparison.tsv').open('x') as f:
        fields=['tool',*next(iter(comparison.values())).keys()]
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
        for name,r in comparison.items():w.writerow(dict(tool=name,**r))
    print('Complete: '+str(out/'comparison.json'),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['freeze','prepare','run','evaluate'])
    p.add_argument('--output',required=True,type=pathlib.Path)
    p.add_argument('--case',type=int,help='Predeclare published PAM case during freeze; default is smallest available')
    a=p.parse_args();out=a.output.resolve()
    if a.action=='freeze':freeze(out,a.case)
    elif a.action=='prepare':prepare(out)
    elif a.action=='run':run(out)
    elif a.action=='evaluate':evaluate(out)


if __name__=='__main__':main()
