"""Independent exported-graph decoder and coordinate-truth checks."""
import collections
import bisect
import csv
import gzip
import json
import pathlib
import random
import re
import subprocess
import sys
import tempfile

COMP=str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN')

def run_legacy(command, **kwargs):
    """Pin pre-default-change fixtures to their original algorithms.

    Fill only omitted options: dense-rescue, local matching and consensus tests
    keep the modes they explicitly request. This is a test-only helper, not
    implicit production fallback for incompatible CLI combinations.
    """
    command=list(command)
    if '--expand' not in command and '--coalesce' not in command:
        for option,value in [('--sketch','none'),('--sketch-bins','4096'),
                             ('--batch-matching','whole'),('--rescue-anchor-scale','0'),
                             ('--terminal-window','0')]:
            if option not in command:command.extend([option,value])
        if not any(flag in command for flag in ['--representative-consensus','--no-representative-consensus']):
            command.append('--no-representative-consensus')
        for option in ['endpoint-search','preserve-evidence']:
            if not any(flag in command for flag in ['--'+option,'--no-'+option]):
                command.append('--no-'+option)
    return subprocess.run(command, **kwargs)

def rc(s):return s.translate(COMP)[::-1]
def rows(path):
    with gzip.open(path,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))

def same_exports(left,right,names):
    for name in names:
        with gzip.open(left/name,'rb') as a,gzip.open(right/name,'rb') as b:
            assert a.read()==b.read(),('graph changed',name)

def metrics(folder):
    with (folder/'metrics.tsv').open() as f:return {r['metric']:float(r['value']) for r in csv.DictReader(f,delimiter='\t')}

def fuzz_expansion(binary,root):
    """Independent per-base oracle for sliced CIGARs, including D-only slices.

    No original FASTA exists: expansion must depend only on the stored graph.
    """
    rng=random.Random(97531);folder=root/'cigar_fuzz';folder.mkdir()
    expected=[];originals={};next_block=0;metadata=['contig\tgenome\tname\tlength\tfnv1a64\n']
    def cigar(ops):
        runs=[]
        for op in ops:
            if runs and runs[-1][1]==op:runs[-1]=(runs[-1][0]+1,op)
            else:runs.append((1,op))
        return ''.join(str(n)+op for n,op in runs)
    with gzip.open(folder/'blocks.fa.gz','wt') as blocks,gzip.open(folder/'intervals.tsv.gz','wt') as paths:
        for contig in range(400):
            ref=''.join(rng.choice('ACGT') for _ in range(6000 if contig==0 else rng.randrange(40,140)))
            cuts=sorted({0,len(ref),*(rng.randrange(1,len(ref)) for _ in range(25))})
            offset=next_block
            for lo,hi in zip(cuts,cuts[1:]):
                blocks.write(f'>b{next_block} parent={contig} range={lo}:{hi}\n{ref[lo:hi]}\n');next_block+=1
            first=rng.randrange(len(cuts)-1);last=rng.randrange(first+1,len(cuts));rb,re_=cuts[first],cuts[last]
            if contig==0:rb,re_=0,len(ref)  # Force a line larger than the retained-buffer cap.
            events=[];r=rb
            while r<re_:
                if rng.randrange(4)==0:
                    events.extend(('I',rng.choice('ACGT')) for _ in range(rng.randrange(1,5)))
                op=rng.choice('=XD');n=min(re_-r,rng.randrange(1,8))
                for i in range(n):events.append((op,ref[r+i] if op=='=' else rng.choice('ACGT') if op=='X' else ''))
                r+=n
            if rng.randrange(2)==0 or not any(op!='D' for op,_ in events):
                events.extend(('I',rng.choice('ACGT')) for _ in range(rng.randrange(1,5)))
            raw=''.join(base for op,base in events if op!='D');strand=rng.choice('+-')
            originals[contig]=raw if strand=='+' else rc(raw)
            h=14695981039346656037
            for b in originals[contig].encode():h=((h^b)*1099511628211)&((1<<64)-1)
            metadata.append(f'{contig}\t{contig}\tc{contig}\t{len(raw)}\t{h}\n')
            edits=''.join(base for op,base in events if op in 'XI') or '.'
            path=f'{contig}\t0\t{len(raw)}\t{contig}\t{rb}\t{re_}\t{strand}\t{cigar(op for op,_ in events)}\t{edits}'
            if contig==0:assert len(path)>1024
            paths.write(path+('' if contig==399 else '\n'))  # Valid final line without newline.
            sliced=collections.defaultdict(list);r=rb
            for op,base in events:
                child=bisect.bisect_right(cuts,min(r,re_-1))-1
                sliced[child].append((op,base))
                if op!='I':r+=1
            order=sorted(sliced,reverse=strand=='-');position=0
            for child in order:
                events=sliced[child];length=sum(op!='D' for op,_ in events)
                if not length:continue
                expected.append(dict(zip(['occurrence','contig','start','end','block','strand','cigar','edits'],
                    map(str,[len(expected),contig,position,position+length,offset+child,strand,
                             cigar(op for op,_ in events),''.join(base for op,base in events if op in 'XI') or '.']))))
                position+=length
    (folder/'contigs.tsv').write_text(''.join(metadata))
    (folder/'manifest.tsv').write_text('genome\tpath\n'+''.join(f'{i}\t/nonexistent/{i}.fa\n' for i in range(400)))
    (folder/'metrics.tsv').write_text('metric\tvalue\nverified\t1\n')
    out=root/'fuzz_expanded'
    result=run_legacy([binary,'--expand',str(folder),'-o',str(out),'-t','4'],capture_output=True)
    assert result.returncode==0,result.stderr.decode()
    decoded,_,actual=read_graph(out,False);assert decoded==originals;assert actual==expected
    assert metrics(out)['occurrences']==len(expected)
    assert 'matching_reference\tactual-representative' in (out/'format.tsv').read_text()
    # Corrupted/truncated compressed paths must not produce completed output.
    original=(folder/'intervals.tsv.gz').read_bytes()
    (folder/'intervals.tsv.gz').write_bytes(original[:-5])
    bad=root/'fuzz_truncated'
    result=run_legacy([binary,'--expand',str(folder),'-o',str(bad),'-t','4'],capture_output=True)
    assert result.returncode!=0 and not (bad/'metrics.tsv').exists()
    print('400 randomized CIGAR/boundary expansion cases passed')

def read_graph(folder,include_columns=True):
    blocks={}
    with gzip.open(folder/'blocks.fa.gz','rt') as f:
        for line in f:
            if line.startswith('>'):key=int(line.split()[0][2:]);blocks[key]=''
            else:blocks[key]+=line.strip()
    occ=rows(folder/'occurrences.tsv.gz');sequences=collections.defaultdict(list);lengths=collections.Counter();columns=collections.defaultdict(list)
    for row in occ:
        contig=int(row['contig']);start=int(row['start']);end=int(row['end']);block=int(row['block']);reverse=row['strand']=='-'
        assert lengths[contig]==start
        edits='' if row['edits']=='.' else row['edits'];r=e=q=0;decoded=''
        for count,op in re.findall(r'(\d+)([=XID])',row['cigar']):
            count=int(count)
            if op=='=':decoded+=blocks[block][r:r+count]
            if op in 'XI':decoded+=edits[e:e+count];e+=count
            if include_columns and op in '=X':
                for i in range(count):columns[(block,r+i)].append((contig,end-1-(q+i) if reverse else start+q+i))
            if op!='I':r+=count
            if op!='D':q+=count
        assert r==len(blocks[block]) and e==len(edits)
        if reverse:decoded=rc(decoded)
        assert len(decoded)==end-start
        sequences[contig].append(decoded);lengths[contig]+=len(decoded)
    edges=rows(folder/'edges.tsv.gz')
    expected=[(a,b) for a,b in zip(occ,occ[1:]) if a['contig']==b['contig']]
    assert len(edges)==len(expected)
    for row,(a,b) in zip(edges,expected):
        assert row['from_occurrence']==a['occurrence'] and row['to_occurrence']==b['occurrence']
        assert row['from_block']==a['block'] and row['to_block']==b['block']
        assert row['from_strand']==a['strand'] and row['to_strand']==b['strand']
    return {g:''.join(parts) for g,parts in sequences.items()},columns,occ

def batch_local_checks(binary,root):
    rng=random.Random(39177)
    dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    u,x,v=dna(700),dna(1800),dna(700)
    b=x+v
    c=''.join('ACGT'[('ACGT'.index(base)+1)%4] if i%200==37 else base for i,base in enumerate(b))
    sequences=[u+x,b,rc(c)]
    truth=[[('U',p) for p in range(700)]+[('X',p) for p in range(1800)],
           [('X',p) for p in range(1800)]+[('V',p) for p in range(700)]]
    truth.append(truth[1][::-1])
    paths=[]
    for i,seq in enumerate(sequences):
        path=root/f'local_fixture_{i}.fa';path.write_text('>local\n'+seq+'\n');paths.append(path)
    listing=root/'local_fixture.list';listing.write_text(''.join(str(p)+'\n' for p in paths))
    args=[binary,'-i',str(listing),'--batch','32','--tile-scale','1000000000',
          '--max-tile','10000','--anchor-scale','8','--max-postings','0']
    scores={};exports=['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz']
    for mode in ['whole','local','verified']:
        outputs=[]
        for threads in [1,4]:
            out=root/f'partial_{mode}_{threads}'
            run_legacy(args+['-o',str(out),'-t',str(threads),'--batch-matching',mode],check=True,capture_output=True)
            seqs,columns,_=read_graph(out);assert seqs==dict(enumerate(sequences))
            correct=wrong=0
            for positions in columns.values():
                for i,(g,p) in enumerate(positions):
                    for h,q in positions[i+1:]:
                        if g==h:continue
                        if truth[g][p]==truth[h][q]:correct+=1
                        else:wrong+=1
            assert correct/(correct+wrong)>.99
            scores[mode]=correct/6100
            outputs.append(out)
        same_exports(*outputs,exports)
    # Local-only deliberately skips inherited target pieces. It need not
    # improve every fixture; verified mode must recover these correspondences.
    # Retaining alternative proposals can now give the local-only route a
    # direct earlier root too. Both routes may reach perfect fixture coverage.
    assert scores['verified']>.9 and scores['verified']>=scores['local']>=scores['whole'],scores
    assert metrics(root/'partial_verified_4')['batch_projection_accepted']>0
    compact=root/'partial_compact';expanded=root/'partial_expanded'
    run_legacy(args+['-o',str(compact),'-t','4','--batch-matching','verified','--compact-paths'],check=True,capture_output=True)
    run_legacy([binary,'--expand',str(compact),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
    same_exports(root/'partial_verified_4',expanded,exports)
    # Force a sparse first pass, then exercise the truth-free dense fallback.
    dense_args=args.copy();dense_args[dense_args.index('--anchor-scale')+1]='512'
    dense_args+=['--batch-matching','verified','--rescue-anchor-scale','8',
                 '--sketch','bindash','--sketch-bins','64']
    outputs=[]
    for threads in [1,4]:
        out=root/f'dense_{threads}'
        run_legacy(dense_args+['-o',str(out),'-t',str(threads)],check=True,capture_output=True)
        assert read_graph(out,False)[0]==dict(enumerate(sequences))
        assert metrics(out)['rescue_aligned_bases']>0
        outputs.append(out)
    same_exports(*outputs,exports)
    traced=root/'dense_traced'
    run_legacy(dense_args+['-o',str(traced),'-t','4','--trace-search'],check=True,capture_output=True)
    same_exports(outputs[0],traced,exports)
    origins={}
    with (traced/'trace_origins.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            s=sequences[int(row['contig'])][int(row['start']):int(row['end'])]
            origins[row['node']]=rc(s) if row['strand']=='-' else s
    selected=set();attempted=set();committed=set();rescued_committed=set();chains=0
    with (traced/'trace_search.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['stage']=='rescue_attempt_chain':
                chains+=1
                assert int(row['support'])>=3 and int(row['rank'])>=1
            if row['cigar']=='.':continue
            q=origins[row.get('coordinate_query',row['query'])][int(row['qb']):int(row['qe'])]
            r=origins[row['target_space']+row['block']][int(row['rb']):int(row['re'])]
            if row['strand']=='-':q=rc(q)
            qp=rp=0
            for n,op in re.findall(r'(\d+)([=XID])',row['cigar']):
                n=int(n)
                if op=='=':assert q[qp:qp+n]==r[rp:rp+n],row
                if op!='D':qp+=n
                if op!='I':rp+=n
            assert (qp,rp)==(len(q),len(r)),row
            key=tuple(row[k] for k in ['query','target_space','qb','qe','block','rb','re','strand','cigar'])
            if row['stage']=='rescue_aligned':selected.add(key)
            if row['stage'] in ['rescue_attempt_aligned','rescue_attempt_exact']:attempted.add(key)
            if row['stage']=='committed':committed.add(key)
            if row['stage']=='rescue_committed':rescued_committed.add(key)
    assert chains and selected and selected<=attempted
    assert rescued_committed and rescued_committed<=committed
    out=root/'dense_compact';expanded=root/'dense_expanded'
    run_legacy(dense_args+['-o',str(out),'-t','4','--compact-paths'],check=True,capture_output=True)
    run_legacy([binary,'--expand',str(out),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
    same_exports(outputs[0],expanded,exports)
    dense_args[dense_args.index('--sketch')+1]='kssd'
    out=root/'dense_kssd'
    run_legacy(dense_args+['-o',str(out),'-t','4'],check=True,capture_output=True)
    assert read_graph(out,False)[0]==dict(enumerate(sequences))
    assert metrics(out)['rescue_aligned_bases']>0
    # A long identical core must not fund alignment of unrelated flanks.
    core=dna(3000);tail_sequences=[];tail_truth=[]
    for g,path in enumerate(paths):
        seq=core+dna(150)
        mapping=[('core',p) for p in range(3000)]+[(f'tail{g}',p) for p in range(150)]
        if g==2:seq=rc(seq);mapping.reverse()
        path.write_text('>terminal\n'+seq+'\n');tail_sequences.append(seq);tail_truth.append(mapping)
    tail_args=args+['--batch-matching','verified']
    tail_wrong={};tail_outputs=[]
    for name,flags,threads in [('off',[],1),('on1',['--terminal-window','64'],1),
                               ('on4',['--terminal-window','64'],4)]:
        out=root/('terminal_'+name)
        run_legacy(tail_args+['-o',str(out),'-t',str(threads)]+flags,check=True,capture_output=True)
        decoded,columns,_=read_graph(out);assert decoded==dict(enumerate(tail_sequences))
        wrong=correct=0
        for positions in columns.values():
            for i,(g,p) in enumerate(positions):
                for h,q in positions[i+1:]:
                    if g==h:continue
                    if tail_truth[g][p]==tail_truth[h][q]:correct+=1
                    else:wrong+=1
        tail_wrong[name]=wrong
        if flags:
            assert correct>=8900 and metrics(out)['terminal_trimmed']>0
            tail_outputs.append(out)
    assert tail_wrong['off']>50 and tail_wrong['on1']<tail_wrong['off']/5,tail_wrong
    same_exports(*tail_outputs,exports)
    tail_compact=root/'terminal_compact';tail_expanded=root/'terminal_expanded'
    run_legacy(tail_args+['-o',str(tail_compact),'-t','4','--terminal-window','64',
                             '--compact-paths'],check=True,capture_output=True)
    run_legacy([binary,'--expand',str(tail_compact),'-o',str(tail_expanded),'-t','2'],check=True,capture_output=True)
    same_exports(tail_outputs[0],tail_expanded,exports)
    print('terminal unrelated-flank wrong coordinate pairs:',tail_wrong)
    # A~B and B~C do not authorize A~C: compose coordinates, then verify directly.
    a=dna(3000)
    b=''.join('ACGT'[('ACGT'.index(base)+1)%4] if i%25==1 else base for i,base in enumerate(a))
    c=''.join('ACGT'[('ACGT'.index(base)+1)%4] if i%25==11 else base for i,base in enumerate(b))
    for path,seq in zip(paths,[a,b,c]):path.write_text('>nontransitive\n'+seq+'\n')
    rejected=root/'nontransitive'
    reject_args=args.copy();reject_args[reject_args.index('--anchor-scale')+1]='4'
    run_legacy(reject_args+['-o',str(rejected),'-t','4','--batch-matching','verified',
                               '--max-edits','256'],check=True,capture_output=True)
    assert read_graph(rejected,False)[0]=={0:a,1:b,2:c}
    assert metrics(rejected)['batch_projection_rejected']>0
    print('partial sharing / projected direct verification:',scores)

    # Distinguish the absolute edit cap from the proportional identity limit.
    # Diagnostics must confirm rejected alignments without changing the graph.
    a=dna(4096)
    b=''.join('ACGT'[('ACGT'.index(base)+1)%4] if i%25==11 else base for i,base in enumerate(a))
    for path,seq in zip(paths,[a,b]):path.write_text('>budget\n'+seq+'\n')
    listing.write_text(''.join(str(p)+'\n' for p in paths[:2]))
    cap_args=[binary,'-i',str(listing),'-t','2','--batch','1','--tile-scale','1000000000',
              '--max-tile','8192','--anchor-scale','8','--max-postings','0',
              '--batch-matching','verified']
    capped=root/'capped';diagnosed=root/'diagnosed';relaxed=root/'relaxed'
    for out,flags in [(capped,[]),(diagnosed,['--diagnose-search']),(relaxed,['--max-edits','256'])]:
        run_legacy(cap_args+['-o',str(out)]+flags,check=True,capture_output=True)
        assert read_graph(out,False)[0]=={0:a,1:b}
    same_exports(capped,diagnosed,exports)
    assert metrics(diagnosed)['alignment_cap_confirmed_rejections']>0
    assert metrics(relaxed)['alignment_calls']>0
    assert len(read_graph(relaxed)[1])<len(read_graph(capped)[1])

def minimum_span_after_extension(binary,root):
    # The accepted interval is 300 bp, although exact extension of its anchor
    # core stops at the two terminal substitutions (at most 298 bp). A seed-core
    # length gate must not suppress an otherwise valid full-length alignment.
    rng=random.Random(19021)
    a=''.join(rng.choice('ACGT') for _ in range(300))
    flip=lambda c:'ACGT'[('ACGT'.index(c)+1)%4]
    b=flip(a[0])+a[1:-1]+flip(a[-1])
    paths=[]
    for i,seq in enumerate([a,b]):
        path=root/f'span_{i}.fa';path.write_text('>span\n'+seq+'\n');paths.append(path)
    listing=root/'span.list';listing.write_text(''.join(str(p)+'\n' for p in paths))
    for batch in [1,32]:
        out=root/f'span_batch{batch}'
        command=[binary,'-i',str(listing),'-o',str(out),'-t','2','--batch',str(batch),
                 '--batch-matching','verified','--tile-scale','1000000000','--max-tile','4096',
                 '--anchor-scale','8','--min-match','300','--sketch','bindash','--sketch-bins','64',
                 '--terminal-window','64']
        run_legacy(command,check=True,capture_output=True)
        decoded,columns,_=read_graph(out);assert decoded=={0:a,1:b}
        paired=[positions for positions in columns.values() if len(positions)==2]
        assert len(paired)==300,('minimum length applied to seed core before verified extension',batch,len(paired))
        assert all(positions[0][1]==positions[1][1] for positions in paired)

def consensus_checks(binary,root):
    rng=random.Random(48219);a=''.join(rng.choice('ACGT') for _ in range(3000))
    flip=lambda c:'ACGT'[('ACGT'.index(c)+1)%4]
    b=''.join(flip(base) if i%25==1 else base for i,base in enumerate(a))
    b2=b[:1500]+flip(b[1500])+b[1501:]
    c=''.join(flip(base) if i%25==11 else base for i,base in enumerate(b))
    paths=[]
    for i,seq in enumerate([a,b,b2,c]):
        path=root/f'consensus_{i}.fa';path.write_text('>consensus\n'+seq+'\n');paths.append(path)
    listing=root/'consensus.list';listing.write_text(''.join(str(p)+'\n' for p in paths))
    args=[binary,'-i',str(listing),'--tile-scale','1000000000','--max-tile','8192',
          '--anchor-scale','4','--batch-matching','verified','--representative-consensus',
          '--sketch','bindash','--sketch-bins','64','--terminal-window','64']
    outputs=[]
    for batch,threads in [(1,2),(32,1),(32,4)]:
        out=root/f'consensus_batch{batch}_t{threads}'
        run_legacy(args+['-o',str(out),'--batch',str(batch),'-t',str(threads)],check=True,capture_output=True)
        decoded,columns,_=read_graph(out);assert decoded==dict(enumerate([a,b,b2,c]))
        pairs=0
        for positions in columns.values():
            for i,(g,p) in enumerate(positions):
                for h,q in positions[i+1:]:
                    if g!=h:assert p==q;pairs+=1
        assert pairs==18000,('consensus did not recover directly verified majority match',batch,pairs)
        assert metrics(out)['consensus_changed_bases']>0
        if batch==32:outputs.append(out)
    same_exports(*outputs,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
    expanded=root/'consensus_expanded'
    run_legacy([binary,'--expand',str(outputs[0]),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
    same_exports(outputs[0],expanded,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
    assert 'matching_reference\tsubstitution-consensus' in (expanded/'format.tsv').read_text()
    # Before two independent accepted alternatives exist, A/B is a voting tie:
    # C must not be included in its own reference or admitted by transitivity.
    listing.write_text(''.join(str(paths[i])+'\n' for i in [0,1,3]))
    out=root/'consensus_no_future_member'
    run_legacy(args+['-o',str(out),'--batch','32','-t','2'],check=True,capture_output=True)
    decoded,columns,_=read_graph(out);assert decoded=={0:a,1:b,2:c}
    assert metrics(out)['batch_projection_rejected']>0

def default_pipeline_checks(binary,root,listing,sequences):
    """An ordinary invocation must reproduce the frozen best-quality profile."""
    default=root/'quality_default';explicit=root/'quality_explicit'
    quality=['--input-unit','record','--batch','32','-k','19','--anchor-scale','64',
             '--tile-scale','1024','--max-tile','4096','--min-match','128',
             '--min-anchors','3','--max-postings','64','--candidates','8',
             '--identity','.95','--max-edits','128','--sketch','bindash',
             '--sketch-k','20','--sketch-bins','64','--sketch-candidates','16',
             '--sketch-postings','256','--batch-matching','verified',
             '--rescue-anchor-scale','8','--terminal-window','64',
             '--terminal-identity','.8','--representative-consensus','--rescue-postings','shared',
             '--endpoint-search','--preserve-evidence']
    base=[binary,'-i',str(listing),'-t','2']
    subprocess.run(base+['-o',str(default)],check=True,capture_output=True)
    subprocess.run(base+['-o',str(explicit)]+quality,check=True,capture_output=True)
    exports=['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz']
    same_exports(default,explicit,exports)
    assert read_graph(default,False)[0]==dict(enumerate(sequences))
    expected={'sketch_backend':1,'sketch_bins':64,'batch_matching':2,
              'rescue_anchor_scale':8,'terminal_window':64,'terminal_identity':.8,
              'representative_consensus':1,'postcommit_recheck':0,'context_rescue':0,
              'endpoint_search':1,'preserve_evidence':1,'rescue_posting_mode':0,
              'min_span_tiles':0,'verified':1}
    for key,value in expected.items():assert metrics(default)[key]==value,(key,metrics(default)[key],value)
    assert 'matching_reference\tsubstitution-consensus' in (default/'format.tsv').read_text()
    disabled=root/'postcommit_disabled'
    subprocess.run(base+['-o',str(disabled),'--no-postcommit-recheck'],check=True,capture_output=True)
    same_exports(default,disabled,exports)
    rechecked=[]
    for threads in [1,4]:
        folder=root/f'postcommit_enabled_{threads}'
        subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                        '--postcommit-recheck'],check=True,capture_output=True)
        assert read_graph(folder,False)[0]==dict(enumerate(sequences))
        assert metrics(folder)['postcommit_recheck']==1
        rechecked.append(folder)
    same_exports(*rechecked,exports)
    traced=root/'postcommit_enabled_traced'
    subprocess.run(base+['-o',str(traced),'--postcommit-recheck','--trace-search'],check=True,capture_output=True)
    same_exports(rechecked[0],traced,exports)
    context_off=root/'context_disabled'
    subprocess.run(base+['-o',str(context_off),'--no-context-rescue'],check=True,capture_output=True)
    same_exports(default,context_off,exports)
    single=root/'context_single_batch'
    subprocess.run(base+['-o',str(single),'--context-rescue'],check=True,capture_output=True)
    same_exports(default,single,exports)
    assert metrics(single)['context_queries']==0
    contexts=[]
    for threads in [1,4]:
        folder=root/f'context_enabled_{threads}'
        subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                        '--batch','2','--context-rescue'],check=True,capture_output=True)
        assert read_graph(folder,False)[0]==dict(enumerate(sequences))
        assert metrics(folder)['context_rescue']==1 and metrics(folder)['context_windows']>0
        contexts.append(folder)
    same_exports(*contexts,exports)
    endpoint_off=root/'endpoint_disabled'
    subprocess.run(base+['-o',str(endpoint_off),'--no-endpoint-search'],check=True,capture_output=True)
    assert metrics(endpoint_off)['endpoint_search']==0
    assert metrics(endpoint_off)['preserve_evidence']==0
    assert read_graph(endpoint_off,False)[0]==dict(enumerate(sequences))
    both_off=root/'endpoint_and_evidence_disabled'
    subprocess.run(base+['-o',str(both_off),'--no-endpoint-search','--no-preserve-evidence'],
                   check=True,capture_output=True)
    same_exports(endpoint_off,both_off,exports)
    endpoints=[]
    for threads in [1,4]:
        folder=root/f'endpoint_enabled_{threads}'
        subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                        '--endpoint-search','--no-preserve-evidence'],check=True,capture_output=True)
        assert read_graph(folder,False)[0]==dict(enumerate(sequences))
        assert metrics(folder)['endpoint_search']==1
        assert metrics(folder)['preserve_evidence']==0
        endpoints.append(folder)
    same_exports(*endpoints,exports)
    endpoint_trace=root/'endpoint_traced'
    subprocess.run(base+['-o',str(endpoint_trace),'--endpoint-search','--no-preserve-evidence','--trace-search'],
                   check=True,capture_output=True)
    same_exports(endpoints[0],endpoint_trace,exports)
    evidence_off=root/'evidence_disabled'
    subprocess.run(base+['-o',str(evidence_off),'--no-preserve-evidence'],
                   check=True,capture_output=True)
    same_exports(endpoints[0],evidence_off,exports)
    endpoint_evidence_off=root/'endpoint_evidence_disabled'
    subprocess.run(base+['-o',str(endpoint_evidence_off),'--endpoint-search',
                        '--no-preserve-evidence'],check=True,capture_output=True)
    same_exports(endpoints[0],endpoint_evidence_off,exports)
    evidence_outputs=[]
    for threads in [1,4]:
        folder=root/f'evidence_enabled_{threads}'
        subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                        '--endpoint-search','--preserve-evidence'],check=True,capture_output=True)
        assert read_graph(folder,False)[0]==dict(enumerate(sequences))
        measured=metrics(folder)
        assert measured['endpoint_search']==1 and measured['preserve_evidence']==1
        assert measured['verified']==1
        evidence_outputs.append(folder)
    same_exports(*evidence_outputs,exports)
    same_exports(default,evidence_outputs[0],exports)
    evidence_trace=root/'evidence_traced'
    subprocess.run(base+['-o',str(evidence_trace),'--endpoint-search','--preserve-evidence',
                        '--trace-search'],check=True,capture_output=True)
    same_exports(evidence_outputs[0],evidence_trace,exports)
    assert read_graph(evidence_trace,False)[0]==dict(enumerate(sequences))
    for mode,number in [('target',1),('expanded',2)]:
        posting_outputs=[]
        for threads in [1,4]:
            folder=root/f'posting_{mode}_{threads}'
            subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                            '--rescue-postings',mode,'--trace-search'],check=True,capture_output=True)
            assert read_graph(folder,False)[0]==dict(enumerate(sequences))
            m=metrics(folder)
            assert m['rescue_posting_mode']==number
            assert m['dense_postings_kept']>=m['dense_postings_shared']
            assert m['dense_postings_kept']<=m['dense_postings_offered']
            posting_outputs.append(folder)
        same_exports(*posting_outputs,exports)
    combined=root/'context_and_recheck'
    subprocess.run(base+['-o',str(combined),'--batch','2','--context-rescue','--postcommit-recheck','--endpoint-search'],
                   check=True,capture_output=True)
    assert read_graph(combined,False)[0]==dict(enumerate(sequences))
    combined_evidence=[]
    for threads in [1,4]:
        folder=root/f'context_recheck_evidence_{threads}'
        subprocess.run([binary,'-i',str(listing),'-o',str(folder),'-t',str(threads),
                        '--batch','2','--context-rescue','--postcommit-recheck',
                        '--endpoint-search','--preserve-evidence'],check=True,capture_output=True)
        assert read_graph(folder,False)[0]==dict(enumerate(sequences))
        measured=metrics(folder)
        for flag in ['context_rescue','postcommit_recheck','endpoint_search','preserve_evidence','verified']:
            assert measured[flag]==1,(flag,measured[flag])
        combined_evidence.append(folder)
    same_exports(*combined_evidence,exports)
    # Explicit disabling affects only consensus; it must not erase the other
    # quality defaults or mislabel stored-reference metadata during expansion.
    off=root/'quality_consensus_off';expanded=root/'quality_consensus_off_expanded'
    subprocess.run(base+['-o',str(off),'--no-representative-consensus'],check=True,capture_output=True)
    assert read_graph(off,False)[0]==dict(enumerate(sequences))
    expected['representative_consensus']=0
    for key,value in expected.items():assert metrics(off)[key]==value,(key,metrics(off)[key],value)
    for key in ['consensus_dense_profiles','consensus_changed_bases','consensus_profile_buffer_bytes']:
        assert metrics(off)[key]==0
    subprocess.run([binary,'--expand',str(off),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
    same_exports(off,expanded,exports)
    assert 'matching_reference\tactual-representative' in (expanded/'format.tsv').read_text()
    # Explicitly requested dependent options do not silently disappear when a
    # conflicting mode is requested. Only implicit evidence follows endpoint off.
    for name,flags in [('whole',['--batch-matching','whole']),
                       ('local',['--batch-matching','local']),
                       ('none',['--sketch','none']),
                       ('dense',['--anchor-scale','8']),
                       ('recheck_without_batch',['--postcommit-recheck','--no-within-batch']),
                       ('evidence_without_endpoint',['--no-endpoint-search','--preserve-evidence']),
                       ('evidence_endpoint_disabled',['--endpoint-search','--preserve-evidence',
                                                      '--no-endpoint-search']),
                       ('context_too_small',['--context-rescue','--max-tile','256'])]:
        result=subprocess.run(base+['-o',str(root/('invalid_default_'+name))]+flags,capture_output=True)
        assert result.returncode!=0,(name,'incompatible quality options accepted')
    print('default quality profile, explicit consensus opt-out and option compatibility passed')

def main():
    binary=str(pathlib.Path(sys.argv[1]).absolute());rng=random.Random(7137)
    raw={name:''.join(rng.choice('ACGT') for _ in range(length)) for name,length in [('A',1800),('B',2200),('C',1700),('X',700),('Y',500)]}
    arrangements=[['A','B','C'],['A','X','B','C'],['A','X','B','C'],['A','X','X','B','C'],['A','-B','C'],['Y','A','B','C']]
    sequences=[];truth=[]
    for genome,arrangement in enumerate(arrangements):
        seq='';mapping=[]
        for token in arrangement:
            reverse=token.startswith('-');name=token.lstrip('-');part=raw[name];coords=[(name,i) for i in range(len(part))]
            if genome==2:
                part=''.join(('ACGT'[('ACGT'.index(c)+1)%4] if i%113==37 else c) for i,c in enumerate(part))
            if reverse:part=rc(part);coords=coords[::-1]
            seq+=part;mapping+=coords
        sequences.append(seq);truth.append(mapping)
    # Indels and reverse partial occurrences exercise CIGAR projection through
    # boundaries introduced by later batches.
    base=sequences[0];mapping=truth[0]
    sequences.append(base[:2150]+'GTC'+base[2150:2910]+base[2917:])
    truth.append(mapping[:2150]+[('new_indel',i) for i in range(3)]+mapping[2150:2910]+mapping[2917:])
    sequences.append(rc(base[213:4917]));truth.append(mapping[213:4917][::-1])
    known_bases=sum(map(len,sequences))
    # Non-DNA ambiguity symbols, duplicate contig names, short fragments, gzip.
    sequences.extend(['ACGTRYSWKMBDHVN','ACGT']);truth.extend([[('amb',i) for i in range(15)],[('short',i) for i in range(4)]])
    truth_columns=collections.defaultdict(collections.Counter)
    for genome,mapping in enumerate(truth):
        for coordinate in mapping:truth_columns[coordinate][genome]+=1
    true_pairs=sum((sum(counts.values())**2-sum(n*n for n in counts.values()))//2 for counts in truth_columns.values())
    with tempfile.TemporaryDirectory(prefix='block_graph_test_') as temporary:
        root=pathlib.Path(temporary);files=[]
        for i,s in enumerate(sequences):
            path=root/(str(i)+'.fa.gz');files.append(str(path))
            with gzip.open(path,'wt') as f:f.write('>duplicate_name\n'+s+'\n')
        listing=root/'input.list';listing.write_text('\n'.join(files)+'\n');outputs=[]
        default_pipeline_checks(binary,root,listing,sequences)
        original=list(range(len(sequences)));shuffled=original[:]
        random.Random(193).shuffle(shuffled)
        cases=[(1,3,'original',original),(4,3,'original',original),
               (2,1,'original',original),(2,8,'original',original),
               (2,3,'reverse',original[::-1]),(2,3,'shuffled',shuffled)]
        for threads,batch,order_name,order in cases:
            out=root/f'out_{threads}_{batch}_{order_name}'
            case_listing=root/f'{order_name}.list'
            case_listing.write_text('\n'.join(files[i] for i in order)+'\n')
            command=[binary,'-i',str(case_listing),'-o',str(out),'-t',str(threads),'--batch',str(batch),'--anchor-scale','8','--tile-scale','256','--max-tile','1024','--min-match','80','--identity','.95','--max-postings','0']
            run_legacy(command,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            decoded,columns,occ=read_graph(out);assert decoded==dict(enumerate(sequences[i] for i in order))
            if threads==1:
                traced=root/'traced';trace_command=command[:]
                trace_command[trace_command.index('-o')+1]=str(traced)
                run_legacy(trace_command+['--trace-search'],check=True,capture_output=True)
                same_exports(out,traced,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
                origins={}
                with (traced/'trace_origins.tsv').open() as f:
                    for row in csv.DictReader(f,delimiter='\t'):
                        assert row['node'] not in origins
                        s=decoded[int(row['contig'])][int(row['start']):int(row['end'])]
                        origins[row['node']]=rc(s) if row['strand']=='-' else s
                stages=collections.Counter()
                with (traced/'trace_search.tsv').open() as f:
                    for row in csv.DictReader(f,delimiter='\t'):
                        stages[row['stage']]+=1
                        q=origins[row.get('coordinate_query',row['query'])][int(row['qb']):int(row['qe'])]
                        # Query-level failures have no target (UINT32_MAX),
                        # e.g. query_short/query_ambiguous/sketch_empty.
                        if int(row['block']) == 2**32-1:
                            assert row['cigar']=='.',row
                            continue
                        r=origins[row['target_space']+row['block']][int(row['rb']):int(row['re'])]
                        if row['strand']=='-':q=rc(q)
                        if row['cigar']!='.':
                            qp=rp=0
                            for n,op in re.findall(r'(\d+)([=XID])',row['cigar']):
                                n=int(n)
                                if op=='=':assert q[qp:qp+n]==r[rp:rp+n],row
                                if op!='D':qp+=n
                                if op!='I':rp+=n
                            assert (qp,rp)==(len(q),len(r)),row
                assert all(stages[s]>0 for s in ['hits','chain','candidate','aligned','exact','committed']),stages
                with (traced/'trace_batches.tsv').open() as f:
                    batch_rows=list(csv.DictReader(f,delimiter='\t'))
                assert int(batch_rows[0]['snapshot_representatives'])==0
                assert [int(r.get('sequences',r.get('genomes'))) for r in batch_rows]==[3,3,3,1]
            reference=root/f'reference_{threads}_{batch}_{order_name}'
            reference_command=command[:];reference_command[reference_command.index('-o')+1]=str(reference)
            run_legacy(reference_command+['--reference-search'],check=True,capture_output=True)
            same_exports(out,reference,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            for counter in ['posting_visits','anchor_hits','candidate_groups','support_pruned_groups','alignment_calls','alignment_input_bases']:
                assert metrics(out)[counter]==metrics(reference)[counter],('search work changed',counter)
            assert metrics(out)['sorted_anchor_hits']<=metrics(reference)['sorted_anchor_hits']
            uncached=root/f'uncached_{threads}_{batch}_{order_name}'
            uncached_command=command[:];uncached_command[uncached_command.index('-o')+1]=str(uncached)
            run_legacy(uncached_command+['--no-query-reuse'],check=True,capture_output=True)
            same_exports(out,uncached,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            for counter in ['postings','omitted_postings','variant_postings','variant_seed_records','exact_tile_bases','snapshot_matched_bases','batch_shared_bases']:
                assert metrics(out)[counter]==metrics(uncached)[counter],('query sharing changed graph statistics',counter)
            assert metrics(out)['posting_visits']<=metrics(uncached)['posting_visits']
            assert metrics(out)['alignment_calls']<=metrics(uncached)['alignment_calls']
            # Compact paths retain the same coordinates/CIGARs. Materialization
            # must reproduce every byte of the normal exported graph.
            compact=root/f'compact_{threads}_{batch}_{order_name}'
            compact_command=command[:];compact_command[compact_command.index('-o')+1]=str(compact)
            run_legacy(compact_command+['--compact-paths'],check=True,capture_output=True)
            assert not (compact/'occurrences.tsv.gz').exists() and not (compact/'edges.tsv.gz').exists()
            assert metrics(compact)['occurrences']==metrics(out)['occurrences']
            assert metrics(compact)['materialized_occurrences']==0 and metrics(compact)['verified']==1
            same_exports(out,compact,['blocks.fa.gz','intervals.tsv.gz'])
            expanded=root/f'expanded_{threads}_{batch}_{order_name}'
            run_legacy([binary,'--expand',str(compact),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
            same_exports(out,expanded,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            correct=wrong=0;covered=set()
            for positions in columns.values():
                positions=[(order[g],p) for g,p in positions]
                for i,(g,p) in enumerate(positions):
                    for h,q in positions[i+1:]:
                        if g==h:continue
                        if truth[g][p]==truth[h][q]:correct+=1;covered.add((g,p));covered.add((h,q))
                        else:wrong+=1
            precision=correct/(correct+wrong) if correct+wrong else 0
            pair_recall=correct/true_pairs
            recall=len(covered)/known_bases
            assert precision>.99,(precision,correct,wrong)
            assert recall>.55,(recall,threads,batch)
            # Both inserted repeat copies must participate in shared blocks.
            first=sum((3,p) in covered for p in range(1800,2500));second=sum((3,p) in covered for p in range(2500,3200))
            assert min(first,second)>300,(first,second)
            outputs.append(out)
            print(json.dumps({'threads':threads,'batch':batch,'order':order_name,'precision':precision,'pair_recall':pair_recall,'pair_f1':2*precision*pair_recall/(precision+pair_recall),'shared_base_coverage':recall,'correct_pairs':correct,'wrong_pairs':wrong,'true_pairs':true_pairs,'repeat_shared_bases':[first,second]}))
        for filename in ['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz']:
            with gzip.open(outputs[0]/filename,'rb') as a,gzip.open(outputs[1]/filename,'rb') as b:assert a.read()==b.read(),('thread nondeterminism',filename)
        # Genuine Sketch gating must execute, reconstruct exactly and stay
        # deterministic with worker count, query reuse and retrieval backend.
        for backend in ['bindash','kssd']:
            fast=root/f'sketch_{backend}';slow=root/f'sketch_{backend}_reference'
            args=[binary,'-i',str(listing),'--batch','3','--sketch',backend,
                  '--sketch-candidates','2','--sketch-postings','2','--trace-search']
            run_legacy(args+['-o',str(fast),'-t','4'],check=True,capture_output=True)
            run_legacy(args+['-o',str(slow),'-t','1','--reference-search','--no-query-reuse',
                                 '--sketch-bins','4096'],
                           check=True,capture_output=True)
            same_exports(fast,slow,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            assert read_graph(fast,False)[0]==dict(enumerate(sequences))
            m=metrics(fast)
            if backend=='bindash':
                assert m['sketch_bins']==4096
                with (fast/'sketch.tsv').open() as f:
                    config={r['parameter']:r['value'] for r in csv.DictReader(f,delimiter='\t')}
                assert config['bindash_bins']=='4096' and config['bindash_bits']=='16'
            assert m['sketch_queries']>0 and m['sketch_posting_visits']>0 and m['sketch_selected_candidates']>0
            assert m['sketch_rejected_anchor_hits']>0 and m['sketch_fallbacks']==0
            assert m['sketch_postings']>0 and m['sketch_local_postings']>0
            for counter in ['sketch_postings','sketch_omitted_postings','sketch_local_postings']:
                assert m[counter]==metrics(slow)[counter]
            with (fast/'trace_search.tsv').open() as f:
                assert any(r['stage']=='sketch' for r in csv.DictReader(f,delimiter='\t'))
            compact=root/f'sketch_{backend}_compact';expanded=root/f'sketch_{backend}_expanded'
            run_legacy(args+['-o',str(compact),'-t','2','--compact-paths'],check=True,capture_output=True)
            run_legacy([binary,'--expand',str(compact),'-o',str(expanded),'-t','2'],check=True,capture_output=True)
            same_exports(fast,expanded,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            assert (expanded/'sketch.tsv').read_bytes()==(compact/'sketch.tsv').read_bytes()
        # Deliberately short tiles and an empty sketch must not produce false
        # homology. Fallback is explicit and independently counted.
        fallback=root/'sketch_fallback'
        run_legacy([binary,'-i',str(listing),'-o',str(fallback),'-t','2','--sketch','kssd',
                        '--sketch-empty-fallback','--batch','3'],check=True,capture_output=True)
        assert read_graph(fallback,False)[0]==dict(enumerate(sequences))
        assert metrics(fallback)['sketch_fallbacks']>0
        # Finite posting caps, duplicate query groups, variant seed replays and
        # different support thresholds must agree with unshared sort-all search.
        for cap,minimum in [(1,2),(2,3),(8,5),(64,3)]:
            fast=root/f'capped_{cap}';slow=root/f'capped_reference_{cap}'
            args=[binary,'-i',str(listing),'-t','4','--batch','3','--anchor-scale','4',
                  '--tile-scale','256','--max-tile','1024','--min-match','80','--min-anchors',str(minimum),'--max-postings',str(cap)]
            run_legacy(args+['-o',str(fast)],check=True,capture_output=True)
            serial_args=list(args);serial_args[serial_args.index('-t')+1]='1'
            run_legacy(serial_args+['-o',str(slow),'--reference-search','--no-query-reuse'],check=True,capture_output=True)
            same_exports(fast,slow,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
            for counter in ['postings','omitted_postings','variant_postings','variant_seed_records']:
                assert metrics(fast)[counter]==metrics(slow)[counter],('capped projection replay changed',counter)
        # Refuse overwrite, reject malformed inputs and unsafe zero parameters.
        failed=run_legacy([binary,'-i',str(listing),'-o',str(outputs[0])],capture_output=True)
        assert failed.returncode!=0
        failed=run_legacy([binary,'-i',str(listing),'-o',str(root/'zero'),'--anchor-scale','0'],capture_output=True)
        assert failed.returncode!=0
        # More than 32768 intervals in a single contig crosses the parallel
        # export buffer boundary, including its carry-over adjacency.
        large=root/'ambiguous.fa';large.write_text('>large\n'+'N'*2200001+'\n>tail\nACGTRYSWKMBDHVN\n')
        large_list=root/'large.list';large_list.write_text(str(large)+'\n');large_out=root/'large'
        run_legacy([binary,'-i',str(large_list),'-o',str(large_out),'-t','4','--max-tile','64','--min-match','80'],check=True,capture_output=True)
        decoded,_,_=read_graph(large_out,False);assert decoded=={0:'N'*2200001,1:'ACGTRYSWKMBDHVN'}
        large_compact=root/'large_compact';large_expanded=root/'large_expanded'
        run_legacy([binary,'-i',str(large_list),'-o',str(large_compact),'-t','4','--max-tile','64','--min-match','80','--compact-paths'],check=True,capture_output=True)
        run_legacy([binary,'--expand',str(large_compact),'-o',str(large_expanded),'-t','4'],check=True,capture_output=True)
        same_exports(large_out,large_expanded,['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'])
        unknown=root/'unknown.fa';unknown.write_text('>one\n'+raw['A']+'N'*512+raw['B']+'\n>two\n'+raw['A']+'N'*512+raw['B']+'\n')
        unknown_list=root/'unknown.list';unknown_list.write_text(str(unknown)+'\n');unknown_out=root/'unknown'
        run_legacy([binary,'-i',str(unknown_list),'-o',str(unknown_out),'-t','4'],check=True,capture_output=True)
        decoded,columns,_=read_graph(unknown_out);assert decoded[0]==decoded[1]==raw['A']+'N'*512+raw['B']
        for positions in columns.values():
            if any(1800<=position<2312 for _,position in positions):assert len(positions)==1,'unknown bases falsely shared'
        lowercase=root/'lowercase.fa';lowercase.write_text('>lower\nacgtryswkmbdhvn\n')
        lowercase_list=root/'lowercase.list';lowercase_list.write_text(str(lowercase)+'\n')
        lowercase_out=root/'lowercase'
        run_legacy([binary,'-i',str(lowercase_list),'-o',str(lowercase_out)],check=True,capture_output=True)
        assert read_graph(lowercase_out,False)[0]=={0:'ACGTRYSWKMBDHVN'}
        invalid=root/'invalid.fa';invalid.write_text('>bad\nACGT!ACGT\n');invalid_list=root/'invalid.list';invalid_list.write_text(str(invalid)+'\n')
        failed=run_legacy([binary,'-i',str(invalid_list),'-o',str(root/'invalid_out')],capture_output=True)
        assert failed.returncode!=0
        fuzz_expansion(binary,root)
        batch_local_checks(binary,root)
        minimum_span_after_extension(binary,root)
        consensus_checks(binary,root)

if __name__=='__main__':main()
