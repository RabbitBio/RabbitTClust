"""Experimental FASTA -> positional DNA search -> fixed-profile MSA -> DNJ.

Only the supplied fixed DNA library is a reusable resource. Input assemblies
are scanned on every invocation; no cached test hits or alignments are read.
Seed windows are candidates, not accepted marker calls. Missing window hits
and hits touching a window boundary trigger full-contig profile-search fallback.
This prefilter is heuristic: retaining a hit does not prove that an unseeded
second copy cannot exist. Compare calls as well as tree quality before adoption.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from dna_distance import pairwise_p_distance, read_alignment, from_counts
from marker_columns import partial_hits, read_stockholm, supported_columns

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _marker_seed import Index, extract_regions, project_columns, pairwise_counts


def put(path, value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def fasta(path):
    name,parts=None,[]
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('>'):
                if name is not None: yield name,''.join(parts)
                name,parts=line[1:].split()[0],[]
            else: parts.append(line.strip())
    if name is not None: yield name,''.join(parts)


def read_hits(path,widths):
    hits=[]
    with Path(path).open() as stream:
        for line in stream:
            if not line.strip() or line.startswith('#'): continue
            f=line.split(maxsplit=15)
            if len(f)<15: raise ValueError('Malformed nhmmer row')
            contig,gene=f[0],f[2]
            hf,ht,af,at,ef,et,length=map(int,f[4:11])
            strand=f[11]
            start,end=min(af,at)-1,max(af,at)
            if gene not in widths or not 1<=hf<=ht<=widths[gene] or strand not in ('+','-'):
                raise ValueError('Invalid profile coordinates')
            if not 0<=start<end<=length or (strand=='+')!=(af<=at):
                raise ValueError('Invalid target coordinates')
            hits.append(dict(gene=gene,contig=contig,start=start,end=end,strand=strand,
                hmm_start=hf-1,hmm_end=ht,coverage=(ht-hf+1)/widths[gene],target_length=length,
                evalue=float(f[12]),score=float(f[13]),bias=float(f[14]),
                envelope_from=ef,envelope_to=et))
    return hits


def select_hits(hits):
    """Same complete-marker acceptance and copy/overlap rules as the baseline."""
    groups=defaultdict(list)
    for h in hits:
        if h['evalue']<=1e-7 and h['coverage']>=.70: groups[h['gene']].append(h)
    chosen={}
    for gene,rows in groups.items():
        loci=[]
        for h in sorted(rows,key=lambda h:(-h['score'],h['contig'],h['start'],h['strand'])):
            if not any(h['contig']==o['contig'] and h['strand']==o['strand'] and
                max(0,min(h['end'],o['end'])-max(h['start'],o['start']))>=
                .5*min(h['end']-h['start'],o['end']-o['start']) for o in loci): loci.append(h)
        if len(loci)==1: chosen[gene]=loci[0]
    conflicts=set()
    for a,ha in chosen.items():
        for b,hb in chosen.items():
            if a<b and ha['contig']==hb['contig'] and min(ha['end'],hb['end'])-max(ha['start'],hb['start'])>20:
                conflicts.update((a,b))
    return {g:h for g,h in chosen.items() if g not in conflicts}


def restore_hit(hit, window):
    """Map one independently verified window to original forward coordinates."""
    i,contig,a,b,length,sequence=window
    boundary=(a>0 and hit['start']<32) or (b<length and len(sequence)-hit['end']<32)
    result=dict(hit,contig=contig,start=a+hit['start'],end=a+hit['end'],target_length=length,
        envelope_from=hit['envelope_from']+a,envelope_to=hit['envelope_to']+a)
    return i,result,boundary


def complete_missing(raw):
    complete=raw.copy()
    missing=np.argwhere(np.triu(~np.isfinite(raw),1))
    if not len(missing): return complete,0
    rows,cols=np.where(np.isfinite(raw)&~np.eye(len(raw),dtype=bool))
    # Explicit stored zero edges must remain zero edges, not absent edges.
    graph=csr_matrix((raw[rows,cols],(rows,cols)),shape=raw.shape)
    for i in np.unique(missing[:,0]):
        distances=dijkstra(graph,directed=False,indices=int(i))
        for _,j in missing[missing[:,0]==i]:
            if not np.isfinite(distances[j]): raise ValueError('Disconnected DNA evidence; no complete tree')
            complete[i,j]=complete[j,i]=distances[j]
    return complete,len(missing)


class MemoryBudget:
    """Admission control for estimated DP working sets, independent of evidence."""
    def __init__(self,gib):
        if not np.isfinite(gib) or gib <= 0:
            raise ValueError('Positive finite DP memory budget required')
        self.capacity=int(gib*2**30); self.free=self.capacity
        self.condition=threading.Condition()

    def acquire(self,estimate):
        amount=min(self.capacity,max(1,int(estimate)))
        with self.condition:
            self.condition.wait_for(lambda:self.free>=amount)
            self.free-=amount
        return amount

    def release(self,amount):
        with self.condition:
            self.free+=amount; self.condition.notify_all()


def run(args):
    if args.codon_positions!='all' and (args.extra_loci or args.refine_rounds):
        raise ValueError('Codon-position ablation currently requires unchanged marker-only DNJ')
    started=time.perf_counter()
    out=args.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    for name in ('windows','search','fallback','alignments'): (out/name).mkdir()
    with args.manifest.open() as stream: data=list(csv.DictReader(stream,delimiter='\t'))
    labels=[r['taxon'] for r in data]
    if len(labels)<3 or len(set(labels))!=len(labels): raise ValueError('At least three uniquely labelled inputs required')
    for r in data:
        stat=Path(r['path']).stat()
        if ('bytes' in r and stat.st_size!=int(r['bytes'])) or ('mtime_ns' in r and stat.st_mtime_ns!=int(r['mtime_ns'])):
            raise ValueError('Input manifest no longer matches FASTA')
    profiles=json.loads((args.library/'profiles.json').read_text())['profiles']
    genes=[r['gene'] for r in profiles]; widths={r['gene']:r['columns'] for r in profiles}
    partial_genes=set(genes if args.partial_markers is None else args.partial_markers)
    if partial_genes-set(genes): raise ValueError('Unknown partial marker')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',LC_ALL='C')
    memory=MemoryBudget(args.dp_memory_gib)
    times={}
    def stage(name,begin):
        times[name]=time.perf_counter()-begin
        put(out/'status.json',dict(stage=name,seconds=time.perf_counter()-started,timings=times))
        print(name,round(times[name],3),'s',flush=True)
    begin=time.perf_counter()
    refs=[]
    profile_context={}
    for gene in genes:
        refs.extend((gene,s) for name,s in fasta(args.library/'reference_dna'/(gene+'.fna')))
        profile_context[gene]=next(int(line.split()[1]) for line in (args.library/'profiles'/(gene+'.hmm')).read_text().splitlines() if line.startswith('MAXL'))
    index=Index(refs,args.seed_length,64,3,128)
    if args.profile_context: index.set_padding(profile_context)
    index_stats=index.stats(); stage('index',begin)
    begin=time.perf_counter()
    scanned=index.scan([r['path'] for r in data],args.threads)
    stage('scan',begin)
    begin=time.perf_counter()
    windows={}; window_aliases={}; unique_window_count=0; job_cost={}; job_metrics={}
    def window_jobs(reports,prefix):
        nonlocal unique_window_count
        per_gene=defaultdict(list)
        exact={}
        for i,report in enumerate(reports):
            for j,w in enumerate(report['windows']):
                gene,contig,a,b,length,sequence=w
                name=f'{prefix}W{i}_{j}'
                windows[name]=(i,contig,a,b,length,sequence)
                # Reuse only identical DNA under the SAME profile. Preserve
                # every occurrence, coordinate and alternative-copy check.
                key=(gene,sequence)
                previous=exact.get(key) if not args.no_window_dedup else None
                if previous is None:
                    exact[key]=name; window_aliases[name]=[name]
                    per_gene[gene].append(name); unique_window_count+=1
                else: window_aliases[previous].append(name)
        # Balance estimated profile DP work, not merely the number of FASTA
        # records. Long profiles no longer monopolize the tail of a batch.
        total=sum(widths[g]*len(windows[n][5]) for g,names in per_gene.items() for n in names)
        budget=max(1,total/(4*args.threads))
        jobs=[]
        for gene,names in per_gene.items():
            batches=[]; chunk=[]; work=0
            for name in names:
                chunk.append(name); work+=widths[gene]*len(windows[name][5])
                if work>=budget or len(chunk)>=args.search_batch:
                    batches.append(chunk);chunk=[];work=0
            if chunk: batches.append(chunk)
            for batch,chunk in enumerate(batches):
                tag=f'{prefix}{gene}_{batch}'
                source=out/'windows'/(tag+'.fna')
                with source.open('x') as stream:
                    for name in chunk: stream.write('>'+name+'\n'+windows[name][5]+'\n')
                estimate=64*2**20+16*widths[gene]*min(4*widths[gene],max(len(windows[n][5]) for n in chunk))
                jobs.append((tag,args.library/'profiles'/(gene+'.hmm'),source,estimate))
                job_cost[tag]=sum(widths[gene]*len(windows[n][5]) for n in chunk)
        jobs.sort(key=lambda job:-job_cost[job[0]])
        return jobs
    jobs=window_jobs(scanned,'first_')
    def search_job(job):
        tag,hmm,source,estimate=job
        target=out/'search'/(tag+'.tbl')
        command=[str(args.hmmer/'nhmmer'),'--cpu','0','--seed','42','--dna','--tformat','fasta',
            '-Z','10','-E','1e-7','--incE','1e-7','--noali','--tblout',str(target),'-o',os.devnull,str(hmm),str(source)]
        queued=time.perf_counter();admitted=memory.acquire(estimate);launched=time.perf_counter()
        try:
            with (out/'search'/(tag+'.log')).open('x') as log:
                subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
        finally: memory.release(admitted)
        job_metrics[tag]=dict(admission_wait_seconds=launched-queued,execution_seconds=time.perf_counter()-launched)
        return tag,read_hits(target,widths)
    found=[[] for _ in data]; boundary=[set() for _ in data]
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        for tag,hits in pool.map(search_job,jobs):
            for h in hits:
                for name in window_aliases[h['contig']]:
                    i,restored,edge=restore_hit(h,windows[name])
                    if edge: boundary[i].add(h['gene'])
                    found[i].append(dict(restored,source='seed_window'))
    stage('window_profile_search',begin)
    # Recover short/divergent loci using a more sensitive positional index,
    # ONLY for marker/sample combinations with no significant first-pass hit.
    # No sketch/tree/reference-score parameter is consulted.
    if args.sensitive_seed_length:
        begin=time.perf_counter()
        needed=[sorted(set(genes)-{h['gene'] for h in hs if h['evalue']<=1e-7}) for hs in found]
        sensitive=Index(refs,args.sensitive_seed_length,64,3,128)
        if args.profile_context: sensitive.set_padding(profile_context)
        extra=sensitive.scan([r['path'] for r in data],args.threads,needed)
        jobs=window_jobs(extra,'sensitive_')
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            for tag,hits in pool.map(search_job,jobs):
                for h in hits:
                    for name in window_aliases[h['contig']]:
                        i,restored,edge=restore_hit(h,windows[name])
                        if edge: boundary[i].add(h['gene'])
                        found[i].append(dict(restored,source='sensitive_seed_window'))
        stage('sensitive_window_search',begin)
    begin=time.perf_counter()
    fallback=[]; fallback_needed=[]
    for i,hits in enumerate(found):
        missing=set(genes)-{h['gene'] for h in hits if h['evalue']<=1e-7}
        # A cropped target can change HMMER's domain decomposition. Re-run
        # competing/fragmented hits in original contig context; do NOT join
        # their coordinate spans into manufactured full-marker coverage.
        fragmented=set()
        if args.fragment_fallback:
            for gene in genes:
                loci=[]
                for h in sorted((h for h in hits if h['gene']==gene),key=lambda h:-h['score']):
                    if not any(h['contig']==o['contig'] and h['strand']==o['strand'] and
                        max(0,min(h['end'],o['end'])-max(h['start'],o['start']))>=
                        .5*min(h['end']-h['start'],o['end']-o['start']) for o in loci): loci.append(h)
                if len(loci)>1: fragmented.add(gene)
        needed=missing|boundary[i]|fragmented
        if needed: fallback_needed.append((i,needed))
    # A profile bundle is a sequence of independent HMM searches. Split it
    # by estimated DNA/profile work, retaining WHOLE original contigs and
    # identical per-profile settings. This removes long serial bundle tails
    # without cropping target context or relaxing any biological criterion.
    input_sizes=[Path(r['path']).stat().st_size for r in data]
    total_fallback_work=sum(input_sizes[i]*sum(widths[g] for g in needed) for i,needed in fallback_needed)
    fallback_budget=max(1,total_fallback_work/(4*args.threads))
    for i,needed in fallback_needed:
        batches=[]; chunk=[]; work=0
        for gene in genes:
            if gene not in needed: continue
            cost=input_sizes[i]*widths[gene]
            if chunk and work+cost>fallback_budget:
                batches.append(chunk); chunk=[];work=0
            chunk.append(gene);work+=cost
        if chunk: batches.append(chunk)
        for batch,selected in enumerate(batches):
            tag=f'fallback_{i}_{batch}'; hmm=out/'fallback'/(tag+'.hmm')
            hmm.write_text(''.join((args.library/'profiles'/(g+'.hmm')).read_text() for g in selected))
            largest=max(widths[g] for g in selected)
            fallback.append((i,set(selected),(tag,hmm,Path(data[i]['path']),64*2**20+64*largest*largest)))
    fallback.sort(key=lambda x:-input_sizes[x[0]]*sum(widths[g] for g in x[1]))
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        for (i,needed,job),(tag,hits) in zip(fallback,pool.map(search_job,[x[2] for x in fallback])):
            found[i]=[h for h in found[i] if h['gene'] not in needed]
            for h in hits: h['source']='full_search_fallback'
            found[i].extend(hits)
    stage('fallback_search',begin)
    begin=time.perf_counter()
    calls=[]; requested=[]; records={g:{} for g in genes}
    for i,hits in enumerate(found):
        accepted=select_hits(hits)
        partial,skipped=partial_hits(hits,accepted,partial_genes)
        selected=[dict(h,full=True) for h in accepted.values()]+[dict(h,full=False) for h in partial.values()]
        selected.sort(key=lambda h:genes.index(h['gene']))
        calls.append(selected)
        requested.append([(h['contig'],h['start'],h['end'],h['target_length'],h['strand']=='-') for h in selected])
    sequences=extract_regions([r['path'] for r in data],requested,args.threads)
    for i,(selected,seqs) in enumerate(zip(calls,sequences)):
        for hit,seq in zip(selected,seqs): records[hit['gene']][labels[i]]=(seq,hit)
    stage('extraction',begin)
    begin=time.perf_counter()
    align_jobs=[]; duplicate_maps={}
    alignment_work=sum(widths[g]*sum(len(s) for s in {seq for seq,h in items.values()}) for g,items in records.items())
    align_budget=max(1,alignment_work/(4*args.threads))
    for gene,items in records.items():
        unique={}; aliases={}
        for label,(sequence,hit) in items.items():
            if sequence not in unique: unique[sequence]=label
            aliases[label]=unique[sequence]
        duplicate_maps[gene]=aliases
        pairs=[(label,seq) for seq,label in unique.items()]
        batches=[]; chunk=[]; work=0
        for pair in pairs:
            chunk.append(pair); work+=widths[gene]*len(pair[1])
            if work>=align_budget or len(chunk)>=args.align_batch:
                batches.append(chunk);chunk=[];work=0
        if chunk: batches.append(chunk)
        for batch,selected in enumerate(batches):
            tag=f'{gene}_{batch}'
            path=out/'alignments'/(tag+'.fna')
            with path.open('x') as stream:
                for label,seq in selected: stream.write('>'+label+'\n'+seq+'\n')
            estimate=64*2**20+16*widths[gene]*max(len(seq) for label,seq in selected)
            align_jobs.append((gene,tag,path,estimate))
    def align_job(job):
        gene,tag,source,estimate=job; stock=out/'alignments'/(tag+'.sto')
        admitted=memory.acquire(estimate)
        try:
            with stock.open('x') as stream,(out/'alignments'/(tag+'.log')).open('x') as log:
                subprocess.run([str(args.hmmer/'hmmalign'),'--dna','--outformat','Stockholm',
                    str(args.library/'profiles'/(gene+'.hmm')),str(source)],env=env,stdout=stream,stderr=log,check=True,timeout=600)
        finally: memory.release(admitted)
        aligned,posterior,rf=read_stockholm(stock)
        expected=dict(fasta(source))
        if set(aligned)!=set(expected): raise ValueError('Profile alignment lost or added samples')
        return gene,aligned,posterior,rf
    evidence={g:{} for g in genes}
    alignment_prepared=time.perf_counter()
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        for gene,aligned,posterior,rf in pool.map(align_job,align_jobs):
            for label in aligned: evidence[gene][label]=(aligned[label],posterior[label],rf)
    alignment_executed=time.perf_counter()
    all_msa={}; full_calls=partial_calls=0
    for gene in genes:
        all_msa[gene]={}
        for label,(sequence,hit) in records[gene].items():
            aligned,posterior,rf=evidence[gene][duplicate_maps[gene][label]]
            # Native loop validates every original residue and fixed profile
            # column; it changes neither filtering nor gap/strand semantics.
            value=project_columns(aligned,posterior,rf,sequence,widths[gene],
                hit['hmm_start'],hit['hmm_end'],not hit['full'] or args.uniform_posterior)
            if hit['full']: full_calls+=1
            else: partial_calls+=1
            if len(value)!=widths[gene]: raise ValueError('Profile width mismatch')
            all_msa[gene][label]=value
    concatenated=[''.join(all_msa[g].get(label,'-'*widths[g]) for g in genes) for label in labels]
    if any(not any(c in 'ACGT' for c in s) for s in concatenated): raise ValueError('Zero-evidence sample; refuse to drop leaves')
    with (out/'markers.fna').open('x') as stream:
        for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
    stage('alignment',begin)
    alignment_detail=dict(prepare_seconds=alignment_prepared-begin,
        execution_and_parse_seconds=alignment_executed-alignment_prepared,
        column_projection_and_output_seconds=time.perf_counter()-alignment_executed)
    coding_sites=None
    if args.codon_positions!='all':
        begin=time.perf_counter()
        from marker_phase import library_phases,select_codon_columns
        phase,phase_markers=library_phases(args.library)
        concatenated,phase_mask=select_codon_columns(concatenated,phase,args.codon_positions)
        with (out/'selected_markers.fna').open('x') as stream:
            for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
        np.save(out/'phase_mask.npy',phase_mask,allow_pickle=False)
        coding_sites=dict(positions=[1,2],retain_unmapped=args.codon_positions=='not3',
            rule=('Unanimous CDS phase among at least 2 complete reference CDSs; '+
                  ('unknown-phase columns retain original quality mask' if args.codon_positions=='not3' else 'conflicts excluded')),
            full_columns=len(phase),mappable_columns=int((phase>0).sum()),selected_columns=int(phase_mask.sum()),
            phase_vector_sha256=hashlib.sha256(phase.tobytes()).hexdigest(),
            selected_alignment_sha256=hashlib.sha256((out/'selected_markers.fna').read_bytes()).hexdigest(),
            markers=[{k:v for k,v in item.items() if k not in ('votes','original_msa_columns_0based')} for item in phase_markers])
        put(out/'phase_summary.json',coding_sites)
        stage('codon_column_projection',begin)
    begin=time.perf_counter()
    m,n=pairwise_counts(concatenated,args.threads)
    raw=from_counts(m,n)
    matrix,completed=complete_missing(raw)
    matrix_path=out/('marker_distances.phy' if args.extra_loci else 'distances.phy')
    with matrix_path.open('x') as stream:
        stream.write(str(len(labels))+'\n')
        for label,row in zip(labels,matrix): stream.write(label+'\t'+'\t'.join(format(x,'.17g') for x in row)+'\n')
    stage('distance',begin)
    begin=time.perf_counter()
    tree=out/('marker_tree.nwk' if args.extra_loci else ('dnj.nwk' if args.refine_rounds else 'tree.nwk'))
    with (out/'dnj.log').open('x') as log:
        subprocess.run([str(args.dnj),'tree','-m','dnj','-t',str(args.threads),'-i',str(matrix_path),'-o',str(tree)],
            stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
    # No reference tree is read; exact leaf completeness is an output invariant.
    import dendropy
    parsed=dendropy.Tree.get(path=str(tree),schema='newick',preserve_underscores=True)
    output_labels=[leaf.taxon.label for leaf in parsed.leaf_node_iter()]
    if len(output_labels)!=len(labels) or set(output_labels)!=set(labels): raise ValueError('Incomplete output tree')
    stage('dnj_and_output_check',begin)
    extension=None
    if args.extra_loci:
        begin=time.perf_counter()
        from locus_extension import extend
        extra,extension=extend(labels,[r['path'] for r in data],calls,tree,matrix,out/'extra_loci',args.threads,args.extra_loci)
        concatenated=[a+b for a,b in zip(concatenated,extra)]
        with (out/'extended.fna').open('x') as stream:
            for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
        stage('extra_locus_discovery_alignment',begin)
        begin=time.perf_counter()
        np.save(out/'marker_raw_observed.npy',raw)
        m,n=pairwise_counts(concatenated,args.threads)
        raw=from_counts(m,n);matrix,completed=complete_missing(raw)
        matrix_path=out/'distances.phy'
        with matrix_path.open('x') as stream:
            stream.write(str(len(labels))+'\n')
            for label,row in zip(labels,matrix): stream.write(label+'\t'+'\t'.join(format(x,'.17g') for x in row)+'\n')
        tree=out/('dnj.nwk' if args.refine_rounds else 'tree.nwk')
        with (out/'extended_dnj.log').open('x') as log:
            subprocess.run([str(args.dnj),'tree','-m','dnj','-t',str(args.threads),'-i',str(matrix_path),'-o',str(tree)],
                stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
        parsed=dendropy.Tree.get(path=str(tree),schema='newick',preserve_underscores=True)
        if sorted(leaf.taxon.label for leaf in parsed.leaf_node_iter())!=sorted(labels):
            raise ValueError('Extended tree changed the complete leaf set')
        stage('extra_locus_distance_dnj_output',begin)
    refinement=None
    if args.refine_rounds:
        begin=time.perf_counter()
        from marker_refine import refine_tree
        refinement=refine_tree(labels,concatenated,tree,out/'tree.nwk',args.threads,args.refine_rounds,args.refine_candidates,args.refine_categorical)
        stage('site_likelihood_refinement',begin)
    total=time.perf_counter()-started
    metrics=dict(state='complete',fasta_to_tree_seconds=total,timings=times,taxa=len(labels),
        input_bytes=sum(Path(r['path']).stat().st_size for r in data),threads=args.threads,
        profile_library=str(args.library),index=index_stats,seed_windows=len(windows),
        searched_unique_windows=unique_window_count,window_dedup=not args.no_window_dedup,
        window_bases=sum(len(w[5]) for w in windows.values()),scanned_bases=sum(r['bases'] for r in scanned),
        fallback_assemblies=len(fallback_needed),fallback_jobs=len(fallback),fallback_marker_pairs=sum(len(x[1]) for x in fallback),
        accepted_complete_markers=full_calls,partial_markers=partial_calls,missing_pairs_completed=completed,
        partial_gene_policy=sorted(partial_genes),columns=len(concatenated[0]),
        codon_positions=args.codon_positions,coding_sites=coding_sites,
        uniform_posterior=args.uniform_posterior,profile_context=args.profile_context,
        fragment_fallback=args.fragment_fallback,
        alignment_detail=alignment_detail,
        refinement=refinement,
        extension=extension,
        inference_uses_reference_tree=False,reads_cached_test_evidence=False,
        alignment_sha256=hashlib.sha256((out/'markers.fna').read_bytes()).hexdigest(),
        note='Fixed reference DNA/profile library is reusable; its loading/indexing IS timed. Compilation and input-cache eviction are not timed. Timing includes fresh search, extraction, alignment, distance, tree and leaf validation. Extra audit exports follow timer.')
    put(out/'metrics.json',metrics)
    put(out/'calls.json',dict(zip(labels,calls)))
    put(out/'hits.json',dict(zip(labels,found)))
    put(out/'job_metrics.json',job_metrics)
    put(out/'windows.json',{name:dict(sample=labels[w[0]],contig=w[1],start=w[2],end=w[3],length=w[4]) for name,w in windows.items()})
    np.save(out/'raw_observed.npy',raw)
    put(out/'status.json',dict(state='complete',fasta_to_tree_seconds=total))
    print(json.dumps(metrics),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--hmmer',type=Path,required=True)
    p.add_argument('--dnj',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--threads',type=int,default=128)
    p.add_argument('--seed-length',type=int,default=12)
    p.add_argument('--sensitive-seed-length',type=int,default=11,help='0 disables the missing-target second pass')
    p.add_argument('--dp-memory-gib',type=float,default=16,help='Estimated concurrent profile-DP working-set budget; measured RSS is reported separately')
    p.add_argument('--profile-context',action='store_true',help='Retain each DNA profile MAXL of real context on both sides of seed windows')
    p.add_argument('--fragment-fallback',action='store_true',help='Rescan original contigs for nonredundant multiple hits; expensive conservative diagnostic')
    p.add_argument('--uniform-posterior',action='store_true',help='Use the same PP 9/* column acceptance for complete and partial markers')
    p.add_argument('--no-window-dedup',action='store_true',help='Diagnostic: search identical profile/window DNA separately')
    p.add_argument('--refine-rounds',type=int,default=0,help='Experimental F81 site-likelihood NNI rounds; disabled by default')
    p.add_argument('--refine-candidates',type=int,default=64,help='Maximum internal edges given five-branch fitting per round')
    p.add_argument('--refine-categorical',action='store_true',help='Experimental four fixed site-rate classes, fitted on the initial DNA tree')
    p.add_argument('--extra-loci',type=int,default=0,help='Experimental paired-flank loci outside called markers; 0 disables, first prototype budget 256')
    p.add_argument('--codon-positions',choices=('all','12','not3'),default='all',help='Experimental column mask: 12 keeps reliable phase 1+2; not3 also retains unknown-phase columns; all keeps existing behavior')
    p.add_argument('--search-batch',type=int,default=256)
    p.add_argument('--align-batch',type=int,default=64)
    p.add_argument('--partial-markers',nargs='*',help='Default: all markers; supply an explicit list to reproduce a previous ablation')
    args=p.parse_args()
    if min(args.threads,args.search_batch,args.align_batch)<1: p.error('Positive thread and batch sizes required')
    if not np.isfinite(args.dp_memory_gib) or args.dp_memory_gib<=0: p.error('Positive finite DP memory budget required')
    if args.refine_rounds<0 or args.refine_candidates<1: p.error('Invalid refinement budget')
    if args.extra_loci<0: p.error('Invalid extra-locus budget')
    run(args)
