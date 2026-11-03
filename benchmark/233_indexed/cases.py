"""Freeze an explanatory FastANI panel before seeing its ANI results."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import re
import subprocess
import time
import numpy as np
import pandas as pd
from run import BASE,ROOT
from score import common

FASTANI='/home/user_home/tongz/anaconda3/bin/fastANI'
PANEL=ROOT/'data/fastani_panel.tsv'

def metadata(frame):
    output=ROOT/'data/assembly_metadata.tsv'
    if output.exists():return pd.read_csv(output,sep='\t',keep_default_na=False)
    summary=pd.read_csv('/home/bigssd/zt/ref/233/as.bacteria.txt',sep='\t',skiprows=1,low_memory=False,keep_default_na=False)
    summary=summary.rename(columns={'#assembly_accession':'accession'})
    columns=['accession','organism_name','species_taxid','assembly_level','genome_size','contig_count',
             'scaffold_count','gc_percent','relation_to_type_material','refseq_category','seq_rel_date','biosample','bioproject']
    selected=frame.merge(summary[columns],on='accession',how='left',validate='one_to_one')
    assert len(selected)==len(frame)
    selected.to_csv(output,sep='\t',index=False);return selected

def prepare():
    if PANEL.exists():print('Panel already frozen:',PANEL);return
    frame=common.manifest();meta=metadata(frame);lookup={a:i for i,a in enumerate(frame.accession)}
    folder=ROOT/'runs/strict_cached_d005';parents=np.load(folder/'parents.labels.npy');labels=np.load(folder/'labels.npy')
    violations=pd.read_csv(ROOT/'reports/strict_cached_d005.violations.tsv',sep='\t')
    rng=np.random.default_rng(20261103)
    selected=pd.concat([violations.head(12),violations.iloc[12:].sample(n=12,random_state=20261103)])
    reps={};current=None
    with (folder/'clusters.parents').open() as f:
        for line in f:
            match=re.match(r'the cluster (\d+) is:',line)
            if match:current=int(match.group(1))
            elif line.startswith('\t') and current not in reps:
                reps[current]=lookup[re.search(r'GC[AF]_\d+\.\d+',line).group()]
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r');hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    rows=[];seen=set()
    def add(a,b,category,parent):
        a=int(a);b=int(b)
        if a==b or tuple(sorted((a,b))) in seen:return
        seen.add(tuple(sorted((a,b))))
        ha=hashes[offsets[a]:offsets[a+1]];hb=hashes[offsets[b]:offsets[b+1]]
        common_hashes=len(np.intersect1d(ha,hb,assume_unique=True));j=common_hashes/(len(ha)+len(hb)-common_hashes)
        row=dict(pair_id=f'p{len(rows):03}',category=category,parent=int(parent),node_a=a,node_b=b,
                 strict_same=bool(labels[a]==labels[b]),species_same=bool(frame.species.iloc[a]==frame.species.iloc[b]),
                 jaccard=j,mash_distance=-np.log(2*j/(1+j))/20 if j else 1.)
        for side,node in [('a',a),('b',b)]:
            for column in ['accession','path','species','genus','organism_name','assembly_level','genome_size','contig_count','relation_to_type_material']:
                row[column+'_'+side]=meta.iloc[node][column]
        rows.append(row)
    for position,item in enumerate(selected.itertuples()):
        add(item.node_a,item.node_b,'top_violation' if position<12 else 'sampled_violating_parent',item.parent)
        if position<12:
            ids=np.flatnonzero(parents==item.parent);values,counts=np.unique(labels[ids],return_counts=True)
            largest=ids[labels[ids]==values[np.argmax(counts)]]
            if len(largest)>1:
                a,b=rng.choice(largest,2,replace=False);add(a,b,'retained_in_affected_parent',item.parent)
    candidates=np.setdiff1d(np.unique(parents,return_counts=True)[0][np.unique(parents,return_counts=True)[1]>1],violations.parent)
    for parent in rng.choice(candidates,12,replace=False):
        a,b=rng.choice(np.flatnonzero(parents==parent),2,replace=False);add(a,b,'unaffected_parent_control',parent)
    # The largest violation contribution has a representative joining two very
    # distant endpoints. Include both links, chosen before ANI is available.
    top=violations.iloc[0];bridge=reps[int(top.parent)]
    add(bridge,top.node_a,'largest_parent_representative_link',top.parent)
    add(bridge,top.node_b,'largest_parent_representative_link',top.parent)
    pd.DataFrame(rows).to_csv(PANEL,sep='\t',index=False)
    (ROOT/'data/fastani_panel_protocol.json').write_text(json.dumps(dict(
        created=time.time(),seed=20261103,pairs=len(rows),selection='12 largest violating parents, 12 sampled remaining violating parents, 12 retained pairs in affected parents, 12 unaffected controls, and both links to largest-parent representative',
        purpose='explanatory case studies; not prevalence estimation',directions='both; 3000 bp fragments, default FastANI minFraction, 1 thread per pair',
        missing='keep no-report distinct from zero ANI',taxonomy_used='descriptive annotations only; pair selection follows observed constraint violations'),indent=2))
    print('FROZEN',len(rows),'pairs',PANEL,flush=True)

def execute():
    panel=pd.read_csv(PANEL,sep='\t',keep_default_na=False);folder=ROOT/'runs/fastani_panel';folder.mkdir(exist_ok=True)
    (folder/'version.txt').write_text(subprocess.check_output([FASTANI,'--version'],stderr=subprocess.STDOUT,text=True))
    tasks=[(r,d) for r in panel.to_dict('records') for d in ['ab','ba']]
    def work(task):
        row,direction=task;name=row['pair_id']+'_'+direction;record=folder/(name+'.json')
        if record.exists():return json.loads(record.read_text())
        a,b=direction;output=folder/(name+'.out');command=[FASTANI,'-q',row['path_'+a],'-r',row['path_'+b],'-t','1','-o',str(output)]
        start=time.time()
        with (folder/(name+'.log')).open('w') as log:
            p=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,timeout=180)
        result=dict(pair_id=row['pair_id'],direction=direction,query=row['accession_'+a],reference=row['accession_'+b],
                    command=command,returncode=p.returncode,seconds=time.time()-start,reported=False)
        if p.returncode!=0:raise RuntimeError(f'FastANI failed: {name}')
        lines=output.read_text().splitlines() if output.exists() else []
        if lines:
            assert len(lines)==1
            fields=lines[0].split('\t');mapped=int(fields[3]);total=int(fields[4])
            result.update(reported=True,ani=float(fields[2]),mapped_fragments=mapped,total_query_fragments=total,query_alignment_fraction=mapped/total)
        record.write_text(json.dumps(result,indent=2));return result
    started=time.time()
    with ThreadPoolExecutor(max_workers=8) as pool:results=list(pool.map(work,tasks))
    pd.DataFrame(results).drop(columns='command').to_csv(ROOT/'reports/fastani_directions.tsv',sep='\t',index=False)
    (folder/'timing.json').write_text(json.dumps(dict(seconds=time.time()-started,directed_comparisons=len(results),parallel_processes=8),indent=2))
    print('FASTANI_FINISHED',len(results),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['prepare','run']);a=p.parse_args()
    prepare() if a.phase=='prepare' else execute()
