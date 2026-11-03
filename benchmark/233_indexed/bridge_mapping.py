"""Map the prespecified bridge representative to both endpoints, then plot positions."""
import json
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import ROOT
from cases import FASTANI

def main():
    panel=pd.read_csv(ROOT/'data/fastani_panel.tsv',sep='\t')
    links=panel[panel.category=='largest_parent_representative_link']
    assert len(links)==2 and links.accession_a.nunique()==1
    folder=ROOT/'runs/bridge_mapping';folder.mkdir(exist_ok=True)
    rows=[]
    for item in links.itertuples():
        output=folder/(item.pair_id+'.out');record=folder/(item.pair_id+'.json')
        if not record.exists():
            visual=folder/(item.pair_id+'.out.visual')
            if visual.exists():visual.unlink() # FastANI appends visualization rows.
            command=[FASTANI,'-q',item.path_a,'-r',item.path_b,'-t','1','--visualize','-o',str(output)]
            with (folder/(item.pair_id+'.log')).open('w') as log:
                subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
            record.write_text(json.dumps({'command':command,'returncode':0},indent=2))
        visual=folder/(item.pair_id+'.out.visual')
        if not visual.exists() or visual.stat().st_size==0:continue
        values=pd.read_csv(visual,sep='\t',header=None)
        # FastANI 1.34 emits BLAST-like columns with genome-global, zero-based
        # inclusive coordinates. Verified against its official source.
        for row in values.itertuples(index=False,name=None):
            rows.append(dict(reference=item.accession_b,organism=item.organism_name_b,
                             query_start=int(row[6]),query_end_exclusive=int(row[7])+1,identity=float(row[2])))
    mapped=pd.DataFrame(rows);mapped.to_csv(ROOT/'reports/bridge_mapping_fragments.tsv',sep='\t',index=False)
    if mapped.empty:raise RuntimeError('No visualization mappings reported for the bridge panel')
    fig,ax=plt.subplots(figsize=(11,4),layout='constrained');sets={a:set() for a in links.accession_b}
    for (accession,group),color in zip(mapped.groupby('reference'),['#0284c7','#e89237']):
        label=accession+' / '+group.organism.iloc[0]
        ax.scatter((group.query_start+group.query_end_exclusive)/2e6,group.identity,s=8,alpha=.65,label=label,color=color)
        sets[accession]=set(group.loc[group.identity>=95,'query_start'])
    ax.set_xlabel('Position in bridge assembly, Mb');ax.set_ylabel('FastANI fragment identity, %')
    ax.set_title(links.accession_a.iloc[0]+' mapped to both endpoints')
    ax.legend(fontsize=8,loc='lower left');ax.grid(alpha=.2)
    fig.savefig(ROOT/'figures/bridge_mapping.png',dpi=200);fig.savefig(ROOT/'figures/bridge_mapping.svg');plt.close(fig)
    references=sorted(sets);first,second=[sets[a] for a in references]
    report=dict(query=links.accession_a.iloc[0],total_query_length=int(links.genome_size_a.iloc[0]),
        references=references,mapping_rows=len(mapped),identity_filter=95,
        fragments_to_first_only=len(first-second),fragments_to_second_only=len(second-first),
        fragments_to_both=len(first&second),fragments_to_either=len(first|second),
        coordinate_convention='genome-global 0-based inclusive source; end converted to exclusive here',
        source='https://raw.githubusercontent.com/ParBLiSS/FastANI/v1.34/src/cgi/include/computeCoreIdentity.hpp',
        interpretation='mapped sequence regions only; no conclusion about assembly error, contamination, recombination or taxonomy')
    (ROOT/'reports/bridge_mapping_summary.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))

if __name__=='__main__':main()
