"""Independently decode an exported graph and compare a prefix of original genomes.

Reads all block sequences but streams occurrences, stopping after the selected
genome prefix. This is intentionally independent of the C++ reconstruction code.
"""
import argparse
import collections
import csv
import gzip
import json
import pathlib
import re

COMP=str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN')
def fasta(path,full_header=False):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        name=None;seq=[]
        for line in f:
            if line.startswith('>'):
                if name is not None:yield name,''.join(seq).upper()
                name=line[1:].strip() if full_header else line[1:].split()[0];seq=[]
            else:seq.append(line.strip())
        if name is not None:yield name,''.join(seq).upper()

def main():
    p=argparse.ArgumentParser();p.add_argument('graph');p.add_argument('--genomes',type=int,default=8);a=p.parse_args();root=pathlib.Path(a.graph)
    assert a.genomes>0
    assert (root/'metrics.tsv').is_file(),'graph is incomplete'
    compact=False;fmt={}
    if (root/'format.tsv').exists():
        with (root/'format.tsv').open() as f:fmt={r['key']:r['value'] for r in csv.DictReader(f,delimiter='\t')}
        assert fmt['path_encoding'] in ['intervals','expanded'];compact=fmt['path_encoding']=='intervals'
    blocks={};lengths=collections.Counter();parent=-1;parts=[];parent_length=0;block_id=0
    for header,seq in fasta(root/'blocks.fa.gz',True):
        name,parent_field,range_field=header.split();assert int(name[1:])==block_id;block_id+=1
        p=int(parent_field.removeprefix('parent='));lo,hi=map(int,range_field.removeprefix('range=').split(':'))
        if p!=parent:
            assert p==parent+1
            if compact and parent>=0:blocks[parent]=''.join(parts)
            parent=p;parts=[];parent_length=0
        assert lo==parent_length and hi-lo==len(seq) and hi>lo;parent_length=hi;lengths[len(seq)]+=1
        if compact:parts.append(seq)
        else:blocks[block_id-1]=seq
    if compact and parent>=0:blocks[parent]=''.join(parts)
    with (root/'manifest.tsv').open() as f:manifest=list(csv.DictReader(f,delimiter='\t'))[:a.genomes]
    originals=[]
    if fmt.get('input_unit')=='record':
        with (root/'sequence_sources.tsv').open() as f:
            selected=list(csv.DictReader(f,delimiter='\t'))[:a.genomes]
        with (root/'input_files.tsv').open() as f:
            files={int(r['source_file']):r['path'] for r in csv.DictReader(f,delimiter='\t')}
        wanted=collections.defaultdict(dict)
        for i,row in enumerate(selected):
            assert int(row['contig'])==i and int(row['unit'])==i
            wanted[int(row['source_file'])][int(row['source_record'])]=i
        originals=[None]*len(selected)
        for file,records in wanted.items():
            for record,(_,sequence) in enumerate(fasta(files[file])):
                if record in records:originals[records[record]]=sequence
                if record>=max(records):break
        assert all(s is not None for s in originals),'missing source record'
    else:
        for row in manifest:originals.extend(s for _,s in fasta(row['path']))
    bases=occurrences=0;position=0;current=0
    filename='intervals.tsv.gz' if compact else 'occurrences.tsv.gz'
    fields=['contig','start','end','parent','ref_start','ref_end','strand','cigar','edits'] if compact else None
    with gzip.open(root/filename,'rt') as f:
        for row in csv.DictReader(f,delimiter='\t',fieldnames=fields):
            contig=int(row['contig'])
            if contig>=len(originals):break
            if contig!=current:
                assert position==len(originals[current]);assert contig==current+1
                current=contig;position=0
            assert position==int(row['start'])
            ref=blocks[int(row['parent'])][int(row['ref_start']):int(row['ref_end'])] if compact else blocks[int(row['block'])]
            edits='' if row['edits']=='.' else row['edits'];decoded=[];r=e=0
            assert re.fullmatch(r'(?:[1-9][0-9]*[=XID])+',row['cigar'])
            for count,op in re.findall(r'(\d+)([=XID])',row['cigar']):
                count=int(count)
                if op=='=':decoded.append(ref[r:r+count])
                if op in 'XI':decoded.append(edits[e:e+count]);e+=count
                if op!='I':r+=count
            assert r==len(ref) and e==len(edits)
            seq=''.join(decoded)
            if row['strand']=='-':seq=seq.translate(COMP)[::-1]
            end=int(row['end']);assert seq==originals[current][position:end]
            position=end;bases+=len(seq);occurrences+=1
    assert current+1==len(originals) and position==len(originals[current])
    print(json.dumps({'input_units':len(manifest),'input_unit':fmt.get('input_unit','file'),
                     'contigs':len(originals),'bases':bases,'path_encoding':'intervals' if compact else 'expanded',
                     'interval_occurrences' if compact else 'occurrences':occurrences,'exact_reconstruction':True,
                     'all_graph_blocks':sum(lengths.values()),'all_graph_block_bases':sum(n*count for n,count in lengths.items()),
                     'all_graph_blocks_shorter_than_128':sum(count for n,count in lengths.items() if n<128),
                     'all_graph_block_min_length':min(lengths),'all_graph_block_max_length':max(lengths)},indent=2))

if __name__=='__main__':main()
