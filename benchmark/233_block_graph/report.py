"""Collect completed-run metrics without mixing construction and output timing."""
import argparse
import csv
import gzip
import hashlib
import json
import pathlib

def checksum(path):
    h=hashlib.sha256()
    with gzip.open(path,'rb') as f:
        while True:
            block=f.read(1<<20)
            if not block:break
            h.update(block)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('directories',nargs='+');p.add_argument('--compare',nargs=2);p.add_argument('--output')
    p.add_argument('--files',nargs='+',default=['blocks.fa.gz','intervals.tsv.gz','occurrences.tsv.gz','edges.tsv.gz'],help='Decompressed files to compare; use blocks and intervals for compact/expanded comparison')
    a=p.parse_args()
    result={'runs':[]}
    for directory in a.directories:
        root=pathlib.Path(directory)
        for file in sorted(root.glob('*/metrics.tsv')):
            with file.open() as f:metrics={r['metric']:float(r['value']) for r in csv.DictReader(f,delimiter='\t')}
            sizes={f.name:f.stat().st_size for f in file.parent.iterdir() if f.is_file()}
            completed=root/(file.parent.name+'.completed.json')
            result['runs'].append({'path':str(file.parent),'metrics':metrics,'files_bytes':sizes,'output_bytes':sum(sizes.values()),
                                  'completion':json.loads(completed.read_text()) if completed.exists() else None})
    if a.compare:
        left,right=map(pathlib.Path,a.compare);comparisons={}
        for name in a.files:
            l=checksum(left/name);r=checksum(right/name);comparisons[name]={'left_sha256':l,'right_sha256':r,'equal':l==r}
        result['graph_comparison']=comparisons
        if not all(v['equal'] for v in comparisons.values()):raise ValueError('exported graph content differs')
    text=json.dumps(result,indent=2)+'\n'
    if a.output:pathlib.Path(a.output).write_text(text)
    print(text)

if __name__=='__main__':main()
