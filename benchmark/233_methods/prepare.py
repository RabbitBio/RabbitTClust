"""Prepare small caches by slicing retained sets; never construct distances."""
import json
import struct
import sys
import numpy as np
import pandas as pd
from run import BASE,OLD,ROOT,REPO
sys.path.insert(0,str(REPO/'benchmark/233_evaluation'))
import common

def main():
    frame=pd.read_csv(BASE/'data/manifest.tsv',sep='\t',dtype={'species':str,'genus':str})
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r')
    hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    lengths=np.load(BASE/'data/lengths.npy',mmap_mode='r')
    def write(name,ids):
        ids=np.asarray(sorted(ids),dtype=np.uint32)
        np.save(ROOT/'data'/(name+'.ids.npy'),ids)
        frame.iloc[ids].to_csv(ROOT/'data'/(name+'.manifest.tsv'),sep='\t',index=False)
        with (ROOT/'data'/(name+'.fmh')).open('wb') as f:
            f.write(b'RTCFMH01'+struct.pack('<IIIQBQ',1,20,10000,42,1,len(ids)))
            for i in ids:
                f.write(struct.pack('<Q',int(lengths[i])))
                for value in [frame.path.iloc[i],'','']:
                    encoded=value.encode();f.write(struct.pack('<I',len(encoded))+encoded)
                values=hashes[offsets[i]:offsets[i+1]]
                f.write(struct.pack('<Q',len(values)));f.write(values.astype('<u8',copy=False).tobytes())
        return ids
    order=np.random.default_rng(9172048).permutation(len(frame))
    for n in [256,1024,4096]:write(f'subset_{n}',order[:n])
    labels=common.parse_native(OLD/'runs/strict_cached_d005/clusters.parents',frame)
    members=np.flatnonzero(labels==labels[104138])
    rng=np.random.default_rng(9172048)
    ids=write('case96',[104138,*rng.choice(members[members!=104138],95,replace=False)])
    with (ROOT/'data/case96.parents').open('w') as f:
        f.write('# Global parent for exploratory 96-object case\nthe cluster 0 is: \n')
        for i,node in enumerate(ids):f.write(f'\t{i}\t{i}\t{lengths[node]}nt\t{frame.path.iloc[node]}\t\t\n')
    (ROOT/'data/subsets.json').write_text(json.dumps(dict(seed=9172048,nested_sizes=[256,1024,4096],
        case96_parent=int(labels[104138]),case96_anchor=104138,
        selection='uniform without taxonomy; case is exploratory preselected bridge parent',
        sketch='identical retained sets sliced from full cache',distance_matrix_entries=0),indent=2)+'\n')
    print('prepared nested subsets and case96',flush=True)

if __name__=='__main__':main()
