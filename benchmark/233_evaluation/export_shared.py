import json
import mmap
import re
import struct
import time
import numpy as np
import pandas as pd
from common import DATA,ROOT,manifest

started=time.monotonic()
frame=manifest()
with (DATA/'full.fmh').open('rb') as stream:
    blob=mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ)
    assert blob[:8]==b'RTCFMH01'
    version,k,scaled,seed,by_file,count=struct.unpack_from('<IIIQBQ',blob,8)
    assert version==1 and by_file==1
    pos=37
    arrays=[]; names=[]; lengths=[]; counts=[]
    for i in range(count):
        length,=struct.unpack_from('<Q',blob,pos);pos+=8
        fields=[]
        for _ in range(3):
            size,=struct.unpack_from('<I',blob,pos);pos+=4
            fields.append(blob[pos:pos+size].decode());pos+=size
        size,=struct.unpack_from('<Q',blob,pos);pos+=8
        arrays.append(np.frombuffer(blob,dtype='<u8',count=size,offset=pos));pos+=size*8
        names.append(re.search(r'GC[AF]_\d+\.\d+',fields[0]).group())
        lengths.append(length);counts.append(size)
    assert pos==len(blob)
    assert names==frame.accession.to_list(), 'Cache order/filtering differs from audited list'
    hashes=np.concatenate(arrays)
    offsets=np.concatenate(([0],np.cumsum(counts,dtype=np.uint64))).astype(np.uint64)
    np.save(DATA/'hashes.npy',hashes)
    np.save(DATA/'offsets.npy',offsets)
    np.save(DATA/'lengths.npy',np.asarray(lengths,dtype=np.uint64))
    np.save(DATA/'sketch_sizes.npy',np.asarray(counts,dtype=np.uint32))
    del arrays
    blob.close()
sizes=np.asarray(counts,dtype=np.uint32)
metadata={'n':count,'k':k,'scaled':scaled,'seed':seed,'hashes':len(hashes),
          'empty_sketches':int(np.sum(sizes==0)),
          'sketch_size_quantiles':np.quantile(sizes,[0,.05,.5,.95,1]).tolist()}
print(json.dumps(metadata),flush=True)
del hashes
codes=[]; intersections=[]
edgefile=ROOT/'runs/candidate_graph/clusters.edges.tsv'
for chunk in pd.read_csv(edgefile,sep='\t',usecols=['source_node','target_node','common_hashes'],
                         dtype=np.uint32,chunksize=500000):
    a=chunk.source_node.to_numpy();b=chunk.target_node.to_numpy()
    mask=a!=b
    codes.append(np.minimum(a[mask],b[mask]).astype(np.uint64)*count+np.maximum(a[mask],b[mask]))
    intersections.append(chunk.common_hashes.to_numpy()[mask])
allcodes=np.concatenate(codes); common=np.concatenate(intersections)
del codes,intersections
unique,indices=np.unique(allcodes,return_index=True)
common=common[indices];del allcodes,indices
u=(unique//count).astype(np.uint32);v=(unique%count).astype(np.uint32)
union=sizes[u].astype(np.uint64)+sizes[v]-common
assert np.all(union>0)
j=common/union
distance=np.minimum(1,np.maximum(0,-np.log(2*j/(1+j))/k)).astype(np.float32)
assert np.all(np.isfinite(distance)) and np.all(distance>=0)
np.savez(DATA/'symmetric_edges.npz',u=u,v=v,distance=distance,jaccard=j.astype(np.float32),common=common)
metadata.update(symmetric_recalled_pairs=len(u),edge_distance_quantiles=np.quantile(distance,[0,.5,.9,.99,1]).tolist(),
                export_seconds=time.monotonic()-started)
(DATA/'shared_cache.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(json.dumps(metadata),flush=True)
