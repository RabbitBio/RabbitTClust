import ctypes as ct
from pathlib import Path
import numpy as np
from common import DATA,ROOT

U32=np.ctypeslib.ndpointer(dtype=np.uint32, flags='C_CONTIGUOUS')
U64=np.ctypeslib.ndpointer(dtype=np.uint64, flags='C_CONTIGUOUS')
I32=np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')
F32=np.ctypeslib.ndpointer(dtype=np.float32, flags='C_CONTIGUOUS')
F64=np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')

class Distances:
    def __init__(self,offsets=None,hashes=None):
        self.offsets=np.load(DATA/'offsets.npy',mmap_mode='r') if offsets is None else offsets
        self.hashes=np.load(DATA/'hashes.npy',mmap_mode='r') if hashes is None else hashes
        self.n=len(self.offsets)-1
        self.lib=ct.CDLL(str(ROOT/'build/libdistance233.so'))
        self.lib.pairmatrix.argtypes=[ct.c_uint64,U32,U64,U64,F32,ct.c_int]
        self.lib.assign_representatives.argtypes=[ct.c_uint64,U32,ct.c_uint64,U32,U64,U64,I32,F32,ct.c_int]
        self.lib.cross_distances.argtypes=[ct.c_uint64,U32,ct.c_uint64,U32,U64,U64,F32,ct.c_int]
        self.lib.farthest_first.argtypes=[ct.c_uint64,U64,U64,ct.c_uint32,U64,ct.c_int,I32,ct.c_int,U32,F32,I32,ct.c_int,F64]
        for name in ['pairmatrix','assign_representatives','farthest_first','cross_distances']:
            getattr(self.lib,name).restype=None

    def matrix(self,ids,threads=64):
        ids=np.asarray(ids,dtype=np.uint32)
        result=np.empty((len(ids),len(ids)),dtype=np.float32)
        self.lib.pairmatrix(len(ids),ids,self.offsets,self.hashes,result,threads)
        return result

    def assign(self,reps,ids=None,threads=64):
        reps=np.asarray(reps,dtype=np.uint32)
        ids=np.arange(self.n,dtype=np.uint32) if ids is None else np.asarray(ids,dtype=np.uint32)
        labels=np.empty(len(ids),dtype=np.int32); nearest=np.empty(len(ids),dtype=np.float32)
        self.lib.assign_representatives(len(ids),ids,len(reps),reps,self.offsets,self.hashes,labels,nearest,threads)
        return labels,nearest

    def cross(self,rows,cols=None,threads=64):
        rows=np.asarray(rows,dtype=np.uint32)
        cols=np.arange(self.n,dtype=np.uint32) if cols is None else np.asarray(cols,dtype=np.uint32)
        result=np.empty((len(rows),len(cols)),dtype=np.float32)
        self.lib.cross_distances(len(rows),rows,len(cols),cols,self.offsets,self.hashes,result,threads)
        return result

    def farthest(self,checkpoints=(50,200,1000),seed=42,threads=64):
        checkpoints=np.asarray(checkpoints,dtype=np.int32)
        rng=np.random.default_rng(seed)
        keys=rng.integers(0,np.iinfo(np.uint64).max,size=self.n,dtype=np.uint64)
        reps=np.empty(checkpoints[-1],dtype=np.uint32)
        distances=np.empty((len(checkpoints),self.n),dtype=np.float32)
        labels=np.empty((len(checkpoints),self.n),dtype=np.int32)
        self.last_checkpoint_seconds=np.empty(len(checkpoints),dtype=np.float64)
        self.lib.farthest_first(self.n,self.offsets,self.hashes,int(rng.integers(self.n)),keys,
            int(checkpoints[-1]),checkpoints,len(checkpoints),reps,distances,labels,threads,self.last_checkpoint_seconds)
        return reps,labels,distances

def mash_from_jdistance(distance,k=20):
    j=np.maximum(0,1-np.asarray(distance,dtype=np.float64))
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.minimum(1,np.maximum(0,-np.log(2*j/(1+j))/k))
