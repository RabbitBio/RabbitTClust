#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include <omp.h>

static inline float jd(uint32_t a,uint32_t b,const uint64_t* offsets,const uint64_t* hashes){
    if(a==b) return 0.f;
    uint64_t i=offsets[a],ie=offsets[a+1],j=offsets[b],je=offsets[b+1],c=0;
    uint64_t total=(ie-i)+(je-j);
    while(i<ie && j<je){
        if(hashes[i]<hashes[j]) ++i;
        else if(hashes[j]<hashes[i]) ++j;
        else {++c;++i;++j;}
    }
    return total==0 ? 0.f : float(1.0-double(c)/double(total-c));
}

extern "C" void pairmatrix(uint64_t n,const uint32_t* ids,const uint64_t* offsets,
                            const uint64_t* hashes,float* output,int threads){
    #pragma omp parallel for schedule(dynamic,8) num_threads(threads)
    for(uint64_t i=0;i<n;++i){
        output[i*n+i]=0;
        for(uint64_t j=i+1;j<n;++j){
            float d=jd(ids[i],ids[j],offsets,hashes);
            output[i*n+j]=output[j*n+i]=d;
        }
    }
}

extern "C" void assign_representatives(uint64_t n,const uint32_t* ids,uint64_t k,
    const uint32_t* reps,const uint64_t* offsets,const uint64_t* hashes,
    int32_t* labels,float* nearest,int threads){
    #pragma omp parallel for schedule(dynamic,32) num_threads(threads)
    for(uint64_t i=0;i<n;++i){
        float best=std::numeric_limits<float>::infinity(); int32_t index=-1;
        for(uint64_t j=0;j<k;++j){
            float d=jd(ids[i],reps[j],offsets,hashes);
            if(d<best){best=d;index=j;}
        }
        labels[i]=index; nearest[i]=best;
    }
}

extern "C" void cross_distances(uint64_t nr,const uint32_t* rows,uint64_t nc,
    const uint32_t* cols,const uint64_t* offsets,const uint64_t* hashes,float* output,int threads){
    #pragma omp parallel for collapse(2) schedule(dynamic,256) num_threads(threads)
    for(uint64_t i=0;i<nr;++i) for(uint64_t j=0;j<nc;++j)
        output[i*nc+j]=jd(rows[i],cols[j],offsets,hashes);
}

extern "C" void farthest_first(uint64_t n,const uint64_t* offsets,const uint64_t* hashes,
    uint32_t first,const uint64_t* tie_keys,int kmax,const int32_t* checkpoints,int nc,
    uint32_t* reps,float* distances_out,int32_t* labels_out,int threads,double* checkpoint_seconds){
    const double started=omp_get_wtime();
    std::vector<float> nearest(n,std::numeric_limits<float>::infinity());
    std::vector<int32_t> labels(n,-1);
    std::vector<unsigned char> selected(n,0);
    uint32_t next=first; int snapshot=0;
    for(int k=0;k<kmax;++k){
        reps[k]=next; selected[next]=1;
        #pragma omp parallel for schedule(static) num_threads(threads)
        for(uint64_t i=0;i<n;++i){
            float d=jd(i,next,offsets,hashes);
            if(d<nearest[i]){nearest[i]=d;labels[i]=k;}
        }
        if(snapshot<nc && k+1==checkpoints[snapshot]){
            std::copy(nearest.begin(),nearest.end(),distances_out+uint64_t(snapshot)*n);
            std::copy(labels.begin(),labels.end(),labels_out+uint64_t(snapshot)*n);
            checkpoint_seconds[snapshot]=omp_get_wtime()-started;
            ++snapshot;
        }
        float best=-1; uint64_t key=0;
        for(uint64_t i=0;i<n;++i) if(!selected[i]){
            if(nearest[i]>best || (nearest[i]==best && tie_keys[i]>key)){
                best=nearest[i];key=tie_keys[i];next=i;
            }
        }
    }
}
