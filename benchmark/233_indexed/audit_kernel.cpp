// Independent streaming two-pointer audit. No distance matrix, no indexed code.
#include <algorithm>
#include <cstdint>
#include <omp.h>

static double similarity(uint32_t a,uint32_t b,const uint64_t* offsets,const uint64_t* hashes) {
    uint64_t i=offsets[a],ie=offsets[a+1],j=offsets[b],je=offsets[b+1],common=0;
    const uint64_t total=ie-i+je-j;
    while(i<ie && j<je) {
        if(hashes[i]<hashes[j])++i;
        else if(hashes[j]<hashes[i])++j;
        else{++common;++i;++j;}
    }
    return double(common)/(total-common);
}
extern "C" void audit_partition(uint64_t n,const uint32_t* ids,const uint64_t* ends,
    const uint32_t* refined,const uint64_t* offsets,const uint64_t* hashes,double jmin,
    uint64_t* bad_before,uint64_t* bad_after,uint64_t* retained_pairs,double* min_j,uint32_t* worst,int threads) {
    #pragma omp parallel for schedule(dynamic,8) num_threads(threads)
    for(uint64_t i=0;i<n;++i) {
        uint64_t before=0,after=0,kept=0;double minimum=1.;uint32_t other=ids[i];
        for(uint64_t j=i+1;j<ends[i];++j) {
            const double value=similarity(ids[i],ids[j],offsets,hashes);
            const bool same=refined[ids[i]]==refined[ids[j]];
            if(value<jmin){++before;if(same)++after;}
            kept+=same;
            if(value<minimum){minimum=value;other=ids[j];}
        }
        bad_before[i]=before;bad_after[i]=after;retained_pairs[i]=kept;min_j[i]=minimum;worst[i]=other;
    }
}
extern "C" void audit_assignment(uint64_t n,const uint32_t* ids,uint64_t k,const uint32_t* reps,
    const uint64_t* offsets,const uint64_t* hashes,double* best,int threads) {
    #pragma omp parallel for schedule(dynamic,32) num_threads(threads)
    for(uint64_t i=0;i<n;++i) {
        double value=0;
        for(uint64_t r=0;r<k;++r)value=std::max(value,similarity(ids[i],reps[r],offsets,hashes));
        best[i]=value;
    }
}
