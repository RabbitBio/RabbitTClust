#include "indexed_clustering.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <unistd.h>

using namespace rabbittclust;
namespace {
void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
void close(double a, double b, const std::string& message) {
    require(std::abs(a-b)<1e-10, message);
}
SketchDataset fixture() {
    SketchDataset data; data.kmer_size=5;
    std::mt19937_64 rng(79831);
    for (uint32_t i=0;i<71;++i) {
        FracNode n; n.id=i; n.file_name="/test/genome_"+std::to_string(i)+".fna";
        for (uint64_t h=0;h<90;++h)
            if (rng()%100 < (h/30==i%3?68:12)) n.hashes.push_back(h);
        n.length=n.hashes.size()*100;
        data.nodes.push_back(std::move(n));
    }
    data.nodes[1].hashes=data.nodes[0].hashes;
    data.nodes[70].hashes={9999};
    return data;
}
double oracle(const FracNode& a,const FracNode& b) {
    std::set<uint64_t> both(a.hashes.begin(),a.hashes.end());
    both.insert(b.hashes.begin(),b.hashes.end());
    return double(a.hashes.size()+b.hashes.size()-both.size())/both.size();
}
std::vector<std::vector<uint32_t>> canonical(IndexedPartition p) {
    for (auto& g:p.groups) std::sort(g.begin(),g.end());
    std::sort(p.groups.begin(),p.groups.end());return p.groups;
}
IndexedPartition bruteGreedy(const SketchDataset& data,double distance) {
    std::vector<uint32_t> order(data.nodes.size());std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b) {
        const auto na=data.nodes[a].hashes.size(),nb=data.nodes[b].hashes.size();
        return na!=nb?na>nb:a<b;
    });
    const double jmin=jaccardForMash(distance,data.kmer_size);
    IndexedPartition p;
    for (uint32_t i:order) {
        size_t group=p.groups.size();double best=-1;uint32_t rep=UINT32_MAX;
        for (size_t c=0;c<p.groups.size();++c) {
            const uint32_t r=p.groups[c][0];const double j=oracle(data.nodes[i],data.nodes[r]);
            if (j>=jmin && (j>best || (j==best && r<rep))) {best=j;rep=r;group=c;}
        }
        if (group==p.groups.size()) p.groups.push_back({i});else p.groups[group].push_back(i);
    }
    return p;
}
void verifyBudget(const SketchDataset& data,BudgetOptions options) {
    const auto r=indexedBudget(data,options);
    const size_t n=data.nodes.size();
    require(std::set<uint32_t>(r.representatives.begin(),r.representatives.end()).size()==options.budget,"unique budget");
    std::vector<double> current(n,0),weight(n,1);
    if (options.balance>0) {
        const auto p=indexedGreedy(data,options.parent_distance,1,1);
        for (size_t i=0;i<n;++i)
            weight[i]=1-options.balance+options.balance*n/(double(p.groups.size())*p.groups[p.labels[i]].size());
    }
    std::set<uint32_t> chosen;
    for (size_t round=0;round<r.representatives.size();++round) {
        const uint32_t rep=r.representatives[round];double picked=0,maximum=-1;
        for (uint32_t candidate:r.candidates) if (!chosen.count(candidate)) {
            double gain=0;
            for (size_t i=0;i<n;++i) gain+=weight[i]*std::max(0.,oracle(data.nodes[i],data.nodes[candidate])-current[i]);
            maximum=std::max(maximum,gain);if(candidate==rep)picked=gain;
        }
        if(options.method=="facility")close(picked,maximum,"lazy choice must maximize exact full-population gain");
        chosen.insert(rep);
        for(size_t i=0;i<n;++i)current[i]=std::max(current[i],oracle(data.nodes[i],data.nodes[rep]));
    }
    for(size_t i=0;i<n;++i) {
        close(current[i],r.similarity[i],"nearest representative similarity");
        close(current[i],oracle(data.nodes[i],data.nodes[r.representatives[r.assignment[i]]]),"assignment similarity");
        if(options.pool_coverage) {
            double pool=0;
            for(uint32_t c:r.candidates)pool=std::max(pool,oracle(data.nodes[i],data.nodes[c]));
            close(pool,r.pool_similarity[i],"candidate ceiling must match independent set oracle");
            require(r.pool_similarity[i]+1e-14>=current[i],"selected coverage exceeds pool ceiling");
        }
    }
    auto alternate=options;alternate.threads=4;alternate.lazy_batch=1;alternate.size_pruning=false;
    const auto s=indexedBudget(data,alternate);
    require(r.representatives==s.representatives,"thread/batch/pruning deterministic budget");
    require(r.assignment==s.assignment,"thread/batch/pruning deterministic assignments");
    auto eager=options;eager.lazy_initialization=false;eager.adaptive_lazy_batch=false;
    eager.reuse_queries=false;eager.threads=2;eager.lazy_batch=7;
    eager.vectorized_counting=false;eager.deduplicate_candidates=false;
    const auto reference=indexedBudget(data,eager);
    require(r.representatives==reference.representatives,"gain bounds/adaptive batching changed greedy selections");
    require(r.assignment==reference.assignment,"query reuse changed assignments");
    for(size_t i=0;i<r.gains.size();++i)close(r.gains[i],reference.gains[i],"query reuse changed accepted gains");
    require(r.pool_similarity==reference.pool_similarity,"analytic full-pool ceiling changed diagnostic output");
}
void verifyStrict(const SketchDataset& data,StrictOptions options,const IndexedPartition* parents=nullptr) {
    const auto r=indexedStrict(data,options,parents);
    const double jmin=jaccardForMash(options.distance,data.kmer_size);
    for(const auto& g:r.partition.groups)for(uint32_t a:g)for(uint32_t b:g) {
        require(oracle(data.nodes[a],data.nodes[b])+1e-14>=jmin,"strict diameter violation");
        require(r.parents.labels[a]==r.parents.labels[b],"crossed parent boundary");
    }
    for(const auto& g:r.partition.groups)for(uint32_t i:g)
        close(r.partition.representative_similarity[i],oracle(data.nodes[i],data.nodes[g.front()]),"strict representative similarity");
    options.certificates=false;options.size_pruning=false;options.threads=4;
    const auto s=indexedStrict(data,options,parents);
    require(canonical(r.partition)==canonical(s.partition),"certificates/pruning changed strict partition");
}
template<class F>void rejects(F f,const std::string& message) {
    bool rejected=false;try{f();}catch(const std::exception&){rejected=true;}require(rejected,message);
}
void verifyDefaultCandidates() {
    // More than the former 4,000 default, with cheap disjoint sets. This catches
    // silent truncation without adding a quadratic distance-matrix fixture.
    SketchDataset data;data.kmer_size=5;
    for(uint32_t i=0;i<4101;++i) {
        FracNode node;node.id=i;node.hashes={i};data.nodes.push_back(std::move(node));
    }
    BudgetOptions options;options.budget=2;options.threads=2;
    const auto full=indexedBudget(data,options);
    std::vector<uint32_t> expected(data.nodes.size());std::iota(expected.begin(),expected.end(),0);
    require(full.candidates==expected,"default must include every input, even above 4000");
    require(full.representatives==std::vector<uint32_t>({0,1}),"full-pool tie breaking");
    require(full.metrics.at("constant_candidates")==data.nodes.size() &&
            full.metrics.at("actual_gain_evaluations")==0,"isolated candidates must use exact constant gains");
    for(uint32_t count:{0u,4101u,5000u}) {
        options.candidates=count;options.selection_seed=123;options.candidate_policy="representatives";
        const auto alternate=indexedBudget(data,options);
        require(alternate.candidates==full.candidates && alternate.representatives==full.representatives &&
                alternate.assignment==full.assignment,"full pools must bypass seeded subsampling");
        require(!alternate.metrics.count("parent_groups"),"full pools must skip unneeded candidate parents");
    }
    options.candidates=4000;options.candidate_policy="uniform";
    const auto limited=indexedBudget(data,options);
    require(limited.candidates.size()==4000,"explicit candidate limit must still apply");
    options.candidates=1;
    rejects([&]{indexedBudget(data,options);},"positive candidate limit smaller than budget must fail");
    options.candidate_ids={4099,4100};
    require(indexedBudget(data,options).candidates==options.candidate_ids,"fixed list overrides candidate limit");
}
void verifyUnequalSketchBounds() {
    SketchDataset data;data.kmer_size=5;
    for(uint32_t i=0;i<18;++i) {
        FracNode node;node.id=i;
        const uint32_t size=1u<<(i%8);
        for(uint32_t h=0;h<size;++h)node.hashes.push_back(h+(i/8)*100);
        data.nodes.push_back(std::move(node));
    }
    data.nodes[16].hashes=data.nodes[15].hashes;
    data.nodes[17].hashes={9999};
    for(double balance:{0.,.5,1.})for(uint32_t k:{1u,9u,18u}) {
        BudgetOptions options;options.budget=k;options.balance=balance;
        options.pool_coverage=true;verifyBudget(data,options);
    }
}
}
int main() {
    try {
        const auto data=fixture();
        for(const auto& a:data.nodes)for(const auto& b:data.nodes)close(retainedJaccard(a,b),oracle(a,b),"intersection");
        for(double distance:{0.,.05,.2,.4}) {
            const auto expected=bruteGreedy(data,distance);
            for(uint32_t batch:{1u,7u,512u})for(int threads:{1,4})
                require(indexedGreedy(data,distance,threads,batch).groups==expected.groups,"batched Greedy differs from oracle");
            StrictOptions strict;strict.distance=distance;strict.parent_distance=.3;verifyStrict(data,strict);
        }
        verifyDefaultCandidates();
        verifyUnequalSketchBounds();
        BudgetOptions budget;budget.threads=1;
        for(uint32_t k:{1u,13u,71u})for(double balance:{0.,.5,1.}) {
            budget.budget=k;budget.balance=balance;verifyBudget(data,budget);
        }
        budget.budget=13;budget.balance=0;budget.candidates=25;verifyBudget(data,budget);
        budget.pool_coverage=true;
        for(const std::string policy:{"uniform","mixed","stratified","representatives"}) {
            budget.candidate_policy=policy;
            budget.balance=0;const auto unweighted=indexedBudget(data,budget);
            budget.balance=1;const auto weighted=indexedBudget(data,budget);
            require(unweighted.candidates==weighted.candidates,"candidate construction must be independent of explicit weight");
            verifyBudget(data,budget);
        }
        budget.candidate_ids={0,1,2,5,7,9,11,14,17,25,38,55,70};
        verifyBudget(data,budget);
        auto duplicate=budget;duplicate.candidate_ids[0]=duplicate.candidate_ids[1];
        rejects([&]{indexedBudget(data,duplicate);},"duplicate candidates must fail");
        budget.candidate_ids.clear();budget.pool_coverage=false;
        for(const std::string method:{"random","farthest"}) {budget.method=method;verifyBudget(data,budget);}
        // Adversarial chain: adjacent pairs share 2/3, endpoints share 1/3.
        SketchDataset chain;chain.kmer_size=1;
        for(const auto& hashes:std::vector<std::vector<uint64_t>>{{1,2},{1,2,3},{2,3},{99},{99}}) {
            FracNode node;node.id=chain.nodes.size();node.hashes=hashes;node.file_name="/chain/"+std::to_string(node.id);
            chain.nodes.push_back(node);
        }
        IndexedPartition supplied;supplied.groups={{0,1,2},{3,4}};
        supplied.representative_similarity.assign(5,1.); // Must not trust external radius claims.
        StrictOptions strict;strict.distance=.3;strict.parent_distance=.3;
        verifyStrict(chain,strict,&supplied);
        for(const std::string order:{"anchor","input","size","random"}) {
            StrictOptions ordered;ordered.distance=.2;ordered.parent_distance=.3;ordered.order=order;
            for(uint64_t seed:{42u,123u,2026u}) {ordered.order_seed=seed;verifyStrict(data,ordered);}
        }
        require(indexedStrict(chain,strict,&supplied).partition.groups.size()==3,"adversarial chain must split");
        SketchDataset blocks;blocks.kmer_size=1;
        std::mt19937_64 block_rng(73);
        for(uint32_t i=0;i<193;++i) {
            FracNode node;node.id=i;
            for(uint64_t h=0;h<160;++h)
                if(h<75 || block_rng()%4==0)node.hashes.push_back(h);
            blocks.nodes.push_back(std::move(node));
        }
        IndexedPartition one;one.groups.emplace_back();
        for(uint32_t i=0;i<blocks.nodes.size();++i)one.groups[0].push_back(i);
        strict.distance=.5;verifyStrict(blocks,strict,&one);
        require(indexedStrict(blocks,strict,&one).metrics.at("core_certificate_blocks")>0,"exercise multi-block common-core certificate");
        const auto tmp=std::filesystem::temp_directory_path()/("rabbittclust-indexed-"+std::to_string(getpid())+".txt");
        writeIndexedPartition(chain,supplied,tmp.string(),.3);
        require(loadParentClusters(chain,tmp.string()).groups==supplied.groups,"parent format roundtrip");
        {std::ofstream f(tmp,std::ios::app);f<<"the cluster 2 is: \n\t0\t0\t100nt\t/chain/0\n";}
        rejects([&]{loadParentClusters(chain,tmp.string());},"duplicate parent input");
        std::filesystem::remove(tmp);
        budget.budget=0;rejects([&]{indexedBudget(data,budget);},"zero budget");
        rejects([&]{indexedGreedy(data,1.,1,1);},"invalid threshold");
        auto empty=data;empty.nodes[0].hashes.clear();rejects([&]{indexedStrict(empty,strict);},"empty sketch");
        std::cout<<"Indexed clustering oracle, determinism, certificate and invalid-input tests passed\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
