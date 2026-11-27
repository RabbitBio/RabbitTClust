// White-box capacity/accounting fixtures, not biological tuning datasets.
#include "../src/block_graph.cpp"
#include <random>

namespace {
using namespace rabbitgraph;
using Posting = std::tuple<uint64_t,uint32_t,uint32_t>;

void require(bool value,const char *message) {
    if (!value) throw std::runtime_error(message);
}

std::vector<Posting> entries(const Index &index) {
    std::vector<uint64_t> keys;
    for (const auto &shard:index.shards)
        for (const auto &item:shard.heads) keys.push_back(item.first);
    std::sort(keys.begin(),keys.end());
    std::vector<Posting> result;
    for (auto key:keys) {
        const auto *list=index.find(key);
        for (uint32_t i=0;i<list->size();++i) {
            const auto &position=list->data()[i];
            result.emplace_back(key,position.block,position.pos_direction);
        }
    }
    return result;
}

bool contains(const std::vector<Posting> &superset,const std::vector<Posting> &subset) {
    for (const auto &item:subset)
        if (std::find(superset.begin(),superset.end(),item)==superset.end()) return false;
    return true;
}

void legacyDenseIndex(Index &index,const std::vector<Seed> &query,const RescueSeeds &cache,
                      const std::vector<uint32_t> &targets,const Options &options) {
    // Intentionally preserve the old loop, independently of the new helper.
    for (auto target:targets) {
        const auto &seeds=cache.seeds[target];
        size_t i=0,j=0;
        while (i<query.size() && j<seeds.size()) {
            if (query[i].key<seeds[j].key) {++i;continue;}
            if (seeds[j].key<query[i].key) {++j;continue;}
            const auto key=seeds[j].key;
            while (j<seeds.size() && seeds[j].key==key) {
                const auto &seed=seeds[j++];
                Index::put(index.shards[Index::shardFor(key)],
                           {key,target,(seed.pos<<1)|uint32_t(seed.reverse),0},options);
            }
            while (i<query.size() && query[i].key==key) ++i;
        }
    }
}

struct Fixture {
    std::vector<Seed> query{{11,3,false},{11,7,true},{17,11,false},
                            {29,13,true},{29,17,false},{29,19,false},{31,23,false}};
    RescueSeeds cache;
    std::vector<uint32_t> targets{0,1,2};
    Fixture() {
        cache.seeds={
            {{11,2,false},{11,4,true},{11,6,false},{11,8,true},{17,10,false},
             {23,12,false},{29,14,true},{29,16,false}},
            {{11,1,true},{11,3,false},{17,5,false},{17,7,true},{17,9,false},{29,11,true}},
            {{11,4,false},{17,8,true},{29,12,false},{29,16,true},{29,20,false},{29,24,true}}};
    }
};

void sharedExactlyPreservesOldPostingOrder() {
    Fixture fixture;
    for (uint32_t cap:{0u,1u,2u,3u,8u,64u}) {
        Options options; options.max_postings=cap; options.rescue_postings="shared";
        Index oldIndex,newIndex; Work work;
        legacyDenseIndex(oldIndex,fixture.query,fixture.cache,fixture.targets,options);
        buildDenseIndex(newIndex,fixture.query,fixture.cache,fixture.targets,options,work);
        require(entries(oldIndex)==entries(newIndex),
                "shared capacity changed legacy retained positions or insertion order");
        require(work.dense_postings_kept==entries(newIndex).size(),
                "kept-posting accounting disagrees with the actual shared index");
    }
}

void capacityModesAndQueryMultiplicityAreMeasuredIndependently() {
    Fixture fixture;
    std::vector<Posting> shared;
    for (const std::string mode:{"shared","target","expanded"}) {
        Options options;options.max_postings=2;options.rescue_postings=mode;
        Index index;Work work;
        buildDenseIndex(index,fixture.query,fixture.cache,fixture.targets,options,work);
        const auto actual=entries(index);
        if (mode=="shared") shared=actual;
        else require(contains(actual,shared),"an enlarged capacity removed a legacy posting");
        require(work.dense_postings_offered==19 && work.dense_anchors_offered==40,
                "query multiplicity was confused with index postings");
        require(work.dense_postings_shared==6 && work.dense_postings_target==14 &&
                work.dense_postings_expanded==17,
                "counterfactual capacity totals do not describe the same offered input");
        const auto expectedPostings=mode=="shared" ? 6u : mode=="target" ? 14u : 17u;
        const auto expectedAnchors=mode=="shared" ? 12u : mode=="target" ? 29u : 35u;
        require(actual.size()==expectedPostings && work.dense_postings_kept==expectedPostings &&
                work.dense_anchors_kept==expectedAnchors,
                "selected capacity postings/anchor pairs were counted incorrectly");
        Work sum;sum+=work;sum+=work;
        require(sum.dense_postings_offered==38 && sum.dense_anchors_offered==80 &&
                sum.dense_postings_kept==2*expectedPostings &&
                sum.dense_anchors_kept==2*expectedAnchors &&
                sum.dense_postings_shared==12 && sum.dense_postings_target==28 &&
                sum.dense_postings_expanded==34,
                "thread-local dense capacity counters do not aggregate");
    }
}

void expandedEnvelopeIsNotTargetIsolation() {
    std::vector<Seed> query{{101,0,false}};
    RescueSeeds cache;cache.seeds.resize(3);
    for (uint32_t i=0;i<8;++i) cache.seeds[0].push_back({101,i,bool(i%2)});
    cache.seeds[1]={{101,19,false}};
    cache.seeds[2]={{101,23,true}};
    const std::vector<uint32_t> targets{0,1,2};
    for (const std::string mode:{"shared","target","expanded"}) {
        Options options;options.max_postings=2;options.rescue_postings=mode;
        Index index;Work work;
        buildDenseIndex(index,query,cache,targets,options,work);
        const auto list=entries(index);
        bool second=false,third=false;
        for (const auto &item:list) {
            second |= std::get<1>(item)==1;third |= std::get<1>(item)==2;
        }
        require(second==(mode=="target") && third==(mode=="target"),
                "per-target capacity did not isolate later targets from a repetitive first target");
        require(list.size()==(mode=="shared" ? 2u : mode=="target" ? 4u : 6u),
                "expanded control was incorrectly treated as equal actual work");
    }
}

void unlimitedAndEmptyInputsHaveStableSemantics() {
    Fixture fixture;
    std::vector<Posting> expected;
    for (const std::string mode:{"shared","target","expanded"}) {
        Options options;options.max_postings=0;options.rescue_postings=mode;
        Index index;Work work;
        buildDenseIndex(index,fixture.query,fixture.cache,fixture.targets,options,work);
        const auto actual=entries(index);
        if (mode=="shared") expected=actual;
        require(actual==expected && actual.size()==19 && work.dense_anchors_kept==40 &&
                work.dense_postings_shared==19 && work.dense_postings_target==19 &&
                work.dense_postings_expanded==19,
                "zero capacity no longer means unlimited in every mode");
        for (bool emptyTargets:{false,true}) {
            Index empty;Work noWork;
            buildDenseIndex(empty,emptyTargets ? fixture.query : std::vector<Seed>{},
                            fixture.cache,emptyTargets ? std::vector<uint32_t>{} : fixture.targets,
                            options,noWork);
            require(empty.keys()==0 && entries(empty).empty() &&
                    noWork.dense_postings_offered==0 && noWork.dense_anchors_kept==0,
                    "empty dense input creates postings or work");
        }
    }
}

void rebuildsDoNotDependOnWorkerCountOrTrace() {
    Fixture fixture;
    for (const std::string mode:{"shared","target","expanded"}) {
        Options options;options.max_postings=2;options.rescue_postings=mode;
        std::vector<Posting> expected;
        for (uint32_t threads:{1u,4u,1u}) {
            options.threads=threads;
            Index index;Work work;SearchTrace trace;
            buildDenseIndex(index,fixture.query,fixture.cache,fixture.targets,options,work,
                            threads==4 ? &trace : nullptr,7,200);
            if (expected.empty())expected=entries(index);
            require(entries(index)==expected,
                    "capacity output depends on worker count, trace collection, or a previous build");
        }
    }
}

void forcedTargetsStillRespectVisibilityAndFilters() {
    Options options;options.threads=1;options.rescue_anchor_scale=1;
    options.endpoint_search=false;options.preserve_evidence=false;
    std::mt19937 random(4761);
    std::string query(180,'A');for (char &base:query)base="ACGT"[random()%4];
    std::vector<Rep> reps(3);
    for (auto &rep:reps)rep.seq=query;
    RescueSeeds cache;cache.add(reps,0,options);
    Exact exact;SketchIndex noNaturalCandidates;
    detail::CandidateSketcher sketcher(options);
    for (const std::string mode:{"shared","target","expanded"}) {
        options.rescue_postings=mode;
        auto run=[&](uint32_t target,uint32_t before,const TargetFilter *filter,bool allowed) {
            Work work;SearchScratch scratch;SearchTrace trace;
            const auto result=rescueGaps(query,{},reps,exact,cache,noNaturalCandidates,sketcher,
                                        options,work,scratch,before,&trace,target,filter);
            require(work.rescue_targets==uint64_t(allowed),
                    "an invisible/filtered forced target consumed dense capacity");
            if (allowed) {
                require(result.size()==1 && result.front().block==target &&
                        result.front().qb==0 && result.front().qe==query.size(),
                        "legal forced target stopped receiving normal direct verification");
            } else require(result.empty() && work.dense_postings_offered==0,
                           "illegal forced target entered rescue or dense work");
        };
        run(1,3,nullptr,true);
        run(1,1,nullptr,false); // Future representative, despite a valid vector index.
        run(4000,3,nullptr,false); // Must be checked before dereferencing sequence/cache.
        TargetFilter filter;filter.begin=2;run(1,3,&filter,false);
        filter.begin=0;std::vector<uint8_t> excluded{0,1,0};filter.excluded=&excluded;
        run(1,3,&filter,false);
        filter.excluded=nullptr;std::vector<uint32_t> failed{1};filter.failed=&failed;
        run(1,3,&filter,false);
    }
}
}

int main() {
    try {
        sharedExactlyPreservesOldPostingOrder();
        capacityModesAndQueryMultiplicityAreMeasuredIndependently();
        expandedEnvelopeIsNotTargetIsolation();
        unlimitedAndEmptyInputsHaveStableSemantics();
        rebuildsDoNotDependOnWorkerCountOrTrace();
        forcedTargetsStillRespectVisibilityAndFilters();
        std::cout<<"block graph dense posting capacity fixtures passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr<<error.what()<<'\n';return 1;
    }
}
