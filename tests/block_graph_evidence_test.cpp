// White-box evidence-flow regressions; these are mechanism fixtures, not
// biological benchmark data or a source of dataset-specific parameters.
#include "../src/block_graph.cpp"
#include <random>

namespace {
using namespace rabbitgraph;
using Gaps=std::vector<std::pair<uint32_t,uint32_t>>;

void require(bool value,const char *message) {
    if (!value) throw std::runtime_error(message);
}

std::string dna(uint32_t seed,size_t length) {
    std::mt19937 random(seed);
    std::string result(length,'A');
    for (char &base:result) base="ACGT"[random()%4];
    return result;
}

Match exactMatch(uint32_t block,uint32_t qb,uint32_t qe,uint32_t rb=0,
                 bool reverse=false) {
    return {block,qb,qe,rb,rb+qe-qb,reverse,
            {true,0,std::to_string(qe-qb)+"=",""}};
}

bool samePayload(const Match &a,const Match &b) {
    return std::tie(a.block,a.qb,a.qe,a.rb,a.re,a.reverse,a.alignment.ok,
                    a.alignment.distance,a.alignment.cigar,a.alignment.edits)==
           std::tie(b.block,b.qb,b.qe,b.rb,b.re,b.reverse,b.alignment.ok,
                    b.alignment.distance,b.alignment.cigar,b.alignment.edits);
}

bool contains(const std::vector<Match> &matches,const Match &wanted) {
    return std::any_of(matches.begin(),matches.end(),[&](const Match &m) {
        return samePayload(m,wanted);
    });
}

void aThreeBaseExtensionDoesNotCancelAnExistingRescueTask() {
    const std::vector<Match> stable{exactMatch(0,0,160)};
    const std::vector<Match> extended{exactMatch(0,0,163)};
    require(evidenceGaps(289,stable,128)==Gaps{{160,289}},
            "the pre-extension 129-bp gap lost its normal rescue opportunity");
    require(evidenceGaps(289,extended,128).empty(),
            "the 3-bp extension fixture does not exercise the minimum-gap discontinuity");
    require(evidenceGaps(289,{exactMatch(0,129,289,0,true)},128)==Gaps{{0,129}},
            "reverse-oriented stable evidence changed original-query gap coordinates");
    require(evidenceGaps(289,{exactMatch(0,126,289,0,true)},128).empty(),
            "reverse extension did not shrink the same opportunity by three bases");
    require(evidenceGaps(600,{exactMatch(0,400,470),exactMatch(1,180,250),
                             exactMatch(2,100,200)},128)==Gaps{{250,400},{470,600}},
            "stable coverage does not handle overlapping or unsorted proposals as a union");
    require(evidenceGaps(128,{},128)==Gaps{{0,128}} &&
            evidenceGaps(127,{},128).empty() && evidenceGaps(0,{},128).empty(),
            "evidence gap planning changed the original minimum-length boundary");
}

void preservingCandidatesDoesNotRewriteOrConflateAlignmentColumns() {
    auto old=exactMatch(0,10,170,20);
    old.alignment={true,2,"70=1I1D89=","A"};
    auto extension=exactMatch(0,0,180,10);
    auto duplicate=old;duplicate.rescued=true;
    auto otherEdits=old;otherEdits.alignment.edits="C";
    auto reverse=old;reverse.reverse=true;
    auto combined=deduplicateMatches({old,extension,duplicate,otherEdits,reverse,old});
    require(combined.size()==4 && contains(combined,old) && contains(combined,extension) &&
            contains(combined,otherEdits) && contains(combined,reverse),
            "candidate deduplication conflated old internal columns, edits, or orientation");
    for (const auto &match:combined) if (samePayload(match,old))
        require(match.rescued,"duplicate evidence lost its rescue provenance");
    require(reconstruct(std::string(160,'A'),old.alignment.cigar,old.alignment.edits)==
            std::string(160,'A'),"the old insertion/deletion CIGAR is not reconstructible");
    const auto unchanged=deduplicateMatches({extension,extension,extension});
    require(unchanged.size()==1 && samePayload(unchanged.front(),extension),
            "an unchanged endpoint candidate was retained more than once");
}

void jointSelectionCanPreferBothOldAndNewEvidenceWithoutLockingEither() {
    const auto old=exactMatch(0,0,160);
    const auto extension=exactMatch(0,0,163);
    const auto recovered=exactMatch(1,160,289);
    const auto selected=selectMatches(deduplicateMatches({extension,old,recovered}),
                                      nullptr,"fixture_rejected");
    require(selected.size()==2 && contains(selected,old) && contains(selected,recovered),
            "late joint selection did not recover the stronger disjoint old-plus-rescue path");

    auto weak=exactMatch(0,0,160);
    weak.alignment={true,6,"80=6X74=","CCCCCC"};
    const auto stronger=exactMatch(1,0,160);
    const auto replaced=selectMatches({weak,stronger},nullptr,"fixture_rejected");
    require(replaced.size()==1 && contains(replaced,stronger),
            "evidence preservation locked old evidence against a stronger verified alternative");
}

void rescueUsesStableCoverageButReturnsTheUnselectedEvidenceUnion() {
    Options options;
    options.representative_consensus=false;
    options.endpoint_search=true;
    options.preserve_evidence=true;
    const auto query=dna(1801,289),tail=query.substr(160);
    const auto tailRc=reverseComplement(tail);
    const auto canonical=std::min(tail,tailRc);
    std::vector<Rep> reps{{query.substr(0,163),{0,163},NONE},
                          {canonical,{0,129},NONE}};
    Exact exact;exact.insert(reps,1);
    RescueSeeds cached;cached.add(reps,0,options);
    // A forced target isolates gap scheduling from Sketch shortlist behavior.
    // No acceptance, anchor, minimum-span, or edit threshold is changed.
    SketchIndex sketch;
    detail::CandidateSketcher sketcher(options);
    const std::vector<Match> stable{exactMatch(0,0,160)};
    const std::vector<Match> extended{exactMatch(0,0,163)};
    Work oldWork,newWork;SearchScratch oldScratch,newScratch;
    const auto old=rescueGaps(query,extended,reps,exact,cached,sketch,sketcher,options,
                              oldWork,oldScratch,NONE,nullptr,1);
    const auto restored=rescueGaps(query,{stable.front(),extended.front()},reps,exact,cached,
                                   sketch,sketcher,options,newWork,newScratch,NONE,nullptr,
                                   1,nullptr,&stable,true);
    require(oldWork.rescue_queries==0 && old.size()==1,
            "control did not suppress the shortened 126-bp gap");
    const auto expected=exactMatch(1,160,289,0,canonical!=tail);
    require(newWork.rescue_queries==1 && contains(restored,expected) &&
            contains(restored,stable.front()) && contains(restored,extended.front()),
            "stable coverage did not run the existing rescue or prematurely selected its evidence");
    const auto chosen=selectMatches(restored,nullptr,"fixture_rejected");
    require(chosen.size()==2 && contains(chosen,stable.front()) && contains(chosen,expected),
            "late selection failed to retain the restored gap correspondence");
}

void searchRetainsTheOldVerifiedPayloadInBothOrientations() {
    Options options;
    options.preserve_evidence=false; // Compare old, endpoint-only and preserved paths explicitly.
    options.representative_consensus=false;
    options.anchor_scale=1; // Exactly three manually injected core anchors below.
    options.rescue_anchor_scale=0;
    auto flank=dna(1901,180),qflank=flank;
    qflank[120]=qflank[120]=='A' ? 'C' : 'A';
    const auto core=dna(1902,160);
    const auto reference=std::string(96,'A')+flank+core+std::string(96,'A');
    const auto query=std::string(96,'T')+qflank+core+std::string(96,'T');
    const uint32_t coreBegin=276;
    std::vector<Rep> reps{{reference,{0,uint32_t(reference.size())},NONE}};
    Index index;Exact exact;
    uint32_t injected=0;
    scanSeeds(reference,options.k,1,[&](Seed seed) {
        if (seed.pos==coreBegin || seed.pos==coreBegin+60 || seed.pos==coreBegin+160-options.k) {
            Index::put(index.shards[Index::shardFor(seed.key)],
                       {seed.key,0,(seed.pos<<1)|uint32_t(seed.reverse),0},options);
            ++injected;
        }
    });
    require(injected==3,"evidence fixture did not inject exactly three core anchors");
    for (bool consensus:{false,true}) {
      if (consensus) {
        options.representative_consensus=true;
        auto &rep=reps.front();
        rep.seq[coreBegin+70]=rep.seq[coreBegin+70]=='A' ? 'C' : 'A';
        const auto observation=align(rep.seq,reference,1);
        require(observation.ok,"consensus fixture cannot align its single changed base");
        rep.profile.exactCopy();
        rep.profile.observe(rep.seq,0,reference,parse(observation.cigar));
        rep.profile.observe(rep.seq,0,reference,parse(observation.cigar));
        require(rep.matching()==reference && rep.seq!=reference,
                "consensus fixture did not separate matching and stored reference sequences");
      }
      std::vector<Match> forward;
      for (bool reverse:{false,true}) {
        const auto input=reverse ? reverseComplement(query) : query;
        Work oldWork,extendedWork,retainedWork;
        SearchScratch oldScratch,extendedScratch,retainedScratch;
        options.endpoint_search=false;
        const auto old=search(input,reps,index,exact,options,oldWork,oldScratch);
        options.endpoint_search=true;
        const auto extended=search(input,reps,index,exact,options,extendedWork,extendedScratch);
        options.preserve_evidence=true;
        SearchEvidence evidence;
        const auto retained=search(input,reps,index,exact,options,retainedWork,retainedScratch,
                                   NONE,SearchMode::Path,nullptr,nullptr,nullptr,NONE,false,
                                   nullptr,&evidence);
        require(old.size()==1 && extended.size()==1 &&
                extended.front().qe-extended.front().qb>old.front().qe-old.front().qb+64,
                "the isolated three-anchor fixture did not expand a verified old candidate");
        require(evidence.stable.size()==1 && samePayload(evidence.stable.front(),old.front()) &&
                contains(retained,old.front()) && contains(retained,extended.front()),
                "search overwrote the old payload or did not retain both verified alternatives");
        for (const auto &match:retained) {
            auto reconstructed=reconstruct(reps[match.block].seq.substr(match.rb,match.re-match.rb),
                                             match.alignment.cigar,match.alignment.edits);
            if (match.reverse) reconstructed=reverseComplement(reconstructed);
            require(reconstructed==input.substr(match.qb,match.qe-match.qb),
                    "preserved endpoint evidence cannot reconstruct its original-query interval");
            if (reverse) {
                auto expected=match;
                expected.qb=query.size()-match.qe;expected.qe=query.size()-match.qb;
                expected.reverse=false;
                require(contains(forward,expected),
                        "reverse preservation changed reference-oriented CIGAR or target coordinates");
            }
        }
        if (!reverse) forward=retained;
        options.preserve_evidence=false;
      }
    }
}

void exactShortcutHasStableCoverageAndNoDuplicateCandidate() {
    Options options;
    options.endpoint_search=true;options.preserve_evidence=true;
    auto query=dna(2001,160);
    query=std::min(query,reverseComplement(query));
    std::vector<Rep> reps{{query,{0,uint32_t(query.size())},NONE}};
    Exact exact;exact.insert(reps,0);Index index;
    Work work;SearchScratch scratch;SearchEvidence evidence;
    const auto found=search(query,reps,index,exact,options,work,scratch,NONE,
                            SearchMode::Path,nullptr,nullptr,nullptr,NONE,false,nullptr,&evidence);
    require(found.size()==1 && evidence.stable.size()==1 &&
            samePayload(found.front(),evidence.stable.front()) &&
            evidenceGaps(query.size(),evidence.stable,options.min_match).empty(),
            "exact-match shortcut failed to initialize stable evidence or produced an extra rescue gap");
}
}

int main() {
    try {
        aThreeBaseExtensionDoesNotCancelAnExistingRescueTask();
        preservingCandidatesDoesNotRewriteOrConflateAlignmentColumns();
        jointSelectionCanPreferBothOldAndNewEvidenceWithoutLockingEither();
        rescueUsesStableCoverageButReturnsTheUnselectedEvidenceUnion();
        searchRetainsTheOldVerifiedPayloadInBothOrientations();
        exactShortcutHasStableCoverageAndNoDuplicateCandidate();
        std::cout<<"block graph evidence preservation fixtures passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
