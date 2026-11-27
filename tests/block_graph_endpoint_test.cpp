// White-box endpoint/CIGAR mechanism fixtures; not biological tuning datasets.
#include "../src/block_graph.cpp"
#include <random>

namespace {
using namespace rabbitgraph;

void require(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}

std::string dna(uint32_t seed, size_t length) {
    std::mt19937 random(seed);
    std::string result(length, 'A');
    for (char &base : result) base = "ACGT"[random() % 4];
    return result;
}

void change(std::string &sequence, size_t position) {
    sequence[position] = sequence[position] == 'A' ? 'C' : 'A';
}

int64_t score(const Alignment &alignment) {
    int64_t value=0;
    for (const auto &run:parse(alignment.cigar))
        value += run.op=='=' ? int64_t(run.n) : -int64_t(run.n);
    return value;
}

void verify(const std::string &reference, const std::string &query,
            uint32_t qb, uint32_t qe, uint32_t rb, uint32_t re,
            const Alignment &alignment, const Chain &chain, const Options &options) {
    require(alignment.ok && qb<qe && rb<re && qe<=query.size() && re<=reference.size(),
            "endpoint rescue returned invalid coordinates");
    require(reconstruct(reference.substr(rb,re-rb),alignment.cigar,alignment.edits)==
            query.substr(qb,qe-qb),"endpoint CIGAR does not reconstruct the selected query");
    const uint32_t budget=std::min(options.max_edits,uint32_t(std::floor(
        (1-options.identity)*std::max(qe-qb,re-rb)+1e-9)));
    require(alignment.distance<=budget && std::min(qe-qb,re-rb)>=options.min_match,
            "endpoint rescue relaxed identity/edit/length acceptance");
    require(preservesChainAnchors(alignment,qb,rb,chain,options.k),
            "endpoint rescue changed a chain anchor's position pairs");
    require(!detail::terminalBounds(parse(alignment.cigar),options.terminal_window,
        options.terminal_identity,options.k).changed,"endpoint rescue bypassed terminal quality");
}

struct Case {
    Options options;
    Work work;
    std::string reference, query;
    Chain chain{};
    uint32_t cq0=0,cq1=0,cr0=0,cr1=0;
    uint32_t qb=0,qe=0,rb=0,re=0;
    Alignment best;

    Case() {
        options.representative_consensus=false;
        require(options.identity==.95 && options.min_match==128 &&
                options.terminal_window==64 && options.terminal_identity==.8,
                "endpoint fixture changed the production acceptance rules");
    }
    void core(uint32_t qbegin,uint32_t rbegin,uint32_t length,bool incumbent=true) {
        cq0=qb=qbegin; cq1=qe=qbegin+length;
        cr0=rb=rbegin; cr1=re=rbegin+length;
        chain={0,cq0,cq1,cr0,cr1,3,false};
        require(query.substr(qb,length)==reference.substr(rb,length),
                "endpoint fixture has a nonexact anchor core");
        if (incumbent) best={true,0,std::to_string(length)+"=",""};
    }
    bool run() {
        const auto attempts=work.endpoint_verified;
        const bool hadIncumbent=best.ok;
        const auto oldScore=hadIncumbent ? score(best) : 0;
        const auto oldLength=qe-qb;
        const bool changed=rescueEndpoints(reference,query,chain,cq0,cq1,cr0,cr1,options,work,
                                           qb,qe,rb,re,best);
        require(work.endpoint_verified-attempts<=options.candidates,
                "endpoint rescue exceeded its direct-verification budget");
        if (changed && hadIncumbent)
            require(qe-qb>oldLength && score(best)>=oldScore,
                    "endpoint rescue replaced an incumbent with shorter/weaker evidence");
        return changed;
    }
    void check() {verify(reference,query,qb,qe,rb,re,best,chain,options);}
};

void prefixEndpointsAreBoundedAndDirectlyReachable() {
    const auto shared=dna(1101,80);
    const std::vector<std::pair<std::string,std::string>> pairs{
        {"",""},{"AAAA","TTTT"},{shared,shared},
        {shared,shared.substr(0,31)+"GG"+shared.substr(31)},
        {shared,shared.substr(0,31)+shared.substr(33)}};
    for (const auto &pair:pairs) for (uint32_t budget:{0u,1u,2u,4u}) {
        Work work;
        const auto endpoints=prefixEndpoints(pair.first,pair.second,budget,work);
        bool zero=false;
        // At most one best endpoint per edit plus the explicit no-extension option.
        require(endpoints.size()<=size_t(budget)+2,"endpoint discovery has an unbounded frontier");
        for (const auto &endpoint:endpoints) {
            require(endpoint.r<=pair.first.size() && endpoint.q<=pair.second.size() &&
                    endpoint.edits<=budget,"prefix endpoint exceeds sequence/resource bounds");
            if (!endpoint.q && !endpoint.r && !endpoint.edits) zero=true;
            const auto checked=align(pair.first.substr(0,endpoint.r),
                                     pair.second.substr(0,endpoint.q),endpoint.edits);
            require(checked.ok && checked.distance<=endpoint.edits,
                    "prefix endpoint cannot be reached within its claimed edit cost");
        }
        require(zero,"prefix discovery omitted the independent no-extension option");
    }
}

void discoveryDoesNotStopAtTemporaryIdentityFailure() {
    const auto left=dna(1201,40),right=dna(1202,160);
    const auto reference=left+std::string(8,'A')+right;
    const auto query=left+std::string(8,'T')+right;
    Work work;
    const auto endpoints=prefixEndpoints(reference,query,8,work);
    bool complete=false;
    for (const auto &endpoint:endpoints)
        complete |= endpoint.r==reference.size() && endpoint.q==query.size();
    require(complete,"prefix discovery stopped at a temporarily failing identity ratio");
    require(align(reference.substr(0,48),query.substr(0,48),2).ok==false &&
            align(reference,query,10).ok,
            "difference-cluster fixture does not exercise nonmonotonic acceptance");
}

void cigarAnchorsArePositionPairsNotJustEnclosedRanges() {
    const Chain chain{0,20,100,30,110,3,false};
    require(preservesChainAnchors({true,0,"140=",""},0,10,chain,19),
            "unchanged exact chain anchors were rejected");
    require(!preservesChainAnchors({true,20,"20D140=",""},0,0,chain,19),
            "enclosed but shifted repeated anchors were accepted");
    require(!preservesChainAnchors({true,19,"20=19X101=",std::string(19,'A')},0,10,chain,19),
            "first anchor substitutions were mistaken for exact support");
    require(!preservesChainAnchors({true,19,"81=19X40=",std::string(19,'A')},0,10,chain,19),
            "last anchor substitutions were mistaken for exact support");
    require(!preservesChainAnchors({true,0,"50=",""},0,10,chain,19),
            "an alignment ending before the last anchor was accepted");
    require(!preservesChainAnchors({},0,10,chain,19),"failed alignment preserved chain anchors");
}

void independentLeftAndRightEndpoints() {
    for (bool left:{false,true}) {
        Case fixture;
        auto flank=dna(1301,180),variant=flank;
        change(variant,80);
        const auto core=dna(1302,160);
        fixture.reference=std::string(96,'A')+(left ? flank+core : core+flank)+std::string(96,'A');
        fixture.query=std::string(96,'T')+(left ? variant+core : core+variant)+std::string(96,'T');
        fixture.core(left ? 276 : 96,left ? 276 : 96,160);
        require(!measuredAlign(fixture.reference,fixture.query,fixture.options,fixture.work).ok,
                "single-sided fixture does not fail the maximal extension");
        require(fixture.run(),"valid independent side was lost with an invalid opposite side");
        fixture.check();
        require(fixture.qe-fixture.qb>=330,"independent side did not recover its shared flank");
        require(left ? fixture.qb<fixture.cq0-160 : fixture.qe>fixture.cq1+160,
                "rescue extended the wrong end of the anchor core");
    }
}

void asymmetricIndelsInBothFlanks() {
    Case fixture;
    const auto left=dna(1401,180),core=dna(1402,160),right=dna(1403,220);
    const auto qleft=left.substr(0,80)+"GG"+left.substr(80);
    const auto qright=right.substr(0,100)+right.substr(101);
    fixture.reference=std::string(80,'A')+left+core+right+std::string(80,'A');
    fixture.query=std::string(80,'T')+qleft+core+qright+std::string(80,'T');
    fixture.core(80+qleft.size(),80+left.size(),core.size());
    require(fixture.run(),"asymmetric flank endpoint recovery failed");
    fixture.check();
    require(fixture.qb<150 && fixture.qe>fixture.cq1+150 && fixture.rb<150 &&
            fixture.re>fixture.cr1+150,"flank I/D discovery omitted a valid side");
    require(fixture.best.cigar.find('I')!=std::string::npos &&
            fixture.best.cigar.find('D')!=std::string::npos,
            "asymmetric endpoint fixture did not retain both indel types");
}

void shortCoreCanAcquireTheNormalMinimumEvidence() {
    Case fixture;
    const auto core=dna(1501,64),flank=dna(1502,144);
    auto qflank=flank; change(qflank,24);
    fixture.reference=std::string(96,'A')+core+flank+std::string(96,'A');
    fixture.query=std::string(96,'T')+core+qflank+std::string(96,'T');
    fixture.core(96,96,64,false);
    require(fixture.run(),"short anchor core was rejected before verified extension");
    fixture.check();
    require(fixture.qe-fixture.qb>=192,"short core did not recover the extended evidence interval");
}

void unsuccessfulRescueLeavesIncumbentUntouched() {
    Case fixture;
    const auto core=dna(1601,160);
    fixture.reference=std::string(128,'A')+core+std::string(128,'A');
    fixture.query=std::string(128,'T')+core+std::string(128,'T');
    fixture.core(128,128,160);
    const auto before=fixture.best;
    require(!fixture.run(),"failed extensions replaced an unchanged core");
    require(fixture.qb==128 && fixture.qe==288 && fixture.rb==128 && fixture.re==288 &&
            fixture.best.ok==before.ok && fixture.best.distance==before.distance &&
            fixture.best.cigar==before.cigar && fixture.best.edits==before.edits,
            "unsuccessful endpoint discovery mutated the old accepted match");
    fixture.check();
}

void reverseSearchHasTheSameReferenceOrientedGeometry() {
    Options options;
    options.preserve_evidence=false; // Isolate endpoint-only behavior.
    options.representative_consensus=false;
    options.anchor_scale=1; // Isolate endpoint behavior with exactly three injected seed postings.
    options.rescue_anchor_scale=0;
    auto flank=dna(1701,180),qflank=flank;
    change(qflank,120);
    const auto core=dna(1702,160);
    const auto reference=std::string(96,'A')+flank+core+std::string(96,'A');
    const auto query=std::string(96,'T')+qflank+core+std::string(96,'T');
    const uint32_t coreBegin=276;
    std::vector<Rep> reps{{reference,{0,uint32_t(reference.size())},NONE}};
    Index index; Exact exact;
    uint32_t injected=0;
    scanSeeds(reference,options.k,1,[&](Seed seed) {
        if (seed.pos==coreBegin || seed.pos==coreBegin+60 || seed.pos==coreBegin+160-options.k) {
            Index::put(index.shards[Index::shardFor(seed.key)],
                {seed.key,0,(seed.pos<<1)|uint32_t(seed.reverse),0},options);
            ++injected;
        }
    });
    require(injected==3,"reverse fixture did not inject exactly three core anchors");
    std::vector<Match> forward;
    for (bool reverse:{false,true}) {
        const auto input=reverse ? reverseComplement(query) : query;
        Work oldWork,newWork; SearchScratch oldScratch,newScratch;
        options.endpoint_search=false;
        const auto old=search(input,reps,index,exact,options,oldWork,oldScratch);
        options.endpoint_search=true;
        const auto improved=search(input,reps,index,exact,options,newWork,newScratch);
        require(old.size()==1 && improved.size()==1,"isolated core did not create one search match");
        const auto &match=improved.front();
        require(match.reverse==reverse && match.qe-match.qb>old.front().qe-old.front().qb+64,
                "search did not apply endpoint rescue in the original query orientation");
        auto reconstructed=reconstruct(reference.substr(match.rb,match.re-match.rb),
                                       match.alignment.cigar,match.alignment.edits);
        if (match.reverse) reconstructed=reverseComplement(reconstructed);
        require(reconstructed==input.substr(match.qb,match.qe-match.qb),
                "reverse endpoint match did not reconstruct the original query coordinates");
        if (!reverse) forward=improved;
        else require(match.qb==query.size()-forward.front().qe &&
                     match.qe==query.size()-forward.front().qb &&
                     match.rb==forward.front().rb && match.re==forward.front().re &&
                     match.alignment.cigar==forward.front().alignment.cigar &&
                     match.alignment.edits==forward.front().alignment.edits,
                     "reverse search changed reference-oriented endpoint geometry");
    }
}
}

int main() {
    try {
        prefixEndpointsAreBoundedAndDirectlyReachable();
        discoveryDoesNotStopAtTemporaryIdentityFailure();
        cigarAnchorsArePositionPairsNotJustEnclosedRanges();
        independentLeftAndRightEndpoints();
        asymmetricIndelsInBothFlanks();
        shortCoreCanAcquireTheNormalMinimumEvidence();
        unsuccessfulRescueLeavesIncumbentUntouched();
        reverseSearchHasTheSameReferenceOrientedGeometry();
        std::cout << "block graph endpoint fixtures passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
