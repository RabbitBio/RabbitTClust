// White-box coordinate, state and work-accounting fixtures; not biological tuning datasets.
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
    result.front() = 'A'; result.back() = 'C';
    return result;
}

Match exactMatch(uint32_t id, uint32_t qb, uint32_t length,
                 uint32_t rb = 0, bool reverse = false) {
    return {id, qb, qb + length, rb, rb + length, reverse,
            {true, 0, std::to_string(length) + "=", ""}};
}

Task task(uint64_t contig, uint32_t start, const std::string &sequence,
          std::vector<Match> matches = {}) {
    return {contig, start, sequence, std::move(matches), {}};
}

void verify(const std::vector<Task> &tasks, const std::vector<Rep> &reps) {
    for (const auto &t : tasks) {
        uint32_t end = 0;
        for (const auto &m : t.matches) {
            require(m.qb >= end && m.qb < m.qe && m.qe <= t.seq.size(),
                    "context introduced invalid or overlapping query coordinates");
            require(m.block < reps.size(), "context retained a virtual target ID");
            auto reconstructed = reconstruct(reps[m.block].seq.substr(m.rb, m.re-m.rb),
                                             m.alignment.cigar, m.alignment.edits);
            if (m.reverse) reconstructed = reverseComplement(reconstructed);
            require(reconstructed == t.seq.substr(m.qb, m.qe-m.qb),
                    "context child failed exact reconstruction");
            end = m.qe;
        }
    }
}

struct Fixture {
    Options options;
    std::vector<Rep> reps;
    Exact exact;
    ObservedContexts bank;
    Fixture() {
        options.threads = 2;
        options.endpoint_search = false; options.preserve_evidence = false;
        options.representative_consensus = false;
        options.context_rescue = true;
        require(options.identity == .95 && options.min_match == 128 &&
                options.anchor_scale == 64 && options.rescue_anchor_scale == 8,
                "context mechanism tests changed production acceptance/search settings");
    }
    uint32_t rep(const std::string &sequence) {
        const auto id = uint32_t(reps.size());
        reps.push_back({sequence, {0, uint32_t(sequence.size())}, NONE});
        if (sequence.size() >= options.min_match && knownSequence(sequence)) exact.insert(reps, id);
        return id;
    }
    void capture(const std::vector<Task> &tasks) {
        verify(tasks, reps);
        detail::CandidateSketcher sketcher(options);
        bank.capture(tasks, sketcher, options);
        require(bank.entries.size() == bank.dna.size(), "context metadata/DNA count differs");
        for (size_t i=0; i<bank.entries.size(); ++i) {
            std::vector<Task> entry{task(bank.entries[i].contig, 0, bank.dna[i].seq,
                                       bank.entries[i].pieces)};
            verify(entry, reps);
        }
    }
    void recover(std::vector<Task> &tasks) {
        omp_set_num_threads(options.threads);
        detail::CandidateSketcher sketcher(options);
        Index index;
        Index::Pending pending;
        index.prepare(pending, reps, 0, options); index.apply(pending, options);
        SketchIndex sketches; sketches.add(reps, 0, options, sketcher);
        RescueSeeds dense; dense.add(reps, 0, options);
        std::vector<SearchScratch> scratch(options.threads);
        bank.recover(tasks, reps, index, exact, dense, sketches, sketcher, options, scratch);
        verify(tasks, reps);
    }
};

void shortTargetAcrossTaskBoundaryAndBatchVisibility() {
    Fixture f;
    const auto a=dna(101,320), b=dna(102,64), c=dna(103,320), sequence=a+b+c;
    const auto ra=f.rep(a), rb=f.rep(b), rc=f.rep(c);
    std::vector<Task> source{task(0,0,sequence,
        {exactMatch(ra,0,320),exactMatch(rb,320,64),exactMatch(rc,384,320)})};
    auto query=[&]() {
        return std::vector<Task>{
            task(1,0,sequence.substr(0,352),{exactMatch(ra,0,320)}),
            task(1,352,sequence.substr(352),{exactMatch(rc,32,320)})};
    };
    auto before=query(); f.recover(before);
    require(before[0].matches.size()==1 && before[1].matches.size()==1 &&
            f.bank.stats.recovered_bases==0,
            "short target became searchable without a historical context");
    f.capture(source);
    require(f.bank.entries.size()==2, "actual three-piece path did not capture two junctions");
    auto after=query(); f.recover(after);
    require(after[0].matches.size()==2 && after[1].matches.size()==2 &&
            after[0].matches[1].block==rb && after[0].matches[1].rb==0 &&
            after[0].matches[1].re==32 && after[1].matches[0].block==rb &&
            after[1].matches[0].rb==32 && after[1].matches[0].re==64,
            "long observed parent did not recover short target across working cut");
    require(f.bank.stats.recovered_bases==64 && f.bank.stats.short_children==2 &&
            f.bank.stats.projected && f.bank.stats.alignments,
            "short-target recovery bypassed canonical projection/direct verification");
    verify(source,f.reps);
    require(f.reps.size()==3 && f.reps[ra].seq==a && f.reps[rb].seq==b && f.reps[rc].seq==c,
            "context recovery modified historical representatives");
}

void reverseQueryAndMemberProjection() {
    for (bool indel : {false,true})
    for (bool memberReverse : {false,true}) for (bool queryReverse : {false,true}) {
        Fixture f;
        const auto a=dna(201,320), b=dna(202,64), c=dna(203,320);
        const auto ra=f.rep(a), rb=f.rep(b), rc=f.rep(c);
        // Two inserted and one deleted base keep the ordinary 95% acceptance
        // budget. Their original canonical CIGAR is the projection oracle.
        const auto member=indel ? b.substr(0,20)+"AC"+b.substr(20,20)+b.substr(41) : b;
        const auto memberAlignment=align(b,member,3);
        require(memberAlignment.ok,"indel orientation fixture cannot be directly aligned");
        const uint32_t length=member.size(), coreEnd=320+length;
        const auto sequence=a+(memberReverse ? reverseComplement(member) : member)+c;
        Match observed{rb,320,coreEnd,0,64,memberReverse,memberAlignment};
        f.capture({task(0,0,sequence,{exactMatch(ra,0,320),observed,exactMatch(rc,coreEnd,320)})});
        std::vector<Task> query{task(1,0,queryReverse ? reverseComplement(sequence) : sequence,
            queryReverse ? std::vector<Match>{exactMatch(rc,0,320,0,true),exactMatch(ra,coreEnd,320,0,true)} :
                           std::vector<Match>{exactMatch(ra,0,320),exactMatch(rc,coreEnd,320)})};
        f.recover(query);
        require(query[0].matches.size()==3 && query[0].matches[1].block==rb &&
                query[0].matches[1].qb==320 && query[0].matches[1].qe==coreEnd &&
                query[0].matches[1].rb==0 && query[0].matches[1].re==64 &&
                query[0].matches[1].reverse==(memberReverse!=queryReverse) &&
                query[0].matches[1].alignment.cigar==memberAlignment.cigar &&
                query[0].matches[1].alignment.edits==memberAlignment.edits,
                "context query/member reverse parity or core coordinates changed");
        require(query[0].work.exact==0,"context lookup inflated exact tile-base accounting");
    }
}

void insertionColumnsAreNotInvented() {
    Fixture f;
    const auto a=dna(301,320), b=dna(302,64), c=dna(303,320), inserted=dna(304,9);
    const auto ra=f.rep(a), rb=f.rep(b), rc=f.rep(c);
    const auto member=b.substr(0,32)+inserted+b.substr(32), sequence=a+member+c;
    Match memberMatch{rb,320,393,0,64,false,{true,9,"32=9I32=",inserted}};
    f.capture({task(0,0,sequence,{exactMatch(ra,0,320),memberMatch,exactMatch(rc,393,320)})});
    std::vector<Task> query{task(1,0,sequence,{exactMatch(ra,0,320),exactMatch(rb,320,32),
        exactMatch(rb,361,32,32),exactMatch(rc,393,320)})};
    f.recover(query);
    require(query[0].matches.size()==4 && f.bank.stats.recovered_bases==0,
            "member insertion-only core acquired an invented canonical homology column");
    for (bool reverse : {false,true}) {
        Match parent{rb,100,173,0,64,reverse,{true,9,"32=9I32=",inserted}}, child;
        require(!cropContextMatch(parent,132,141,child),
                "insertion-only parent slice was represented by a nonempty reference span");
        require(cropContextMatch(parent,128,145,child), "flanked insertion slice was lost");
        const auto full=reverse ? reverseComplement(member) : member;
        auto reconstructed=reconstruct(b.substr(child.rb,child.re-child.rb),child.alignment.cigar,
                                       child.alignment.edits);
        if (reverse) reconstructed=reverseComplement(reconstructed);
        require(reconstructed==full.substr(28,17), "cropping shifted an indel/reverse child");
    }
}

void unknownBasesAndContigBoundaries() {
    const auto a=dna(401,160),b=dna(402,160);
    std::vector<Task> tasks{task(0,0,a+"N"),task(0,161,b),task(1,0,a)};
    TaskNeighborhood neighborhood(tasks);
    const auto right=neighborhood.window(1,161,181,256);
    require(right.start==161 && right.seq==b,"context crossed an unknown base on the left");
    const auto left=neighborhood.window(0,140,160,256);
    require(left.start==0 && left.seq==a,"context crossed an unknown base on the right");
    require(neighborhood.window(0,159,162,256).seq.empty(),"unknown core was searchable");
    const auto record=neighborhood.window(2,0,20,256);
    require(record.start==0 && record.seq==a,"context crossed a record boundary");
    Fixture f;
    const auto ra=f.rep(a),rb=f.rep(b);
    f.capture({task(0,0,a,{exactMatch(ra,0,160)}),task(1,0,b,{exactMatch(rb,0,160)})});
    require(f.bank.entries.empty(),"capture joined separate original records");
    const auto rn=f.rep("N");
    f.capture({task(2,0,a+"N"+b,{exactMatch(ra,0,160),exactMatch(rn,160,1),exactMatch(rb,161,160)})});
    require(f.bank.entries.empty(),"capture bridged an unknown base touching a path junction");
    auto broken=tasks; broken[1].start=162;
    bool rejected=false;
    try {TaskNeighborhood invalid(broken);} catch (const std::exception &) {rejected=true;}
    require(rejected,"context silently concatenated noncontiguous work tasks");
}

void sameCoreDifferentFlanks() {
    Fixture f;
    const auto a=dna(501,320),b=dna(502,64),c=dna(503,320),d=dna(504,320),e=dna(505,320);
    const auto ra=f.rep(a),rb1=f.rep(b),rc=f.rep(c),rd=f.rep(d),rb2=f.rep(b),re=f.rep(e);
    f.capture({task(0,0,a+b+c,{exactMatch(ra,0,320),exactMatch(rb1,320,64),exactMatch(rc,384,320)}),
               task(1,0,d+b+e,{exactMatch(rd,0,320),exactMatch(rb2,320,64),exactMatch(re,384,320)})});
    std::vector<Task> query{
        task(2,0,a,{exactMatch(ra,0,320)}),task(2,320,b),task(2,384,c,{exactMatch(rc,0,320)}),
        task(3,0,d,{exactMatch(rd,0,320)}),task(3,320,b),task(3,384,e,{exactMatch(re,0,320)})};
    require(query[1].seq==query[4].seq,"fixture does not contain identical core work tasks");
    f.recover(query);
    require(query[1].matches.size()==1 && query[1].matches[0].block==rb1 &&
            query[4].matches.size()==1 && query[4].matches[0].block==rb2,
            "same-core query reuse leaked a different locus's context");
}

void junctionCoordinatesAndDirectionsAreDistinct() {
    Fixture f;
    const auto a=dna(601,1024),b=dna(602,1024);
    const auto ra=f.rep(a),rb=f.rep(b);
    auto first=task(0,0,a.substr(0,256)+b.substr(0,256),
                    {exactMatch(ra,0,256),exactMatch(rb,256,256)});
    f.capture({first}); require(f.bank.entries.size()==1,"junction was not captured");
    first.contig=1; f.capture({first});
    require(f.bank.entries.size()==1 && f.bank.stats.duplicates==1,
            "identical observed junction was not bounded by deduplication");
    f.capture({task(2,0,a.substr(256,256)+b.substr(0,256),
        {exactMatch(ra,0,256,256),exactMatch(rb,256,256)})});
    require(f.bank.entries.size()==2,"same representatives at different endpoints were conflated");
    f.capture({task(3,0,reverseComplement(a.substr(0,256))+b.substr(0,256),
        {exactMatch(ra,0,256,0,true),exactMatch(rb,256,256)})});
    require(f.bank.entries.size()==3,"opposite member orientations were conflated");
    f.capture({task(4,0,a.substr(0,512),{exactMatch(ra,0,256),exactMatch(ra,256,256,256)})});
    require(f.bank.entries.size()==3,"ordinary continuous representative cut became a junction");
}

void croppingPreservesParentColumns() {
    const auto reference=dna(701,256);
    for (bool reverse : {false,true}) {
        Match parent{7,20,276,0,256,reverse,{true,0,"256=",""}}, child;
        require(cropContextMatch(parent,50,81,child) && child.qb==50 && child.qe==81 &&
                child.rb==(reverse ? 195u : 30u) && child.re==(reverse ? 226u : 61u),
                "canonical halo crop changed exact reverse coordinates");
        require(child.alignment.cigar=="31=" && !cropContextMatch(parent,0,20,child),
                "canonical halo crop invented out-of-parent columns");
    }
}

void canonicalHaloExactAccounting() {
    Fixture f;
    const auto sequence=dna(801,576);
    const auto id=f.rep(sequence);
    std::vector<Task> query{task(1,0,sequence,
        {exactMatch(id,0,256),exactMatch(id,320,256,320)})};
    f.recover(query);
    require(query[0].matches.size()==3 && query[0].matches[1].qb==256 &&
            query[0].matches[1].qe==320 && query[0].matches[1].block==id &&
            f.bank.entries.empty() && f.bank.stats.recovered_bases==64,
            "query-only canonical halo failed to recover the short uncovered core");
    require(query[0].work.exact==0 && f.bank.stats.exact_query_bases==sequence.size(),
            "exact halo evidence was not separated from original tile coverage accounting");
}
} // namespace

int main() {
    try {
        croppingPreservesParentColumns();
        canonicalHaloExactAccounting();
        unknownBasesAndContigBoundaries();
        junctionCoordinatesAndDirectionsAreDistinct();
        shortTargetAcrossTaskBoundaryAndBatchVisibility();
        reverseQueryAndMemberProjection();
        insertionColumnsAreNotInvented();
        sameCoreDifferentFlanks();
        std::cout << "block graph context fixtures passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "block graph context fixtures: " << error.what() << '\n';
        return 1;
    }
}
