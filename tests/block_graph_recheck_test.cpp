// White-box mechanism fixtures: include the implementation in this test TU,
// not in the public API. These states model the boundary after local commit.
// Compile the current shared search implementation into the recovery fixtures.
#include "../src/block_graph.cpp"
#include <random>

namespace {
using namespace rabbitgraph;

void require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

std::string dna(uint32_t seed, size_t length) {
    std::mt19937 random(seed);
    std::string result(length, 'A');
    for (char &base : result) base = "ACGT"[random() % 4];
    // Keep these fixtures in the forward canonical orientation without
    // changing their internal anchors or relying on a lucky hash ordering.
    result.front() = 'A';
    result.back() = 'C';
    return result;
}

std::string variant(std::string sequence) {
    for (size_t position : {size_t(173), size_t(491), size_t(827)})
        if (position < sequence.size())
            sequence[position] = "ACGT"[(detail::ColumnConsensus::code(sequence[position]) + 1) % 4];
    return sequence;
}

struct Fixture {
    Options options;
    std::vector<Rep> reps;
    Exact exact;
    BatchMappings maps;
    std::vector<std::vector<Match>> proposals;
    std::vector<uint32_t> multiplicity;
    FailedProjections failed;
    std::vector<std::string> expected;
    std::vector<Work> work;
    PostcommitStats stats;
    uint32_t oldReps = 0;
    bool omitSparseAnchors = false; // Mechanism injection: exercise dense rescue independently.

    Fixture() {
        options.threads = 2;
        options.endpoint_search = false; options.preserve_evidence = false;
        options.representative_consensus = false;
        options.rescue_anchor_scale = 0;
        require(options.identity == .95 && options.min_match == 128,
                "mechanism tests must retain the production identity/minimum span");
    }

    uint32_t rep(const std::string &sequence) {
        require(reverseComplement(sequence) >= sequence, "noncanonical fixture representative");
        const uint32_t id = reps.size();
        reps.push_back({sequence, {0, uint32_t(sequence.size())}, NONE});
        if (sequence.size() >= options.min_match && knownSequence(sequence)) exact.insert(reps, id);
        return id;
    }

    uint32_t occurrence(uint32_t block, bool created, bool provisionalCoverage,
                        bool reverse = false, uint32_t offset = 0, uint32_t copies = 1) {
        const uint32_t length = reps[block].seq.size(), local = maps.size();
        Match match{block, offset, offset + length, 0, length, reverse,
                    {true, 0, std::to_string(length) + "=", ""}};
        maps.push_back({{match, created}});
        proposals.emplace_back();
        // Only the candidate's query span is consulted by the helper. A
        // provisional candidate is deliberately not treated as final evidence.
        if (provisionalCoverage) proposals.back().push_back(match);
        multiplicity.push_back(copies);
        failed.emplace_back();
        expected.push_back(reverse ? reverseComplement(reps[block].seq) : reps[block].seq);
        return local;
    }

    std::vector<uint32_t> run() {
        omp_set_num_threads(options.threads);
        detail::CandidateSketcher sketcher(options);
        // Historical indexes contain only the old snapshot. The helper owns
        // the stable-new-target indexes and must never insert query roots.
        std::vector<Rep> historical(reps.begin(), reps.begin() + oldReps);
        Index index;
        Index::Pending pending;
        if (!omitSparseAnchors) index.prepare(pending, historical, 0, options);
        index.apply(pending, options);
        SketchIndex sketch;
        sketch.add(historical, 0, options, sketcher);
        RescueSeeds rescue;
        rescue.add(historical, 0, options);
        work.resize(maps.size());
        std::vector<SearchScratch> scratch(options.threads);
        std::vector<SearchTrace> traces(maps.size());
        auto remap = recheckPrivateRoots(maps, proposals, multiplicity, failed, reps, exact,
                                         oldReps, index, sketch, rescue, sketcher, options,
                                         work, scratch, &traces, stats);
        verify();
        return remap;
    }

    void verify() const {
        for (size_t i = 0; i < maps.size(); ++i) {
            require(!maps[i].empty(), "recheck discarded an entire occurrence");
            uint32_t end = maps[i].front().match.qb;
            std::string actual;
            for (const auto &placement : maps[i]) {
                const auto &match = placement.match;
                require(match.block < reps.size(), "invalid compacted representative ID");
                require(match.qb == end && match.qe > match.qb,
                        "recheck introduced query gap/overlap");
                std::string piece = reconstruct(reps[match.block].seq.substr(match.rb, match.re - match.rb),
                                                match.alignment.cigar, match.alignment.edits);
                if (match.reverse) piece = reverseComplement(piece);
                require(piece.size() == match.qe - match.qb, "CIGAR query span changed");
                actual += piece;
                end = match.qe;
            }
            require(actual == expected[i], "recheck occurrence reconstruction differs");
        }
    }
};

void ordinaryOldTarget(bool dense) {
    Fixture f;
    f.options.rescue_anchor_scale = dense ? 8 : 0;
    f.omitSparseAnchors = dense;
    const auto original = dna(47, 1536);
    f.rep(original);
    f.oldReps = 1;
    const auto source = f.rep(variant(original));
    f.occurrence(source, true, true);
    const auto remap = f.run();
    require(f.stats.eligible == 1 && f.stats.recovered == 1 && f.stats.retired == 1,
            "normal Sketch/anchor recheck did not recover the singleton");
    require(f.stats.recovered_bases == original.size() && f.stats.tails == 0,
            "full-length recheck was fragmented");
    require(f.maps[0].size() == 1 && f.maps[0][0].match.block == 0 && !f.maps[0][0].created,
            "recovered singleton did not use the historical representative");
    require(remap.size() == 2 && remap[0] == 0 && remap[source] == NONE && f.reps.size() == 1,
            "recovered private root was not retired");
    require(f.work[0].sketch_queries && f.work[0].alignments,
            "test bypassed ordinary Sketch and direct alignment");
    if (dense) require(f.work[0].rescue_queries && f.work[0].rescue_bases == original.size(),
                       "dense fixture did not execute the rescue path");
    require(f.exact.lookup(f.reps, original) == 0 && f.exact.lookup(f.reps, variant(original)) == NONE,
            "Exact retains a retired query or lost the historical representative");
}

void partialReverseAndCompaction() {
    Fixture f;
    const auto core = dna(89, 1024);
    f.rep(core);
    f.oldReps = 1;
    const auto query = dna(90, 80) + core + dna(91, 80);
    const auto source = f.rep(query);
    const auto stable = f.rep(dna(92, 768));
    f.occurrence(source, true, true, true, 31);
    f.occurrence(stable, true, false);
    const auto remap = f.run();
    require(f.stats.recovered == 1 && f.stats.tails == 2 && f.stats.retired == 1,
            "partial reverse match did not preserve both private tails");
    require(f.stats.recovered_bases == core.size(), "partial recheck recovered unexpected columns");
    require(remap[source] == NONE && remap[stable] == 1 && f.reps.size() == 4,
            "new representative IDs were not compacted around retired root");
    require(f.maps[0].size() == 3 && f.maps[0][1].match.block == 0 &&
            f.maps[0][1].match.reverse && f.maps[0][1].match.qb == 31 + 80 &&
            f.maps[0][1].match.qe == 31 + 80 + core.size(),
            "reverse source lifting changed recovered core coordinates");
    require(f.maps[1][0].match.block == 1 && f.exact.lookup(f.reps, f.expected[1]) == 1,
            "stable new representative was not remapped in paths and Exact");
    require(f.exact.lookup(f.reps, core) == 0, "compaction changed historical Exact identity");
}

void freshStableTarget() {
    Fixture f;
    f.rep(dna(17, 1536));
    f.oldReps = 1;
    const auto targetSequence = dna(18, 1536);
    const auto source = f.rep(variant(targetSequence));
    const auto target = f.rep(targetSequence);
    f.occurrence(source, true, true);
    f.occurrence(target, true, false);
    const auto remap = f.run();
    require(f.stats.recovered == 1 && f.stats.new_targets == 1,
            "stable new target was invisible to postcommit recheck");
    require(remap[source] == NONE && remap[target] == 1 && f.maps[0][0].match.block == 1 &&
            f.maps[1][0].match.block == 1, "fresh target changed during root compaction");
}

void historicalExactCollisionChain() {
    Fixture f;
    const auto sequence = dna(32, 1536);
    f.rep(sequence);
    f.oldReps = 1;
    // Simulate a newly private copy prepended to the same Exact chain. A
    // filtered self-hit must not hide normal indexed access to the old copy.
    const auto source = f.rep(sequence);
    require(f.reps[source].collision == 0 && f.exact.lookup(f.reps, sequence) == source,
            "fixture does not exercise historical Exact collision restoration");
    f.occurrence(source, true, true);
    f.run();
    require(f.stats.recovered == 1 && f.exact.lookup(f.reps, sequence) == 0 &&
            f.reps[0].collision == NONE, "historical Exact collision chain was corrupted");
}

void sharedRootsAreNotQueries() {
    for (bool duplicateResidual : {false, true}) {
        Fixture f;
        const auto original = dna(55, 1536);
        f.rep(original);
        f.oldReps = 1;
        const auto source = f.rep(variant(original));
        f.occurrence(source, true, true, false, 0, duplicateResidual ? 2 : 1);
        if (!duplicateResidual) f.occurrence(source, false, false);
        const auto remap = f.run();
        require(f.stats.eligible == 0 && f.stats.shared_skipped == 1 && f.stats.recovered == 0 &&
                remap.empty() && f.reps.size() == 2,
                "shared/duplicate residual was treated as a private singleton");
    }
}

void failureCacheRequiresUnchangedOverlappingTarget() {
    for (int mode = 0; mode < 3; ++mode) {
        Fixture f;
        const auto stored = dna(61, 1536), query = variant(stored);
        f.rep(stored);
        f.oldReps = 1;
        const auto source = f.rep(query);
        f.occurrence(source, true, true);
        f.failed[0].push_back({mode == 2 ? uint32_t(query.size()) : 0u,
                              uint32_t(query.size() + (mode == 2 ? 10 : 0)), 0, 0});
        if (mode == 1) {
            f.options.representative_consensus = true;
            auto alignment = align(stored, query, 128);
            require(alignment.ok, "consensus fixture alignment failed");
            auto &profile = f.reps[0].profile;
            profile.exactCopy();
            profile.observe(stored, 0, query, parse(alignment.cigar));
            profile.observe(stored, 0, query, parse(alignment.cigar));
            require(profile.revision > 0 && profile.matching(stored) == query,
                    "consensus fixture did not change the target matching sequence");
        }
        f.run();
        if (mode == 0) {
            require(f.stats.failed_targets == 1 && f.stats.recovered == 0 && f.stats.alignments == 0,
                    "unchanged overlapping failed target was retried");
        } else {
            require(f.stats.failed_targets == 0 && f.stats.recovered == 1,
                    "changed or nonoverlapping failed evidence incorrectly suppressed target");
            require(f.maps[0][0].match.alignment.distance == 3,
                    "accepted alignment was not encoded against immutable stored DNA");
        }
    }
}

void simultaneousSourcesCannotMatchEachOther() {
    Fixture f;
    f.options.rescue_anchor_scale = 8;
    f.rep(dna(71, 1536));
    f.oldReps = 1;
    const auto first = dna(72, 1536);
    const auto a = f.rep(first), b = f.rep(variant(first));
    f.occurrence(a, true, true);
    f.occurrence(b, true, true);
    const auto remap = f.run();
    require(f.stats.eligible == 2 && f.stats.new_targets == 0 && f.stats.recovered == 0 &&
            remap.empty() && f.reps.size() == 3,
            "one-round recheck introduced source-to-source dependency/cycle");
    require(f.maps[0][0].match.block == a && f.maps[1][0].match.block == b,
            "unmatched roots were silently merged");
}

void uncoveredRootsAreNotRetried() {
    Fixture f;
    const auto original = dna(81, 1536);
    f.rep(original);
    f.oldReps = 1;
    f.occurrence(f.rep(variant(original)), true, false);
    f.run();
    require(f.stats.eligible == 0 && f.stats.recovered == 0,
            "bounded recheck expanded into an unrestricted second search");
}
} // namespace

int main() {
    try {
        ordinaryOldTarget(false);
        ordinaryOldTarget(true);
        partialReverseAndCompaction();
        freshStableTarget();
        historicalExactCollisionChain();
        sharedRootsAreNotQueries();
        failureCacheRequiresUnchangedOverlappingTarget();
        simultaneousSourcesCannotMatchEachOther();
        uncoveredRootsAreNotRetried();
        std::cout << "postcommit recheck mechanics and reconstruction passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "postcommit recheck test: " << error.what() << '\n';
        return 1;
    }
}
