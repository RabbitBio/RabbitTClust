#include "bindash_greedy.h"
#include "bindash_mst.h"
#include "bindash_representatives.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

namespace {
void check(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); }
using Rows = std::vector<std::vector<uint16_t>>;
std::vector<uint64_t> pack(const std::vector<uint16_t>& row) {
    std::vector<uint64_t> words(row.size() / 4);
    for (size_t b = 0; b < row.size(); ++b)
        for (size_t bit = 0; bit < 16; ++bit)
            if (row[b] & (1u << bit)) words[(b / 64) * 16 + bit] |= uint64_t(1) << (b % 64);
    return words;
}
double distance(const std::vector<uint16_t>& a, const std::vector<uint16_t>& b) {
    size_t same = 0;
    for (size_t i = 0; i < a.size(); ++i) same += a[i] == b[i];
    const double j = std::max(0., std::min(1., (double(same) / a.size() - 1. / 65536) / (1. - 1. / 65536)));
    return j == 0 ? 1 : j == 1 ? 0 : std::min(1., -std::log(2 * j / (1 + j)) / 21);
}
std::vector<std::vector<int>> greedyOracle(const Rows& rows, double cutoff) {
    std::vector<std::vector<int>> result;
    for (size_t q = 0; q < rows.size(); ++q) {
        int best = -1;
        double limit = cutoff;
        for (size_t c = 0; c < result.size(); ++c) {
            const double d = distance(rows[q], rows[result[c][0]]);
            if (d <= limit && (best < 0 || d < limit)) { best = int(c); limit = d; }
        }
        if (best < 0) result.push_back({int(q)});
        else result[best].push_back(int(q));
    }
    return result;
}
struct Dsu {
    std::vector<int> parent;
    explicit Dsu(size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    int find(int a) { return parent[a] == a ? a : parent[a] = find(parent[a]); }
    bool join(int a, int b) {
        a = find(a); b = find(b); if (a == b) return false;
        parent[std::max(a, b)] = std::min(a, b); return true;
    }
};
void checkMst(const Rows& rows, const std::vector<EdgeInfo>& actual, double cutoff) {
    std::vector<EdgeInfo> edges;
    for (size_t a = 0; a < rows.size(); ++a)
        for (size_t b = a + 1; b < rows.size(); ++b) {
            const double d = distance(rows[a], rows[b]);
            if (d <= cutoff) edges.push_back({int(a), int(b), d});
        }
    std::sort(edges.begin(), edges.end(), [](const auto& a, const auto& b) { return a.dist < b.dist; });
    Dsu expected(rows.size()), observed(rows.size());
    double expected_weight = 0, actual_weight = 0;
    size_t expected_edges = 0;
    for (const auto& e : edges) if (expected.join(e.preNode, e.sufNode)) {
        expected_weight += e.dist; ++expected_edges;
    }
    for (const auto& e : actual) {
        check(e.preNode >= 0 && e.sufNode >= 0 && size_t(e.preNode) < rows.size() &&
              size_t(e.sufNode) < rows.size(), "invalid MST endpoint");
        check(e.dist == distance(rows[e.preNode], rows[e.sufNode]) && e.dist <= cutoff, "MST edge distance");
        check(observed.join(e.preNode, e.sufNode), "MST cycle");
        actual_weight += e.dist;
    }
    check(actual.size() == expected_edges && std::abs(actual_weight - expected_weight) < 1e-10,
          "MST weight/count differs from complete-graph oracle");
    for (size_t i = 0; i < rows.size(); ++i)
        check(expected.find(int(i)) == observed.find(int(i)), "MST components differ from oracle");
}
void blockTransitions() {
    rabbit_bindash::RepresentativeIndex index(3);
    for (size_t run : {size_t(401), size_t(67)}) {
        std::vector<std::array<uint64_t, 3>> keys;
        for (uint32_t q = 0; q < run; ++q) {
            keys.push_back({uint64_t(7), (uint64_t(1) << 16) | (q % 7), (uint64_t(2) << 16) | q});
            index.add(q, keys.back().data(), 3);
            // Check every transition, partial block, singleton, and arena growth.
            for (const auto& query : {keys.front(), keys.back()}) {
                std::vector<rabbit_bindash::ActivePosting> lists;
                index.gather(query.data(), 3, lists);
                for (const auto& list : lists) {
                    std::vector<uint32_t> actual, expected;
                    index.visit(list, [&](uint32_t id) { actual.push_back(id); });
                    for (size_t i = keys.size(); i; --i)
                        if (keys[i - 1][list.bin] == query[list.bin]) expected.push_back(uint32_t(i - 1));
                    check(actual == expected && list.length == expected.size(), "blocked representative traversal");
                }
                rabbit_bindash::Scratch scratch(keys.size());
                index.count(query.data(), 3, scratch);
                for (size_t i = 0; i < keys.size(); ++i) {
                    uint32_t expected = 0;
                    for (size_t b = 0; b < 3; ++b) expected += keys[i][b] == query[b];
                    check(scratch.counts[i] == expected, "blocked representative counts");
                }
            }
        }
        check(index.postings() == run * 3, "logical posting count");
        index.clearDelta();
        check(index.keys() == 0 && index.postings() == 0, "delta reset");
    }
}
void exercise(uint32_t bins, size_t n, bool crowded, bool numa) {
    std::mt19937 rng(107 + bins);
    Rows rows(n, std::vector<uint16_t>(bins));
    for (size_t q = 0; q < n; ++q) {
        for (uint32_t b = 0; b < bins; ++b)
            rows[q][b] = uint16_t(crowded ? rng() % 8 : rng());
        // Long shared postings plus distinct signatures exercise all block sizes.
        if (crowded) for (uint32_t b = 0; b < bins / 4; ++b) rows[q][b] = uint16_t(b);
        if (q && q % 13 == 0) rows[q] = rows[q - 1];
        if (q > 2 && q % 19 == 0) {
            rows[q] = rows[q - 2]; rows[q][q % bins] ^= 1;
        }
    }
    std::vector<std::unique_ptr<Sketch::BinDash>> owned;
    std::vector<SketchInfo> sketches(n), metadata(n);
    std::vector<std::vector<uint64_t>> packed;
    for (size_t q = 0; q < n; ++q) {
        packed.push_back(pack(rows[q]));
        owned.emplace_back(new Sketch::BinDash(Sketch::BinDash::fromPacked(bins / 64, 21, 16, 42, bins, packed.back())));
        sketches[q].id = int(7 + (n - q) * 2); // non-dense, reversed external IDs
        sketches[q].kmerSize = 21; sketches[q].sketchSize = bins;
        metadata[q] = sketches[q];
        sketches[q].binDash = owned.back().get();
    }
    rabbit_numa::setMode(numa ? rabbit_numa::Mode::On : rabbit_numa::Mode::Off);
    rabbit_bindash::Builder builder(bins, 4);
    #pragma omp parallel for num_threads(4)
    for (size_t q = 0; q < n; ++q)
        builder.appendPacked(packed[q].data(), packed[q].size(), bins, uint32_t(metadata[q].id), 21, 42);
    auto prepared = builder.finish(metadata, 4);
    // Tiled directory lookups must also handle keys missing from a subset index.
    std::vector<uint32_t> subset;
    for (uint32_t q = 0; q < n; q += 2) subset.push_back(q);
    rabbit_bindash::Index index(prepared->data, subset, 2);
    std::vector<uint32_t> queries(n);
    std::iota(queries.begin(), queries.end(), 0u); std::shuffle(queries.begin(), queries.end(), rng);
    for (size_t first = 0; first < n; first += rabbit_bindash::Index::queryTile) {
        const size_t count = std::min(rabbit_bindash::Index::queryTile, n - first);
        std::vector<uint64_t> keys(count * bins);
        for (uint32_t b = 0; b < bins; b += rabbit_bindash::Index::binTile) {
            index.keyIdsTile(prepared->data, queries.data() + first, count, b,
                            std::min(rabbit_bindash::Index::binTile, bins - b), keys.data());
        }
        for (size_t q = 0; q < count; ++q) for (uint32_t b = 0; b < bins; ++b) {
            std::vector<uint32_t> expected;
            for (auto id : subset) if (rows[id][b] == rows[queries[first + q]][b]) expected.push_back(id);
            const auto list = index.lookup(b, rows[queries[first + q]][b]);
            check(list.size == expected.size(), "scalar posting length");
            for (size_t i = 0; i < expected.size(); ++i) check(list.data[i] == expected[i], "scalar posting IDs");
            check(keys[q * bins + b] == list.key_id, "tiled key ID / missing key");
        }
    }
    for (double cutoff : {0., 0.025, 0.05, 1.}) {
        const auto expected = greedyOracle(rows, cutoff);
        for (int threads : {1, 4}) {
            check(bindashGreedyCluster(metadata, cutoff, threads, prepared.get()) == expected, "prepared Greedy oracle");
            check(bindashGreedyCluster(sketches, cutoff, threads) == expected, "standalone Greedy oracle");
            checkMst(rows, compute_bindash_mst(metadata, threads, prepared.get(), cutoff), cutoff);
        }
        checkMst(rows, compute_bindash_mst(sketches, 3, nullptr, cutoff), cutoff);
    }
}
}
int main() {
    try {
        blockTransitions();
        exercise(64, 1, false, false);
        exercise(128, 67, false, false);
        exercise(64, 321, true, false);
        exercise(1024, 65, true, false);
        exercise(128, 35, true, true);
        std::cout << "BinDash blocked queries, representative lists, Greedy and MST oracle checks passed\n";
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
