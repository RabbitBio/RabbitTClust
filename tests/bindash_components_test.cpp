#include "bindash_components.h"
#include "bindash_index.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
void require(bool value, const char* reason) { if (!value) throw std::runtime_error(reason); }

std::unique_ptr<rabbit_bindash::Prepared> prepare(const std::vector<std::vector<uint16_t>>& values, uint32_t bins) {
    std::vector<std::unique_ptr<Sketch::BinDash>> owned;
    std::vector<SketchInfo> input;
    rabbit_bindash::Builder builder(bins, 4);
    for (size_t id = 0; id < values.size(); ++id) {
        require(values[id].size() == bins, "invalid test shape");
        std::vector<uint64_t> packed(size_t(bins / 64) * 16);
        for (uint32_t bin = 0; bin < bins; ++bin)
            for (uint32_t bit = 0; bit < 16; ++bit)
                packed[size_t(bin / 64) * 16 + bit] |= uint64_t((values[id][bin] >> bit) & 1) << (bin % 64);
        owned.emplace_back(new Sketch::BinDash(Sketch::BinDash::fromPacked(bins / 64, 19, 16, 42, bins, packed)));
        SketchInfo info;
        info.id = int(100000 + 7 * id); info.binDash = owned.back().get();
        info.kmerSize = 19; info.sketchSize = bins;
        input.push_back(info);
        builder.append(*info.binDash, uint32_t(info.id));
    }
    return builder.finish(input, 4); // kernel retains no pointers to owned objects
}

double distance(const std::vector<uint16_t>& a, const std::vector<uint16_t>& b) {
    uint32_t matches = 0;
    for (size_t i = 0; i < a.size(); ++i) matches += a[i] == b[i];
    const double p = std::ldexp(1.0, -16);
    const double j = std::clamp((double(matches) / a.size() - p) / (1-p), 0.0, 1.0);
    return j <= 0 ? 1 : j >= 1 ? 0 : std::clamp(-std::log(2*j/(1+j)) / 19, 0.0, 1.0);
}

std::vector<uint32_t> oracle(const std::vector<std::vector<uint16_t>>& rows, double cutoff) {
    std::vector<uint32_t> parent(rows.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](uint32_t i) { while (parent[i] != i) i = parent[i]; return i; };
    for (uint32_t i = 0; i < rows.size(); ++i)
        for (uint32_t j = 0; j < i; ++j)
            if (distance(rows[i], rows[j]) <= cutoff) {
                uint32_t a = root(i), b = root(j);
                parent[std::max(a,b)] = std::min(a,b);
            }
    std::vector<uint32_t> canonical(rows.size(), UINT32_MAX), result(rows.size());
    uint32_t count = 0;
    for (uint32_t i = 0; i < rows.size(); ++i) {
        uint32_t r = root(i);
        if (canonical[r] == UINT32_MAX) canonical[r] = count++;
        result[i] = canonical[r];
    }
    return result;
}

void check(const std::vector<std::vector<uint16_t>>& rows, uint32_t bins) {
    auto prepared = prepare(rows, bins);
    std::vector<double> thresholds = {0, .005, .05, .1, .5, 1};
    if (rows.size() >= 3) {
        for (size_t i = 1; i <= 2; ++i) {
            const double d = distance(rows[0], rows[i]);
            thresholds.push_back(d);
            if (d > 0) thresholds.push_back(std::nextafter(d, 0.0));
            if (d < 1) thresholds.push_back(std::nextafter(d, 1.0));
        }
    }
    for (double threshold : thresholds) {
        const auto expected = oracle(rows, threshold);
        for (int threads : {1, 2, 8, 16})
            for (int repeat = 0; repeat < 2; ++repeat) {
                rabbit_bindash::ComponentStats stats;
                require(rabbit_bindash::connectedComponents(*prepared, threads, threshold, &stats) == expected,
                        "accelerated components differ from complete graph");
                require(rabbit_bindash::connectedComponents(*prepared, threads, threshold, nullptr, false, false) == expected,
                        "basic components differ from complete graph");
            }
    }
}
}

int main() {
    try {
        rabbit_numa::setMode(rabbit_numa::Mode::Off);
        check({}, 64);
        check({std::vector<uint16_t>(64, 0)}, 64);
        // All low 8 bits collide: a bit filter must NEVER be an acceptance rule.
        // A--B and B--C share half the bins, whereas A--C share none.
        std::vector<std::vector<uint16_t>> chain(5, std::vector<uint16_t>(64));
        for (uint32_t bin = 0; bin < 64; ++bin) {
            chain[0][bin] = uint16_t(0x1000 + bin);
            chain[1][bin] = uint16_t((bin < 32 ? 0x1000 : 0x2000) + bin);
            chain[2][bin] = uint16_t((bin < 32 ? 0x3000 : 0x2000) + bin);
            chain[3][bin] = uint16_t(0xf000 + bin);
            chain[4][bin] = chain[0][bin]; // exact duplicate, not a sampled duplicate
        }
        check(chain, 64);
        std::reverse(chain.begin(), chain.end());
        check(chain, 64);
        std::mt19937_64 rng(1729);
        for (uint32_t bins : {512u, 1024u, 16384u}) {
            std::vector<std::vector<uint16_t>> rows(41, std::vector<uint16_t>(bins));
            for (auto& row : rows) for (auto& value : row) value = uint16_t(rng());
            for (size_t id = 1; id + 1 < rows.size(); ++id) {
                const size_t source = id - 1;
                for (uint32_t bin = 0; bin < bins; ++bin)
                    if (rng() % 100 < 30 + id % 60) rows[id][bin] = rows[source][bin];
            }
            rows.back() = rows[0];
            check(rows, bins);
        }
        // Exercise the same radix directory against optional NUMA-local CSR
        // views. Discovery/fallback stays portable to single-node/restricted hosts.
        rabbit_numa::setMode(rabbit_numa::Mode::On);
        check(chain, 64);
        rabbit_numa::setMode(rabbit_numa::Mode::Off);
        std::cout << "BinDash threshold components: all oracle, boundary, collision, chain, concurrency checks passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
