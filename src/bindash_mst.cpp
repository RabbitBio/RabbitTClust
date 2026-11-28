#include "bindash_mst.h"
#include "bindash_index.h"
#include "indexed_mst_reduce.h"
#include "mst_search.h"
#include <algorithm>
#include <chrono>
#include <exception>
#include <iostream>
#include <limits>
#include <memory>
#include <vector>
#include <omp.h>

namespace {
uint64_t fingerprint(const uint64_t* packed, size_t words) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (size_t i = 0; i < words; ++i) { h ^= packed[i]; h *= 0x100000001b3ULL; h ^= h >> 32; }
    return h;
}
struct Worker {
    std::vector<uint32_t> marks, counts, touched;
    uint32_t epoch = 0;
    std::vector<std::pair<size_t, rabbit_bindash::Posting>> order;
    uint64_t visits = 0, comparisons = 0, stops = 0, counted = 0;
    explicit Worker(size_t n) : marks(n), counts(n) {}
    void begin() {
        if (++epoch == 0) { std::fill(marks.begin(), marks.end(), 0); epoch = 1; }
        order.clear();
        touched.clear();
    }
};
}

std::vector<EdgeInfo> compute_bindash_mst(
    const std::vector<SketchInfo>& sketches, int threads,
    const rabbit_bindash::Prepared* prepared, double max_distance)
{
    validateMstCutoff(max_distance);
    if (threads <= 0) throw std::invalid_argument("BinDash MST requires positive threads");
    const size_t n = sketches.size();
    if (n > size_t(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Too many BinDash vertices");
    if (prepared && prepared->data.size() != n)
        throw std::invalid_argument("Prepared BinDash MST input size changed");
    if (!n) return {};
    const auto start = std::chrono::steady_clock::now();
    std::unique_ptr<rabbit_bindash::Data> owned_data;
    if (!prepared) owned_data.reset(new rabbit_bindash::Data(sketches, threads));
    const auto& data = prepared ? prepared->data : *owned_data;
    if (prepared) data.validateInput(sketches);
    if (n == 1) return {};

    // Collapse only identical complete signatures, retaining the earliest ID.
    phmap::flat_hash_map<uint64_t, uint32_t> heads;
    heads.reserve(n);
    std::vector<uint32_t> next(n, UINT32_MAX), unique;
    std::vector<uint8_t> active(n);
    std::vector<EdgeInfo> zero_edges;
    for (uint32_t id = 0; id < n; ++id) {
        const auto* packed = data.signatures(id);
        const uint64_t h = fingerprint(packed, data.packedWords());
        auto found = heads.find(h);
        uint32_t duplicate = UINT32_MAX;
        if (found != heads.end())
            for (uint32_t other = found->second; other != UINT32_MAX; other = next[other])
                if (std::equal(packed, packed + data.packedWords(), data.signatures(other))) { duplicate = other; break; }
        if (duplicate != UINT32_MAX) zero_edges.push_back({int(duplicate), int(id), 0.0});
        else {
            unique.push_back(id); active[id] = 1;
            if (found == heads.end()) heads.emplace(h, id);
            else { next[id] = found->second; found->second = id; }
        }
    }
    heads.clear(); heads.rehash(0); std::vector<uint32_t>().swap(next);
    if (unique.size() <= 1) { rabbit_mst::reduce(zero_edges, n); return zero_edges; }
    std::unique_ptr<rabbit_bindash::Index> owned_index;
    if (!prepared) owned_index.reset(new rabbit_bindash::Index(data, unique, threads));
    const auto& index = prepared ? prepared->index : *owned_index;
    if (prepared) std::cerr << "-----BinDash MST reusing construction-time bin/value inverted index\n";
    threads = std::min(threads, int(unique.size()));
    auto numa = rabbit_numa::mode() == rabbit_numa::Mode::Off ? nullptr :
        (prepared ? prepared->numa : rabbit_bindash::NumaReplicas::create(data, index, threads));
    std::vector<std::unique_ptr<Worker>> workers(threads);
    std::vector<int> numa_workers(threads, -1);
    std::vector<rabbit_mst::LocalForest> local;
    for (int t = 0; t < threads; ++t) {
        local.emplace_back(n);
    }
    std::vector<std::exception_ptr> errors(threads);
    // One unordered candidate enumeration, worker-local Kruskal, final merge.
    #pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        size_t slot = 0;
        bool placement = false;
        try {
            if (numa) { slot = rabbit_numa::workerNode(tid, omp_get_num_threads(), numa->nodes); placement = true; }
        } catch (...) {} // shared path if optional placement metadata fails
        rabbit_numa::Affinity pin(placement ? &numa->nodes[slot] : nullptr);
        const auto& local_data = numa && pin.bound() ? *numa->data[slot] : data;
        const auto& local_index = numa && pin.bound() ? *numa->index[slot] : index;
        if (numa && pin.bound()) numa_workers[tid] = numa->nodes[slot].id;
        try {
            workers[tid].reset(new Worker(n)); // first-touch on the query node
            workers[tid]->order.reserve(data.bins);
        } catch (...) { errors[tid] = std::current_exception(); }
    #pragma omp for schedule(dynamic, 8)
    for (size_t qi = 0; qi < unique.size(); ++qi) {
        if (errors[tid]) continue;
        try {
            const uint32_t query = unique[qi];
            auto& w = *workers[tid]; w.begin();
            const auto* row = local_data.row(query);
            uint64_t total_postings = 0;
            for (uint32_t bin = 0; bin < data.bins; ++bin) {
                auto posting = local_index.lookup(bin, row[bin]);
                if (!posting.size) continue;
                // CSR is ID-sorted; each unordered pair is verified once.
                posting.size = std::lower_bound(posting.data, posting.data + posting.size, query) - posting.data;
                if (posting.size) { w.order.push_back({posting.size, posting}); total_postings += posting.size; }
            }
            // Reuse MinHash/KSSD's epoch/touched counting for small posting
            // workloads. This exact branch avoids sorting and packed scans.
            if (total_postings <= data.bins && data.distance(uint32_t(w.order.size())) <= max_distance) {
                ++w.counted;
                for (const auto& item : w.order)
                    for (size_t j = 0; j < item.second.size; ++j) {
                        ++w.visits;
                        const auto target = item.second.data[j];
                        if (!active[target]) continue;
                        if (w.marks[target] != w.epoch) {
                            w.marks[target] = w.epoch; w.counts[target] = 0; w.touched.push_back(target);
                        }
                        ++w.counts[target];
                    }
                for (auto target : w.touched) {
                    const double d = data.distance(w.counts[target]);
                    if (d <= max_distance) local[tid].add({int(target), int(query), d});
                }
            } else {
            std::sort(w.order.begin(), w.order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            if (data.distance(uint32_t(w.order.size())) <= max_distance) {
                for (size_t p = 0; p < w.order.size(); ++p) {
                    const auto posting = w.order[p].second;
                    for (size_t j = 0; j < posting.size; ++j) {
                        ++w.visits;
                        const uint32_t target = posting.data[j];
                        if (!active[target] || w.marks[target] == w.epoch) continue;
                        w.marks[target] = w.epoch;
                        ++w.comparisons;
                        const uint32_t common = local_data.commonBounded(query, target, max_distance);
                        if (common == UINT32_MAX) continue;
                        const double d = data.distance(common);
                        if (d <= max_distance) local[tid].add({int(target), int(query), d});
                    }
                    // Unseen targets can match only the remaining bins.
                    if (data.distance(uint32_t(w.order.size() - p - 1)) > max_distance) {
                        ++w.stops; break;
                    }
                }
            } else ++w.stops;
            }
            if (max_distance == 1.0)
                for (uint32_t target : unique) {
                    if (target >= query) break;
                    if (w.marks[target] != w.epoch)
                        local[tid].add({int(target), int(query), 1.0});
                }
        } catch (...) { errors[tid] = std::current_exception(); }
    }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    #pragma omp parallel for num_threads(threads)
    for (int t = 0; t < threads; ++t) {
        try { local[t].finish(); } catch (...) { errors[t] = std::current_exception(); }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    uint64_t visits = 0, comparisons = 0, stops = 0, accepted = 0, reductions = 0, counted = 0;
    for (int t = 0; t < threads; ++t) {
        if (!workers[t]) continue; // OMP_THREAD_LIMIT / dynamic teams
        visits += workers[t]->visits; comparisons += workers[t]->comparisons; stops += workers[t]->stops;
        accepted += local[t].accepted; reductions += local[t].reductions;
        counted += workers[t]->counted;
    }
    const auto merge_start = std::chrono::steady_clock::now();
    auto result = rabbit_mst::merge(local, n, std::move(zero_edges));
    const double merge_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - merge_start).count();
    std::cerr << "-----BinDash single-pass indexed Kruskal: candidate_passes=1 vertices=" << n
              << " unique=" << unique.size() << " cutoff=" << max_distance
              << " posting_visits=" << visits << " native_comparisons=" << comparisons
              << " prefix_stops=" << stops << " accepted_edges=" << accepted
              << " numa_bound_workers=" << std::count_if(numa_workers.begin(), numa_workers.end(), [](int n) { return n >= 0; })
              << " counted_queries=" << counted
              << " local_reductions=" << reductions << " forest_edges=" << result.size()
              << " sorted_merge_seconds=" << merge_seconds
              << " seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() << "\n";
    return result;
}
