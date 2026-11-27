#include "setsketch_clustering.h"
#include "indexed_mst_reduce.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <omp.h>

namespace {
void requireSet(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
double mash(double j, int k) {
    if (j >= 1.0) return 0.0;
    if (j <= 0.0) return 1.0;
    const double d = -std::log(2.0 * j / (1.0 + j)) / double(k);
    return !std::isfinite(d) || d >= 1.0 ? 1.0 : std::max(0.0, d);
}
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
}

namespace rabbit_setsketch {

struct Prepared::Impl {
    struct Column {
        std::array<size_t, 65> offsets{};
        std::vector<uint32_t> ids;
    };
    struct Stats {
        const Sketch::SetSketch* sketch = nullptr;
        double cardinality = 0.0;
        uint32_t zero = 0, saturated = 0;
    };
    uint32_t np = 10, m = 1024, q = 62;
    int k = 19;
    double base = 2.0, factor = 0.0;
    std::array<double, 64> base_inv{};
    std::vector<Stats> stats;
    std::vector<uint8_t> rows;
    std::vector<Column> columns;
    const uint8_t* row(uint32_t id) const { return rows.data() + size_t(id) * m; }

    double distance(uint32_t a, uint32_t b, bool canonical, double limit = 1.0) const {
        if (canonical && a > b) std::swap(a, b);
        // This is the pinned native joint-MLE kernel, including its actual
        // degenerate-state fallback. No equality/union estimator substitution.
        const double x = std::exp(-double(k) * limit);
        // Round the inverse threshold conservatively; final acceptance still
        // uses the original Mash transform, including equality at the cutoff.
        const double minimum_j = limit >= 1.0 ? 0.0 :
            std::max(0.0, x / (2.0 - x) - 64 * std::numeric_limits<double>::epsilon());
        const double j = Sketch::SetSketch::jaccardFromCoresMLEBounded(
            row(a), row(b), int(m), base_inv.data(), factor,
            stats[a].cardinality, stats[b].cardinality, base, q,
            std::min(stats[a].zero, stats[b].zero) + std::min(stats[a].saturated, stats[b].saturated), minimum_j);
        if (j < 0.0) return std::numeric_limits<double>::infinity();
        return mash(j, k);
    }

    double lowerDistance(uint32_t a, uint32_t b) const {
        const auto& x = stats[a]; const auto& y = stats[b];
        if (x.cardinality <= 0.0 || y.cardinality <= 0.0) return 1.0;
        if (!std::isfinite(x.cardinality) || !std::isfinite(y.cardinality)) return 0.0;
        // The native MLE explicitly clamps J to this marginal-cardinality
        // ratio. But its >30% both-empty/saturated fallback does NOT, so that
        // possible branch must be left unpruned. Marginal extreme counts give
        // a conservative bound without scanning any paired registers.
        const uint64_t possible_extreme = uint64_t(std::min(x.zero, y.zero)) +
                                           std::min(x.saturated, y.saturated);
        if (possible_extreme * 10 > uint64_t(m) * 3) return 0.0;
        const double upper_j = x.cardinality >= y.cardinality ?
            y.cardinality / x.cardinality : x.cardinality / y.cardinality;
        return mash(upper_j, k);
    }
};

Prepared::Prepared() : impl(new Impl) {}
Prepared::~Prepared() = default;

struct Builder::Impl {
    struct Record { uint32_t id; Prepared::Impl::Stats stats; };
    struct Shard {
        std::mutex mutex;
        std::vector<std::vector<uint64_t>> columns;
        std::vector<Record> records;
        explicit Shard(size_t m) : columns(m) {}
    };
    uint32_t np, m;
    std::vector<std::unique_ptr<Shard>> shards;
    std::atomic<bool> finished{false};
    Impl(int precision, int threads) : np(precision), m(uint32_t(1) << precision) {
        for (int i = 0; i < threads; ++i) shards.emplace_back(new Shard(m));
    }
};

Builder::Builder(int np, int threads) {
    requireSet(np >= 4 && np <= 16, "SetSketch index precision must be in [4,16]");
    requireSet(threads > 0, "SetSketch index requires positive threads");
    impl_.reset(new Impl(np, threads));
}

Builder::~Builder() = default;

void Builder::append(const Sketch::SetSketch& sketch, uint32_t original_id) {
    requireSet(!impl_->finished.load(), "SetSketch index already finished");
    requireSet(sketch.getPrecision() == impl_->np, "SetSketch index precision mismatch");
    const auto& core = sketch.getCore();
    requireSet(core.size() == impl_->m, "SetSketch index core size mismatch");
    Prepared::Impl::Stats stats;
    stats.sketch = &sketch;
    // Resolve native lazy cardinality exactly once, in this sketch's creator.
    stats.cardinality = sketch.cardinality();
    for (uint8_t rank : core) {
        requireSet(rank <= sketch.getQ() + 1 && rank < 64, "Invalid SetSketch register");
        stats.zero += rank == 0;
        stats.saturated += rank == sketch.getQ() + 1;
    }
    const size_t worker = omp_in_parallel() ? size_t(omp_get_thread_num()) :
        std::hash<std::thread::id>{}(std::this_thread::get_id());
    auto& shard = *impl_->shards[worker % impl_->shards.size()];
    std::lock_guard<std::mutex> guard(shard.mutex);
    for (uint32_t reg = 0; reg < impl_->m; ++reg)
        shard.columns[reg].push_back((uint64_t(core[reg]) << 32) | original_id);
    shard.records.push_back({original_id, stats});
}

std::unique_ptr<Prepared> Builder::finish(
    const std::vector<SketchInfo>& finalsorted, int threads)
{
    requireSet(threads > 0, "SetSketch index requires positive threads");
    requireSet(!impl_->finished.exchange(true), "SetSketch index finish called twice");
    requireSet(finalsorted.size() <= size_t(std::numeric_limits<int>::max()),
               "SetSketch clustering exceeds supported IDs");
    const auto start = Clock::now();
    std::unique_ptr<Prepared> result(new Prepared);
    auto& data = *result->impl;
    data.np = impl_->np; data.m = impl_->m;
    const size_t n = finalsorted.size();
    data.stats.resize(n);
    phmap::flat_hash_map<uint32_t, uint32_t> remap;
    remap.reserve(n);
    for (uint32_t id = 0; id < n; ++id) {
        const auto& info = finalsorted[id];
        requireSet(info.id >= 0 && info.setSketch, "Missing SetSketch or negative original ID");
        requireSet(!info.isContainment, "Indexed SetSketch does not support containment");
        requireSet(remap.emplace(uint32_t(info.id), id).second, "Duplicate SetSketch original ID");
        const auto& sketch = *info.setSketch;
        requireSet(sketch.getPrecision() == data.np && info.kmerSize == sketch.getKmerSize(),
                   "Inconsistent SetSketch metadata");
        if (id == 0) {
            data.k = sketch.getKmerSize(); data.q = sketch.getQ();
            data.base = sketch.getBase(); data.factor = sketch.getFactor();
            std::copy(sketch.getBaseInvPow(), sketch.getBaseInvPow() + 64, data.base_inv.begin());
        } else {
            finalsorted.front().setSketch->metadata().requireSameFamily(
                sketch.metadata(), "SetSketch clustering");
        }
    }
    std::vector<uint8_t> seen(n, 0);
    for (const auto& shard : impl_->shards) {
        for (const auto& record : shard->records) {
            const auto found = remap.find(record.id);
            requireSet(found != remap.end(), "Unexpected SetSketch construction ID");
            const uint32_t id = found->second;
            requireSet(!seen[id] && record.stats.sketch == finalsorted[id].setSketch,
                       "Repeated or replaced SetSketch construction record");
            seen[id] = 1; data.stats[id] = record.stats;
        }
    }
    requireSet(std::all_of(seen.begin(), seen.end(), [](uint8_t x) { return x != 0; }),
               "Missing SetSketch construction record");
    requireSet(n <= data.rows.max_size() / data.m, "SetSketch index cache is too large");
    data.rows.resize(n * data.m); data.columns.resize(data.m);
    const auto& read_remap = remap;
    std::vector<std::exception_ptr> errors(data.m);
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (uint32_t reg = 0; reg < data.m; ++reg) {
      try {
        auto& column = data.columns[reg];
        std::array<size_t, 64> count{};
        size_t entries = 0;
        for (auto& shard : impl_->shards) {
            auto& source = shard->columns[reg];
            for (uint64_t entry : source) {
                const uint32_t id = read_remap.at(uint32_t(entry));
                const uint8_t rank = uint8_t(entry >> 32);
                data.rows[size_t(id) * data.m + reg] = rank;
                ++count[rank]; ++entries;
            }
            std::vector<uint64_t>().swap(source);
        }
        requireSet(entries == n, "Incomplete SetSketch construction posting column");
        for (size_t rank = 0; rank < 64; ++rank)
            column.offsets[rank + 1] = column.offsets[rank] + count[rank];
        auto cursor = column.offsets;
        column.ids.resize(n);
        // Cache came from emitted postings. This is deterministic CSR packing,
        // not a second pass over the sketches to discover keys.
        for (uint32_t id = 0; id < n; ++id)
            column.ids[cursor[data.rows[size_t(id) * data.m + reg]]++] = id;
      } catch (...) { errors[reg] = std::current_exception(); }
    }
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
    impl_->shards.clear();
    std::cerr << "-----SetSketch construction-time register index: np=" << data.np
              << " sketches=" << n << " postings=" << uint64_t(n) * data.m
              << " compact_seconds=" << elapsed(start)
              << " (native joint-MLE, no post-hoc key extraction)\n";
    return result;
}

} // namespace rabbit_setsketch

namespace {

using SetData = rabbit_setsketch::Prepared::Impl;

std::unique_ptr<rabbit_setsketch::Prepared> prepareFallback(
    const std::vector<SketchInfo>& sketches, int threads)
{
    const int np = sketches.empty() ? 10 :
        (sketches.front().setSketch ? int(sketches.front().setSketch->getPrecision()) : 10);
    rabbit_setsketch::Builder builder(np, threads);
    std::vector<SketchInfo> copy = sketches;
    // Standalone API fallback. Production dispatch supplies construction-time
    // Prepared; tests and callers with only already-built sketches still work.
    for (uint32_t id = 0; id < copy.size(); ++id) {
        requireSet(copy[id].setSketch != nullptr, "Missing SetSketch");
        copy[id].id = int(id);
        builder.append(*copy[id].setSketch, id);
    }
    return builder.finish(copy, threads);
}

void validatePrepared(const SetData& data, const std::vector<SketchInfo>& sketches) {
    requireSet(data.stats.size() == sketches.size(), "Prepared SetSketch input size changed");
    for (size_t i = 0; i < sketches.size(); ++i)
        requireSet(data.stats[i].sketch == sketches[i].setSketch &&
                   sketches[i].kmerSize == data.k && !sketches[i].isContainment,
                   "Prepared SetSketch input order or metadata changed");
}

struct Best {
    int target = -1;
    double distance;
    explicit Best(double limit = 1.0) : distance(limit) {}
    void consider(uint32_t id, double value) {
        if (value < distance || (value == distance &&
            (target < 0 || id < uint32_t(target)))) {
            target = int(id); distance = value;
        }
    }
};

struct SearchScratch {
    std::vector<uint32_t> counts, marks, touched;
    uint32_t epoch = 0;
    uint64_t posting_visits = 0, native_calls = 0, bound_skips = 0, priority_miss_checks = 0, solver_skips = 0;
    explicit SearchScratch(size_t n) : counts(n), marks(n) { touched.reserve(n); }
    void begin() {
        touched.clear();
        if (++epoch == 0) { std::fill(marks.begin(), marks.end(), 0); epoch = 1; }
    }
};

template<class Limit, class Accept>
void visitCandidates(uint32_t query, const SetData& data,
             const std::vector<uint8_t>& active,
             const std::vector<uint32_t>* components,
             bool canonical, SearchScratch& scratch, Limit limit, Accept accept,
             uint32_t target_end = UINT32_MAX)
{
    scratch.begin();
    const size_t n = std::min(data.stats.size(), size_t(target_end));
    auto eligible = [&](uint32_t id) {
        return id < n && id != query && active[id] &&
            (!components || (*components)[id] != (*components)[query]);
    };
    bool has_target = false;
    for (uint32_t id = 0; id < n; ++id)
        if (eligible(id)) { has_target = true; break; }
    if (!has_target) return;
    // Empty native sketches have J=0 even against an identical empty core.
    // This shortcut uses a native boundary case, not absent-posting inference.
    if (data.stats[query].cardinality <= 0.0) {
        if (limit() >= 1.0)
            for (uint32_t id = 0; id < n; ++id) if (eligible(id)) {
                accept(id, 1.0);
            }
        return;
    }
    const uint8_t* row = data.row(query);
    // Registers only prioritize native MLE evaluations. Counting all m rank
    // postings is expensive and supplies no admissible similarity bound.
    // Keep eight shortest postings; ALL other eligible IDs are still checked.
    constexpr size_t priority_registers = 8;
    std::array<std::pair<size_t, uint32_t>, priority_registers> priority;
    priority.fill({std::numeric_limits<size_t>::max(), UINT32_MAX});
    for (uint32_t reg = 0; reg < data.m; ++reg) {
        const auto& column = data.columns[reg];
        const size_t length = column.offsets[row[reg] + 1] - column.offsets[row[reg]];
        const std::pair<size_t, uint32_t> candidate{length, reg};
        if (!(candidate < priority.back())) continue;
        size_t p = priority_registers - 1;
        while (p && candidate < priority[p - 1]) { priority[p] = priority[p - 1]; --p; }
        priority[p] = candidate;
    }
    for (const auto& item : priority) {
        if (item.second == UINT32_MAX) continue;
        const uint32_t reg = item.second;
        const auto& column = data.columns[reg];
        const size_t begin = column.offsets[row[reg]], end = column.offsets[row[reg] + 1];
        scratch.posting_visits += end - begin;
        for (size_t p = begin; p < end; ++p) {
            const uint32_t id = column.ids[p];
            if (!eligible(id)) continue;
            if (scratch.marks[id] != scratch.epoch) {
                scratch.marks[id] = scratch.epoch; scratch.counts[id] = 1;
                scratch.touched.push_back(id);
            } else ++scratch.counts[id];
        }
    }
    // Equality controls priority only, never the acceptance threshold. Raw
    // SetSketch ranks are low entropy; they are not MinHash/BinDash matches.
    // Only nearest-representative Greedy tightens its limit after a good hit.
    // Sorting all MST candidates cannot tighten its fixed cutoff and is wasted
    // O(c log c) work on large libraries.
    if (!canonical)
        std::sort(scratch.touched.begin(), scratch.touched.end(), [&](uint32_t a, uint32_t b) {
            return scratch.counts[a] != scratch.counts[b] ?
                scratch.counts[a] > scratch.counts[b] : a < b;
        });
    auto inspect = [&](uint32_t target) {
        if (data.lowerDistance(query, target) > limit()) {
            ++scratch.bound_skips; return;
        }
        ++scratch.native_calls;
        const double d = data.distance(query, target, canonical, limit());
        if (!std::isfinite(d)) { ++scratch.solver_skips; return; }
        accept(target, d);
    };
    for (uint32_t id : scratch.touched) inspect(id);
    // No shared register is NOT a certificate of native distance 1. In
    // particular the native MLE epsilon boundary can yield a finite distance.
    for (uint32_t id = 0; id < n; ++id)
        if (eligible(id) && scratch.marks[id] != scratch.epoch) {
            ++scratch.priority_miss_checks; inspect(id);
        }
}

Best nearest(uint32_t query, const SetData& data,
             const std::vector<uint8_t>& active,
             const std::vector<uint32_t>* components,
             double limit, bool canonical, SearchScratch& scratch) {
    Best best(limit);
    visitCandidates(query, data, active, components, canonical, scratch,
                    [&] { return best.distance; },
                    [&](uint32_t id, double d) { best.consider(id, d); });
    return best;
}

EdgeInfo makeEdge(uint32_t a, uint32_t b, double distance) {
    if (a > b) std::swap(a, b);
    return {int(a), int(b), distance};
}
void logSearch(const std::vector<SearchScratch>& scratch, const char* method) {
    uint64_t visits = 0, calls = 0, skips = 0, zero = 0, solver = 0;
    for (const auto& s : scratch) {
        visits += s.posting_visits; calls += s.native_calls;
        skips += s.bound_skips; zero += s.priority_miss_checks;
        solver += s.solver_skips;
    }
    std::cerr << "-----SetSketch " << method << " posting_visits=" << visits
              << " native_joint_mle_calls=" << calls << " proven_bound_skips=" << skips
              << " solver_interval_rejections=" << solver
              << " priority_registers=8 priority_miss_checks=" << zero << "\n";
}
}

std::vector<EdgeInfo> compute_setsketch_mst(
    const std::vector<SketchInfo>& sketches, int threads,
    const rabbit_setsketch::Prepared* prepared, double max_distance)
{
    requireSet(std::isfinite(max_distance) && max_distance >= 0.0 && max_distance <= 1.0,
               "SetSketch MST cutoff must be finite and in [0,1]");
    requireSet(threads > 0, "SetSketch MST requires positive threads");
    requireSet(sketches.size() <= size_t(std::numeric_limits<int>::max()), "Too many SetSketch vertices");
    const auto start = Clock::now();
    std::unique_ptr<rabbit_setsketch::Prepared> owned;
    if (!prepared) { owned = prepareFallback(sketches, threads); prepared = owned.get(); }
    const auto& data = *prepared->impl;
    validatePrepared(data, sketches);
    const size_t n = sketches.size();
    if (n <= 1) return {};
    threads = std::min(threads, int(n));
    std::vector<SearchScratch> scratch;
    std::vector<rabbit_mst::LocalForest> local;
    scratch.reserve(threads); local.reserve(threads);
    for (int t = 0; t < threads; ++t) { scratch.emplace_back(n); local.emplace_back(n); }
    const std::vector<uint8_t> active(n, 1);
    std::vector<std::exception_ptr> errors(threads);
    // Same block-local Kruskal pipeline as MinHash/KSSD. The index orders
    // candidates, cardinality bounds prune safely, and native MLE remains the
    // acceptance rule. Target < query prevents repeated pair evaluation.
    #pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
    for (uint32_t query = 0; query < n; ++query) {
        const int tid = omp_get_thread_num();
        if (errors[tid]) continue;
        try {
            visitCandidates(query, data, active, nullptr, true, scratch[tid],
                [&] { return max_distance; },
                [&](uint32_t target, double d) {
                    if (d <= max_distance) local[tid].add(makeEdge(query, target, d));
                }, query);
        } catch (...) { errors[tid] = std::current_exception(); }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    #pragma omp parallel for num_threads(threads)
    for (int t = 0; t < threads; ++t) {
        try { local[t].finish(); } catch (...) { errors[t] = std::current_exception(); }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    uint64_t accepted = 0, reductions = 0;
    for (const auto& part : local) { accepted += part.accepted; reductions += part.reductions; }
    auto mst = rabbit_mst::merge(local, n);
    logSearch(scratch, "MST");
    std::cerr << "-----SetSketch single-pass indexed Kruskal: candidate_passes=1 vertices=" << n
              << " np=" << data.np << " cutoff=" << max_distance
              << " accepted_edges=" << accepted << " local_reductions=" << reductions
              << " forest_edges=" << mst.size() << " seconds=" << elapsed(start) << "\n";
    return mst;
}

std::vector<std::vector<int>> setsketchGreedyCluster(
    const std::vector<SketchInfo>& sketches, double threshold, int threads,
    const rabbit_setsketch::Prepared* prepared)
{
    requireSet(threads > 0, "SetSketch Greedy requires positive threads");
    requireSet(std::isfinite(threshold) && threshold >= 0.0 && threshold <= 1.0,
               "SetSketch threshold must be finite and in [0,1]");
    requireSet(sketches.size() <= size_t(std::numeric_limits<int>::max()), "Too many SetSketch vertices");
    const auto start = Clock::now();
    std::unique_ptr<rabbit_setsketch::Prepared> owned;
    if (!prepared) { owned = prepareFallback(sketches, threads); prepared = owned.get(); }
    const auto& data = *prepared->impl;
    validatePrepared(data, sketches);
    const size_t n = sketches.size();
    std::vector<std::vector<int>> clusters;
    if (n == 0) return clusters;
    // A persistent team reuses its counting buffers across all snapshots.
    // Do not launch more workers than the maximum snapshot can keep busy.
    threads = std::min({threads, int(n), 256});
    std::vector<SearchScratch> scratch;
    scratch.reserve(threads);
    for (int t = 0; t < threads; ++t) scratch.emplace_back(n);
    std::vector<uint8_t> active(n, 0);
    std::vector<int> cluster_of(n, -1);
    const size_t batch_size = std::min(n, std::min<size_t>(256,
        std::max<size_t>(32, size_t(threads) * 4)));
    std::vector<Best> answers(batch_size, Best(threshold));
    std::vector<uint32_t> new_representatives;
    new_representatives.reserve(batch_size);
    clusters.reserve(n);
    uint64_t staged_calls = 0, staged_skips = 0;
    std::exception_ptr failure;
    #pragma omp parallel num_threads(threads)
    {
        SearchScratch& local = scratch[omp_get_thread_num()];
        for (size_t begin = 0; begin < n; begin += batch_size) {
            const size_t end = std::min(n, begin + batch_size);
            #pragma omp for schedule(dynamic, 1)
            for (size_t offset = 0; offset < end - begin; ++offset)
                answers[offset] = nearest(uint32_t(begin + offset), data, active, nullptr,
                                           threshold, false, local);
            #pragma omp single
            {
              try {
                new_representatives.clear();
                // Complete the frozen-snapshot result against EVERY earlier
                // new representative in this batch. This remains exactly
                // serial nearest-rep Greedy for any batch/thread count.
                for (size_t id = begin; id < end; ++id) {
                    Best best = answers[id - begin];
                    for (uint32_t rep : new_representatives) {
                        if (data.lowerDistance(uint32_t(id), rep) > best.distance) {
                            ++staged_skips; continue;
                        }
                        ++staged_calls;
                        best.consider(rep, data.distance(uint32_t(id), rep, false, best.distance));
                    }
                    if (best.target < 0) {
                        cluster_of[id] = int(clusters.size()); clusters.push_back({int(id)});
                        new_representatives.push_back(uint32_t(id)); active[id] = 1;
                    } else {
                        const int cluster = cluster_of[best.target];
                        if (cluster < 0) throw std::logic_error("SetSketch Greedy selected a nonrepresentative");
                        cluster_of[id] = cluster; clusters[cluster].push_back(int(id));
                    }
                }
              } catch (...) { failure = std::current_exception(); }
            }
            if (failure) break;
        }
    }
    if (failure) std::rethrow_exception(failure);
    logSearch(scratch, "Greedy");
    std::cerr << "-----SetSketch native joint-MLE Greedy representatives=" << clusters.size()
              << " np=" << data.np << " staged_native_calls=" << staged_calls
              << " staged_bound_skips=" << staged_skips << " batch_size=" << batch_size
              << " workers=" << threads << " seconds=" << elapsed(start) << "\n";
    return clusters;
}
