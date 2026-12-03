#include "bindash_components.h"
#include "bindash_index.h"
#include <algorithm>
#include <atomic>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <omp.h>

namespace rabbit_bindash {
namespace {
// Every parent update points to a lower ID in the same verified component.
// Stale reads can only miss a pruning opportunity, never invent connectivity.
// CAS at roots prevents lost unions; monotone IDs prevent cycles. Relaxed
// atomics suffice: no other data are published through the parent array.
class ConcurrentComponents {
    std::unique_ptr<std::atomic<uint32_t>[]> parent_;
public:
    explicit ConcurrentComponents(size_t n) : parent_(new std::atomic<uint32_t>[n]) {
        for (uint32_t i = 0; i < n; ++i) parent_[i].store(i, std::memory_order_relaxed);
    }
    uint32_t find(uint32_t id) {
        uint32_t p = parent_[id].load(std::memory_order_relaxed);
        while (p != id) {
            const uint32_t grand = parent_[p].load(std::memory_order_relaxed);
            uint32_t expected = p;
            if (p != grand) parent_[id].compare_exchange_weak(expected, grand, std::memory_order_relaxed);
            id = p; p = grand;
        }
        return id;
    }
    bool same(uint32_t a, uint32_t b) { return find(a) == find(b); }
    bool join(uint32_t a, uint32_t b) {
        for (;;) {
            a = find(a); b = find(b);
            if (a == b) return false;
            if (a < b) std::swap(a, b);
            uint32_t expected = a;
            if (parent_[a].compare_exchange_weak(expected, b, std::memory_order_relaxed)) return true;
        }
    }
    std::vector<uint32_t> labels(size_t n) {
        std::vector<uint32_t> ids(n, UINT32_MAX), result(n);
        uint32_t next = 0;
        for (uint32_t i = 0; i < n; ++i) {
            const uint32_t root = find(i);
            if (ids[root] == UINT32_MAX) ids[root] = next++;
            result[i] = ids[root];
        }
        return result;
    }
};

uint64_t fingerprint(const uint64_t* packed, size_t words) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (size_t i = 0; i < words; ++i) { h ^= packed[i]; h *= 0x100000001b3ULL; h ^= h >> 32; }
    return h;
}

struct Worker {
    std::vector<uint32_t> marks, counts, touched;
    std::vector<Posting> order;
    uint32_t epoch = 0;
    ComponentStats stats;
    explicit Worker(size_t n, uint32_t bins) : marks(n), counts(n) { order.reserve(bins); }
    void begin() {
        if (++epoch == 0) { std::fill(marks.begin(), marks.end(), 0); epoch = 1; }
        touched.clear(); order.clear();
    }
};

// A 256-way high-byte directory narrows a sparse uint16-key lookup without a
// dense bins*65536 table. It changes only search work, never posting contents.
class RadixLookup {
    std::vector<uint32_t> starts_;
public:
    RadixLookup(const Index& index, uint32_t bins, int threads) : starts_(size_t(bins) * 257) {
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (uint32_t bin = 0; bin < bins; ++bin) {
            const auto view = index.binView(bin);
            auto* starts = starts_.data() + size_t(bin) * 257;
            size_t pos = 0;
            for (uint32_t high = 0; high <= 256; ++high) {
                while (pos < view.keys && uint32_t(view.values[pos]) < (high << 8)) ++pos;
                starts[high] = uint32_t(pos); // at most 65536 unique uint16 keys
            }
        }
    }
    Posting lookup(const Index::BinView& view, uint32_t bin, uint16_t value) const {
        const auto* starts = starts_.data() + size_t(bin) * 257;
        const auto begin = view.values + starts[value >> 8];
        const auto end = view.values + starts[(value >> 8) + 1];
        const auto found = std::lower_bound(begin, end, value);
        if (found == end || *found != value) return {};
        const size_t position = found - view.values;
        return {view.ids + view.offsets[position], view.offsets[position + 1] - view.offsets[position],
                view.key_offset + position, view.offsets[position]};
    }
    size_t bytes() const { return starts_.size() * sizeof(uint32_t); }
};

// Equality on a subset of bits is an UPPER BOUND on full 16-bit equality.
// Reject only if that integer upper bound is below minimumCommon(cutoff).
// No statistical confidence bound, resampling or new distance definition.
class BitUpperBound {
    std::vector<uint64_t> packed_;
    uint32_t bits_ = 0, groups_ = 0;
public:
    BitUpperBound(const Data& data, uint32_t required, int threads) : groups_(data.bins / 64) {
        // Select a cheap width from the threshold alone. Collision expectation
        // affects only usefulness/cost; the rejection proof holds for ANY bits.
        for (uint32_t bits : {2u, 4u, 8u})
            if (uint64_t(required) * (uint64_t(1) << bits) >= 2ULL * data.bins) { bits_ = bits; break; }
        if (!bits_) return;
        packed_.resize(data.size() * size_t(groups_) * bits_);
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t id = 0; id < data.size(); ++id) {
            const auto* source = data.signatures(uint32_t(id));
            auto* dest = packed_.data() + id * groups_ * bits_;
            for (uint32_t g = 0; g < groups_; ++g)
                std::copy_n(source + size_t(g) * data.bits, bits_, dest + size_t(g) * bits_);
        }
    }
    bool rejects(uint32_t a, uint32_t b, uint32_t required) const {
        if (!bits_) return false;
        const size_t stride = size_t(groups_) * bits_;
        return Sketch::BinDash::countSameBits(packed_.data() + size_t(a) * stride,
            packed_.data() + size_t(b) * stride, groups_, bits_) < required;
    }
    uint32_t bits() const { return bits_; }
    size_t bytes() const { return packed_.size() * sizeof(uint64_t); }
};

bool withinThreshold(const Data& data, uint32_t a, uint32_t b, uint32_t required,
                     ComponentStats& stats) {
    const uint64_t *lhs = data.signatures(a), *rhs = data.signatures(b);
    uint32_t matched = 0, groups = data.bins / 64;
    for (uint32_t begin = 0; begin < groups; begin += 8) {
        const uint32_t size = std::min(uint32_t(8), groups - begin);
        matched += uint32_t(Sketch::BinDash::countSameBits(
            lhs + size_t(begin) * data.bits, rhs + size_t(begin) * data.bits, size, data.bits));
        stats.packed_groups += size;
        if (matched >= required) return true;
        if (matched + (groups - begin - size) * 64 < required) return false;
    }
    return false;
}
}

std::vector<uint32_t> connectedComponents(const Prepared& prepared, int threads,
                                        double cutoff, ComponentStats* output, bool profile, bool accelerate) {
    if (threads <= 0) throw std::invalid_argument("BinDash components requires positive threads");
    const auto& data = prepared.data;
    const auto& index = prepared.index;
    const uint32_t required = data.minimumCommon(cutoff); // exact native LUT boundary
    const size_t n = data.size();
    if (n > size_t(std::numeric_limits<int>::max())) throw std::invalid_argument("Too many BinDash vertices");
    ComponentStats total;
    if (!n || !required) {
        if (output) *output = total;
        return std::vector<uint32_t>(n, 0); // cutoff=1 makes the whole graph complete
    }
    data.row(0); // validate cached values before entering OpenMP
    ConcurrentComponents components(n);
    const double duplicate_start = omp_get_wtime();
    phmap::flat_hash_map<uint64_t, uint32_t> heads;
    heads.reserve(n);
    std::vector<uint32_t> next(n, UINT32_MAX), unique;
    std::vector<uint8_t> active(n);
    for (uint32_t id = 0; id < n; ++id) {
        const auto* packed = data.signatures(id);
        const auto hash = fingerprint(packed, data.packedWords());
        auto found = heads.find(hash);
        uint32_t duplicate = UINT32_MAX;
        if (found != heads.end())
            for (uint32_t other = found->second; other != UINT32_MAX; other = next[other])
                if (std::equal(packed, packed + data.packedWords(), data.signatures(other))) { duplicate = other; break; }
        if (duplicate != UINT32_MAX) total.unions += components.join(id, duplicate);
        else {
            unique.push_back(id); active[id] = 1;
            if (found == heads.end()) heads.emplace(hash, id);
            else { next[id] = found->second; found->second = id; }
        }
    }
    heads.clear(); heads.rehash(0); std::vector<uint32_t>().swap(next);
    total.unique = unique.size();
    total.duplicate_seconds = omp_get_wtime() - duplicate_start;
    // At this threshold, full signature equality is the only accepted edge.
    if (required == data.bins || unique.size() <= 1) {
        if (output) *output = total;
        return components.labels(n);
    }
    threads = std::min(threads, int(unique.size()));
    const double accelerator_start = omp_get_wtime();
    std::unique_ptr<RadixLookup> radix;
    std::unique_ptr<BitUpperBound> coarse;
    if (accelerate) {
        radix.reset(new RadixLookup(index, data.bins, threads));
        coarse.reset(new BitUpperBound(data, required, threads));
        total.coarse_bits = coarse->bits();
        total.accelerator_bytes = radix->bytes() + coarse->bytes();
    }
    total.accelerator_seconds = omp_get_wtime() - accelerator_start;
    auto numa = rabbit_numa::mode() == rabbit_numa::Mode::Off ? nullptr : prepared.numa;
    // Share immutable view metadata across workers; do not allocate bins*40
    // bytes per thread. Optional NUMA copies need only one view set per node.
    std::vector<std::vector<Index::BinView>> view_sets;
    if (radix) {
        view_sets.resize(1 + (numa ? numa->nodes.size() : 0));
        for (size_t v = 0; v < view_sets.size(); ++v) {
            const auto& source = v ? *numa->index[v - 1] : index;
            view_sets[v].reserve(data.bins);
            for (uint32_t bin = 0; bin < data.bins; ++bin) view_sets[v].push_back(source.binView(bin));
        }
    }
    std::vector<std::unique_ptr<Worker>> workers(threads);
    std::vector<std::exception_ptr> errors(threads);
    const double search_start = omp_get_wtime();
    #pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        size_t slot = 0;
        bool placement = false;
        try { if (numa) { slot = rabbit_numa::workerNode(tid, omp_get_num_threads(), numa->nodes); placement = true; } }
        catch (...) {} // optional locality must not affect correctness
        rabbit_numa::Affinity pin(placement ? &numa->nodes[slot] : nullptr);
        const auto& local_data = numa && pin.bound() ? *numa->data[slot] : data;
        const auto& local_index = numa && pin.bound() ? *numa->index[slot] : index;
        const auto* views = radix ? &view_sets[numa && pin.bound() ? slot + 1 : 0] : nullptr;
        try {
            workers[tid].reset(new Worker(n, data.bins));
        }
        catch (...) { errors[tid] = std::current_exception(); }
        #pragma omp for schedule(dynamic, 8)
        for (size_t qi = 0; qi < unique.size(); ++qi) {
            if (errors[tid]) continue;
            try {
                const uint32_t query = unique[qi];
                auto& w = *workers[tid]; w.begin();
                auto& stats = w.stats;
                const double lookup_start = omp_get_wtime();
                uint64_t postings = 0;
                const auto* row = local_data.row(query);
                for (uint32_t bin = 0; bin < data.bins; ++bin) {
                    auto posting = radix ? radix->lookup((*views)[bin], bin, row[bin]) : local_index.lookup(bin, row[bin]);
                    if (!posting.size) continue;
                    posting.size = std::lower_bound(posting.data, posting.data + posting.size, query) - posting.data;
                    if (posting.size) { w.order.push_back(posting); postings += posting.size; }
                }
                stats.lookup_worker_seconds += omp_get_wtime() - lookup_start;
                if (w.order.size() < required) continue;
                if (postings <= data.bins) {
                    const double scan_start = omp_get_wtime();
                    ++stats.counted_queries;
                    for (const auto& posting : w.order) {
                        stats.posting_visits += posting.size;
                        for (size_t j = 0; j < posting.size; ++j) {
                            const uint32_t target = posting.data[j];
                            if (!active[target]) continue;
                            if (w.marks[target] != w.epoch) {
                                w.marks[target] = w.epoch; w.counts[target] = 0; w.touched.push_back(target);
                            }
                            ++w.counts[target];
                        }
                    }
                    for (uint32_t target : w.touched) if (w.counts[target] >= required) {
                        ++stats.verified_edges;
                        stats.unions += components.join(query, target);
                    }
                    stats.scan_worker_seconds += omp_get_wtime() - scan_start;
                } else {
                    const double order_start = omp_get_wtime();
                    std::sort(w.order.begin(), w.order.end(), [](const Posting& a, const Posting& b) { return a.size < b.size; });
                    stats.order_worker_seconds += omp_get_wtime() - order_start;
                    const double scan_start = omp_get_wtime();
                    // A previously unseen target can match at most the suffix
                    // bins. Once fewer than required remain, it cannot qualify.
                    const size_t prefix = w.order.size() - required + 1;
                    for (size_t p = 0; p < prefix; ++p) {
                        const auto posting = w.order[p];
                        stats.posting_visits += posting.size;
                        for (size_t j = 0; j < posting.size; ++j) {
                            const uint32_t target = posting.data[j];
                            if (!active[target] || w.marks[target] == w.epoch) continue;
                            w.marks[target] = w.epoch; ++stats.candidates;
                            if (components.same(query, target)) { ++stats.connected_skips; continue; }
                            const double verify_start = profile ? omp_get_wtime() : 0;
                            bool accepted = false;
                            if (coarse && coarse->rejects(query, target, required)) ++stats.coarse_rejections;
                            else {
                                ++stats.comparisons;
                                accepted = withinThreshold(local_data, query, target, required, stats);
                            }
                            if (profile) stats.verification_worker_seconds += omp_get_wtime() - verify_start;
                            if (accepted) { ++stats.verified_edges; stats.unions += components.join(query, target); }
                        }
                    }
                    stats.scan_worker_seconds += omp_get_wtime() - scan_start;
                }
            } catch (...) { errors[tid] = std::current_exception(); }
        }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    total.search_seconds = omp_get_wtime() - search_start;
    for (const auto& w : workers) if (w) {
        const auto& s = w->stats;
        total.posting_visits += s.posting_visits; total.candidates += s.candidates;
        total.connected_skips += s.connected_skips; total.comparisons += s.comparisons;
        total.verified_edges += s.verified_edges; total.unions += s.unions;
        total.counted_queries += s.counted_queries; total.packed_groups += s.packed_groups;
        total.coarse_rejections += s.coarse_rejections;
        total.lookup_worker_seconds += s.lookup_worker_seconds;
        total.order_worker_seconds += s.order_worker_seconds;
        total.scan_worker_seconds += s.scan_worker_seconds;
        total.verification_worker_seconds += s.verification_worker_seconds;
    }
    const double end_start = omp_get_wtime();
    auto result = components.labels(n);
    total.canonicalize_seconds = omp_get_wtime() - end_start;
    if (output) *output = total;
    return result;
}
}
