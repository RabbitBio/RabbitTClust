#include "bindash_greedy.h"
#include "bindash_index.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <exception>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <omp.h>

namespace {

struct ActivePosting {
    uint32_t head;
    uint32_t length;
    uint32_t bin;
};

// Each posting key includes the bin position and all 16 signature bits. When
// sketch construction supplied a shared index, reuse its compact key IDs and
// activate only representative occurrences. Queries never scan nonrepresentative
// whole-input postings. The standalone oracle/API keeps the sparse-key fallback.
class RepresentativeIndex {
    struct Posting {
        uint32_t representative;
        uint32_t next;
        uint32_t length;
    };
    static constexpr uint32_t none = std::numeric_limits<uint32_t>::max();
    const rabbit_bindash::Index* shared_ = nullptr;
    bool compact_shared_ = false;
    rabbit_numa::Vector<uint32_t> compact_heads_;
    size_t active_keys_ = 0;
    phmap::flat_hash_map<uint64_t, uint32_t> heads_;
    rabbit_numa::Vector<Posting> postings_;

    uint32_t head(uint64_t slot) const {
        if (compact_shared_) return compact_heads_[slot];
        const auto found = heads_.find(slot);
        return found == heads_.end() ? none : found->second;
    }

public:
    explicit RepresentativeIndex(const rabbit_bindash::Index* shared = nullptr,
                                 bool compact_shared = true, int node = -1)
        : shared_(shared), compact_shared_(shared && compact_shared),
          compact_heads_(compact_shared_ ? shared->keys() : 0, none, rabbit_numa::Allocator<uint32_t>(node)),
          postings_(rabbit_numa::Allocator<Posting>(node)) {}

    // Only the per-batch sparse delta is cleared. Retain its allocations, and
    // never allocate/clear a whole-library heads array for every small batch.
    void clearDelta() {
        if (compact_shared_)
            throw std::logic_error("Cannot clear the frozen BinDash representative view as a delta");
        heads_.clear();
        postings_.clear();
        active_keys_ = 0;
    }

    void add(uint32_t representative, const uint64_t* slots, uint32_t bins) {
        if (postings_.size() > static_cast<size_t>(none) - bins)
            throw std::length_error("BinDash representative posting pool exceeds 32-bit offsets");
        for (uint32_t bin = 0; bin < bins; ++bin) {
            uint32_t* head_ptr;
            head_ptr = compact_shared_ ? &compact_heads_[slots[bin]] :
                &heads_.try_emplace(slots[bin], none).first->second;
            uint32_t& head = *head_ptr;
            if (head == none) ++active_keys_;
            const uint32_t length = head == none ? 1 : postings_[head].length + 1;
            postings_.push_back({representative, head, length});
            head = static_cast<uint32_t>(postings_.size() - 1);
        }
    }

    // Called in the serial phase; no vector resize or hash insertion is
    // permitted while the following per-bin activation loop is running.
    size_t prepareActivation(size_t representatives, uint32_t bins) {
        const size_t base = postings_.size();
        if (representatives > (size_t(none) - base) / bins)
            throw std::length_error("BinDash representative posting pool exceeds 32-bit offsets");
        postings_.resize(base + representatives * bins);
        return base;
    }

    size_t activateBin(uint32_t bin, const std::vector<uint32_t>& representatives,
                       size_t first, size_t query_begin, const uint64_t* slots,
                       uint32_t bins, size_t base) {
        size_t new_keys = 0;
        // Distinct bins have disjoint key slots and posting cells. Each bin
        // inserts representatives in exactly the original serial order.
        for (size_t i = first; i < representatives.size(); ++i) {
            const uint32_t rep = representatives[i];
            const uint64_t slot = slots[(size_t(rep) - query_begin) * bins + bin];
            uint32_t& head = compact_heads_[slot];
            if (head == none) ++new_keys;
            const uint32_t length = head == none ? 1 : postings_[head].length + 1;
            const size_t pos = base + (i - first) * bins + bin;
            postings_[pos] = {rep, head, length};
            head = uint32_t(pos);
        }
        return new_keys;
    }
    void activated(size_t new_keys) { active_keys_ += new_keys; }

    uint64_t count(const uint64_t* slots, uint32_t bins,
                   rabbit_bindash::Scratch& scratch) const {
        scratch.begin();
        uint64_t visits = 0;
        for (uint32_t bin = 0; bin < bins; ++bin) {
            for (uint32_t pos = head(slots[bin]); pos != none; pos = postings_[pos].next) {
                scratch.add(postings_[pos].representative);
                ++visits;
            }
        }
        return visits;
    }

    uint64_t gather(const uint64_t* slots, uint32_t bins,
                    std::vector<ActivePosting>& order) const {
        order.clear();
        uint64_t total = 0;
        for (uint32_t bin = 0; bin < bins; ++bin) {
            const uint32_t pos = head(slots[bin]);
            if (pos == none) continue;
            const uint32_t length = postings_[pos].length;
            order.push_back({pos, length, bin});
            total += length;
        }
        return total;
    }

    template<class Visitor>
    void visit(uint32_t head, Visitor&& visitor) const {
        for (uint32_t pos = head; pos != none; pos = postings_[pos].next)
            visitor(postings_[pos].representative);
    }

    size_t keys() const { return active_keys_; }
    size_t postings() const { return postings_.size(); }
};

struct BestMatch {
    int representative = -1;
    double distance = 1.0;

    void consider(uint32_t id, double candidate_distance, double threshold) {
        if (candidate_distance <= threshold &&
            (representative < 0 || candidate_distance < distance ||
             (candidate_distance == distance && id < static_cast<uint32_t>(representative)))) {
            representative = static_cast<int>(id);
            distance = candidate_distance;
        }
    }
};

struct QueryStats {
    uint64_t queries = 0;
    uint64_t reused = 0;
    uint64_t postings = 0;
    uint64_t available_postings = 0;
    uint64_t candidates = 0;
    uint64_t accepted_candidates = 0;
    uint64_t bound_rejected = 0;
    uint64_t counted_queries = 0;
    uint64_t prefix_queries = 0;
    uint64_t native_checks = 0;
    uint64_t prefix_stops = 0;
};

BestMatch nearestSnapshot(const RepresentativeIndex& index,
                          const rabbit_bindash::Data& data, uint32_t query,
                          const uint64_t* slots, uint32_t minimum_common,
                          double threshold, BestMatch match,
                          rabbit_bindash::Scratch& scratch,
                          std::vector<ActivePosting>& order, QueryStats& stats) {
    scratch.begin();
    const uint64_t all_visits = index.gather(slots, data.bins, order);
    stats.available_postings += all_visits;
    // Empty posting bins cannot match any active representative. Even a
    // hypothetical target matching every remaining nonempty bin must pass the
    // native threshold; otherwise the entire snapshot query is impossible.
    if (order.size() < minimum_common) {
        ++stats.bound_rejected;
        return match;
    }

    // A data-independent work bound: when all postings together contain no
    // more entries than one sketch has bins, count them directly. This avoids
    // a sort and full packed comparisons for a tiny candidate workload.
    if (all_visits <= data.bins) {
        ++stats.counted_queries;
        stats.postings += all_visits;
        for (const auto& posting : order)
            index.visit(posting.head, [&](uint32_t id) { scratch.add(id); });
        stats.candidates += scratch.touched.size();
        for (uint32_t id : scratch.touched) {
            const uint32_t common = scratch.counts[id];
            if (common < minimum_common) continue;
            ++stats.accepted_candidates;
            match.consider(id, data.distance(common), threshold);
        }
        return match;
    }

    ++stats.prefix_queries;
    std::sort(order.begin(), order.end(), [](const ActivePosting& a, const ActivePosting& b) {
        return a.length != b.length ? a.length < b.length : a.bin < b.bin;
    });
    // A representative not yet encountered can match only the unvisited
    // nonempty bins. If their *best possible* native distance is strictly
    // worse than the current winner/threshold, none can qualify or win a tie.
    // Every encountered candidate is checked once with the complete native
    // packed kernel, so no approximate count ever controls assignment.
    for (size_t p = 0; p < order.size(); ++p) {
        const uint32_t remaining = static_cast<uint32_t>(order.size() - p);
        const double limit = match.representative < 0 ? threshold : match.distance;
        if (data.distance(remaining) > limit) {
            ++stats.prefix_stops;
            break;
        }
        index.visit(order[p].head, [&](uint32_t id) {
            ++stats.postings;
            if (scratch.marks[id] == scratch.epoch) return;
            scratch.add(id);
            ++stats.candidates;
            ++stats.native_checks;
            const double current_limit = match.representative < 0 ? threshold : match.distance;
            const uint32_t common = data.commonBounded(query, id, current_limit);
            if (common == UINT32_MAX) return;
            scratch.counts[id] = common;
            if (common < minimum_common) return;
            ++stats.accepted_candidates;
            match.consider(id, data.distance(common), threshold);
        });
    }
    return match;
}

} // namespace

std::vector<std::vector<int>> bindashGreedyCluster(
    const std::vector<SketchInfo>& sketches, double threshold, int threads,
    const rabbit_bindash::Prepared* prepared) {
    if (threads < 1) throw std::invalid_argument("BinDash Greedy threads must be positive");
    if (sketches.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::length_error("BinDash Greedy input exceeds cluster ID range");

    const double started = omp_get_wtime();
    // Production reuses rows populated during sketch-time posting assembly.
    // Standalone callers need only the current batch's decoded values, not a
    // second full N * bins cache. Matching-bin counts use the exact native
    // collision-corrected distance table on both paths.
    std::unique_ptr<rabbit_bindash::Data> owned_data;
    if (!prepared) owned_data.reset(new rabbit_bindash::Data(sketches, threads, false));
    const rabbit_bindash::Data& data = prepared ? prepared->data : *owned_data;
    if (data.size() != sketches.size())
        throw std::invalid_argument("Prepared BinDash Greedy input size differs");
    if (prepared) {
        for (size_t id = 0; id < sketches.size(); ++id) {
            if (sketches[id].binDash != &data.sketch(static_cast<uint32_t>(id)))
                throw std::invalid_argument("Prepared BinDash Greedy input order differs");
            if (sketches[id].kmerSize != data.k || sketches[id].isContainment)
                throw std::invalid_argument("Prepared BinDash Greedy input metadata differs");
        }
        if (prepared->index.postings() != data.size() * data.bins)
            throw std::invalid_argument("Prepared BinDash Greedy index is incomplete");
        if (data.size()) data.row(0); // Validate cached-row availability before OpenMP.
    }
    const uint32_t minimum_common = data.minimumCommon(threshold);
    if (data.size() == 0) return {};
    // At most 256 queries exist in a snapshot; extra workers would only add
    // scratch memory and synchronization without exposing more parallel work.
    const int workers = std::min({threads, static_cast<int>(data.size()), 256});
    const size_t batch_size = std::min<size_t>(256, static_cast<size_t>(workers) * 4);

    RepresentativeIndex index(prepared ? &prepared->index : nullptr);
    const auto numa = prepared && rabbit_numa::mode() != rabbit_numa::Mode::Off ? prepared->numa : nullptr;
    // Replicate the active representative view, not just its immutable key
    // directory. All copies receive the same ordered batch delta at barriers.
    std::vector<std::unique_ptr<RepresentativeIndex>> node_indexes;
    if (numa) {
        try {
            for (size_t n = 0; n < numa->nodes.size(); ++n)
                node_indexes.emplace_back(new RepresentativeIndex(numa->index[n].get(), true, numa->nodes[n].id));
        } catch (const std::exception& e) {
            node_indexes.clear();
            std::cerr << "BinDash Greedy NUMA active-view fallback: " << e.what() << '\n';
        }
    }
    RepresentativeIndex delta_index(prepared ? &prepared->index : nullptr, false);
    rabbit_bindash::Scratch delta_scratch(data.size());
    delta_scratch.touched.reserve(batch_size);
    std::vector<uint32_t> representatives;
    std::vector<int> representative_cluster(data.size(), -1);
    std::vector<std::vector<int>> clusters;
    std::vector<uint16_t> batch_values(prepared ? 0 : batch_size * data.bins);
    // Bounded batch cache, not N*bins storage. 64-bit slots also support
    // large sparse key directories without narrowing or changing semantics.
    std::vector<uint64_t> batch_slots(batch_size * data.bins);
    std::vector<std::exception_ptr> slot_errors(batch_size);
    std::vector<size_t> activation_keys(data.bins);
    size_t activation_base = 0;
    std::vector<size_t> node_activation_base(node_indexes.size());
    std::vector<size_t> node_activation_keys(node_indexes.size() * data.bins);
    std::vector<int> numa_workers(workers, -1);
    std::vector<BestMatch> best(batch_size);
    std::vector<QueryStats> stats(workers);
    std::vector<std::vector<ActivePosting>> worker_order(workers);
    for (auto& order : worker_order) order.reserve(data.bins);
    // First-touch after affinity binding, with exceptions handed back across
    // a barrier rather than escaping an OpenMP region.
    std::vector<std::unique_ptr<rabbit_bindash::Scratch>> worker_scratch(workers);
    std::vector<std::exception_ptr> init_errors(workers);
    uint64_t delta_queries = 0, delta_posting_visits = 0, delta_candidates = 0;
    uint64_t delta_threshold_candidates = 0;
    size_t frozen_representatives = 0;
    double phase_start = 0.0, query_seconds = 0.0, commit_seconds = 0.0, activation_seconds = 0.0;
    std::exception_ptr failure;

    std::cerr << "BinDash inverted Greedy: genomes=" << data.size()
              << " bins=" << data.bins << " threshold=" << threshold
              << " minimum_common=" << minimum_common << " threads=" << workers
              << " index_source=" << (prepared ? "sketch-time-active-view" : "standalone")
              << " prepared_keys=" << (prepared ? prepared->index.keys() : 0)
              << " snapshot_batch=" << batch_size << '\n';

    // One persistent parallel region, not one fork per input genome. A batch
    // freezes only the index, not Greedy semantics: before committing query q,
    // query a delta index containing every new representative from earlier in
    // this batch. Only positive-hit delta candidates need counting, except for
    // the distance-1 fallback. Thus each query sees the serial representative
    // set without scanning every new representative with a packed comparison.
#pragma omp parallel num_threads(workers)
    {
        const int worker = omp_get_thread_num();
        size_t node = 0;
        bool placement = false;
        try {
            if (numa) { node = rabbit_numa::workerNode(worker, omp_get_num_threads(), numa->nodes); placement = true; }
        } catch (...) {} // shared path if optional placement metadata fails
        rabbit_numa::Affinity pin(placement ? &numa->nodes[node] : nullptr);
        const auto& local_data = numa && pin.bound() ? *numa->data[node] : data;
        const auto* local_keys = numa && pin.bound() ? numa->index[node].get() :
            (prepared ? &prepared->index : nullptr);
        if (numa && pin.bound()) numa_workers[worker] = numa->nodes[node].id;
        try { worker_scratch[worker].reset(new rabbit_bindash::Scratch(data.size())); }
        catch (...) { init_errors[worker] = std::current_exception(); }
#pragma omp barrier
#pragma omp single
        {
            for (auto error : init_errors) if (error) { failure = error; break; }
        }
        std::vector<ActivePosting>& order = worker_order[worker];
        QueryStats& local = stats[worker];
        for (size_t begin = 0; begin < data.size(); begin += batch_size) {
            if (failure) break;
            rabbit_bindash::Scratch& scratch = *worker_scratch[worker];
            const size_t end = std::min(data.size(), begin + batch_size);
#pragma omp single
            {
                frozen_representatives = representatives.size();
                phase_start = omp_get_wtime();
                try {
                    // Reserve geometrically outside worker queries, making
                    // counting allocation-free even at the next batch boundary.
                    const size_t touched_bound = std::min(data.size(), frozen_representatives + batch_size);
                    for (auto& state : worker_scratch) {
                        if (!state) continue;
                        if (state->touched.capacity() < touched_bound) {
                            const size_t capacity = std::min(data.size(),
                                std::max(touched_bound, state->touched.capacity() * 2));
                            state->touched.clear();
                            state->touched.reserve(capacity);
                        }
                    }
                } catch (...) {
                    failure = std::current_exception();
                }
            }
            if (failure) break;
            const uint16_t* previous_values = nullptr;
            BestMatch previous_best;
#pragma omp for schedule(dynamic, 1)
            for (int64_t query = static_cast<int64_t>(begin); query < static_cast<int64_t>(end); ++query) {
                const size_t offset = static_cast<size_t>(query) - begin;
                const uint16_t* values;
                if (prepared) {
                    values = local_data.row(static_cast<uint32_t>(query));
                } else {
                    uint16_t* decoded = batch_values.data() + offset * data.bins;
                    data.decode(static_cast<uint32_t>(query), decoded);
                    values = decoded;
                }
                ++local.queries;
                uint64_t* slots = batch_slots.data() + offset * data.bins;
                slot_errors[offset] = nullptr;
                try {
                    for (uint32_t bin = 0; bin < data.bins; ++bin) {
                        const uint64_t slot = prepared ? local_keys->keyId(bin, values[bin]) :
                            (uint64_t(bin) << 16) | values[bin];
                        if (prepared && slot == rabbit_bindash::Index::missingKey)
                            throw std::invalid_argument("Prepared BinDash index lacks a query key");
                        slots[bin] = slot;
                    }
                } catch (...) { slot_errors[offset] = std::current_exception(); continue; }

                // Exact local query reuse only while the index is immutable.
                // Full decoded equality verifies it (no fingerprint collision
                // can affect correctness). New-batch representatives are still
                // checked separately below even for reused snapshot answers.
                if (previous_values &&
                    std::memcmp(values, previous_values, data.bins * sizeof(uint16_t)) == 0) {
                    best[offset] = previous_best;
                    ++local.reused;
                    continue;
                }

                BestMatch match;
                // At threshold 1, zero-match representatives also qualify.
                // Their native normalized distance is 1; seed the earliest
                // representative, then improve it with posting candidates.
                if (minimum_common == 0 && frozen_representatives != 0)
                    match.consider(representatives.front(), data.distance(0), threshold);
                const auto& local_index = pin.bound() && !node_indexes.empty() ? *node_indexes[node] : index;
                match = nearestSnapshot(local_index, local_data, static_cast<uint32_t>(query), slots,
                                        minimum_common, threshold, match, scratch, order, local);
                best[offset] = match;
                previous_values = values;
                previous_best = match;
            }
#pragma omp single
            {
                query_seconds += omp_get_wtime() - phase_start;
                phase_start = omp_get_wtime();
                try {
                    for (size_t i = 0; i < end - begin; ++i)
                        if (slot_errors[i]) std::rethrow_exception(slot_errors[i]);
                    delta_index.clearDelta();
                    for (size_t query = begin; query < end; ++query) {
                        BestMatch match = best[query - begin];
                        const uint64_t* slots = batch_slots.data() + (query - begin) * data.bins;
                        if (representatives.size() != frozen_representatives) {
                            if (minimum_common == 0)
                                match.consider(representatives[frozen_representatives], data.distance(0), threshold);
                            ++delta_queries;
                            delta_posting_visits += delta_index.count(slots, data.bins, delta_scratch);
                            delta_candidates += delta_scratch.touched.size();
                            for (uint32_t representative : delta_scratch.touched) {
                                const uint32_t common = delta_scratch.counts[representative];
                                if (common < minimum_common) continue;
                                ++delta_threshold_candidates;
                                match.consider(representative, data.distance(common), threshold);
                            }
                        }
                        if (match.representative < 0) {
                            representative_cluster[query] = static_cast<int>(clusters.size());
                            clusters.push_back({static_cast<int>(query)});
                            representatives.push_back(static_cast<uint32_t>(query));
                            delta_index.add(static_cast<uint32_t>(query), slots, data.bins);
                        } else {
                            clusters[representative_cluster[match.representative]].push_back(static_cast<int>(query));
                        }
                    }
                    if (prepared) {
                        activation_base = index.prepareActivation(
                            representatives.size() - frozen_representatives, data.bins);
                        try {
                            for (size_t n = 0; n < node_indexes.size(); ++n)
                                node_activation_base[n] = node_indexes[n]->prepareActivation(
                                    representatives.size() - frozen_representatives, data.bins);
                        } catch (const std::exception& e) {
                            // The authoritative shared view is still valid;
                            // never keep a partially updated replica in use.
                            node_indexes.clear();
                            std::cerr << "BinDash Greedy NUMA growth fallback: " << e.what() << '\n';
                        }
                    } else {
                        // Standalone sparse-map insertion stays serial; the
                        // production Prepared path below activates by bin.
                        for (size_t i = frozen_representatives; i < representatives.size(); ++i)
                            index.add(representatives[i], batch_slots.data() +
                                (representatives[i] - begin) * data.bins, data.bins);
                    }
                } catch (...) {
                    failure = std::current_exception();
                }
                commit_seconds += omp_get_wtime() - phase_start;
                phase_start = omp_get_wtime();
            }
            if (failure) break;
            if (prepared) {
#pragma omp for schedule(static)
                for (uint32_t bin = 0; bin < data.bins; ++bin)
                    activation_keys[bin] = index.activateBin(bin, representatives,
                        frozen_representatives, begin, batch_slots.data(), data.bins, activation_base);
#pragma omp for schedule(static)
                for (size_t task = 0; task < node_indexes.size() * data.bins; ++task) {
                    const size_t n = task / data.bins;
                    const uint32_t bin = task % data.bins;
                    node_activation_keys[task] = node_indexes[n]->activateBin(bin, representatives,
                        frozen_representatives, begin, batch_slots.data(), data.bins, node_activation_base[n]);
                }
#pragma omp single
                {
                    size_t keys = 0;
                    for (size_t count : activation_keys) keys += count;
                    index.activated(keys);
                    for (size_t n = 0; n < node_indexes.size(); ++n) {
                        size_t node_keys = 0;
                        for (uint32_t bin = 0; bin < data.bins; ++bin)
                            node_keys += node_activation_keys[n * data.bins + bin];
                        node_indexes[n]->activated(node_keys);
                    }
                    activation_seconds += omp_get_wtime() - phase_start;
                }
            }
        }
    }
    if (failure) std::rethrow_exception(failure);

    QueryStats totals;
    for (const auto& local : stats) {
        totals.queries += local.queries;
        totals.reused += local.reused;
        totals.postings += local.postings;
        totals.available_postings += local.available_postings;
        totals.candidates += local.candidates;
        totals.accepted_candidates += local.accepted_candidates;
        totals.bound_rejected += local.bound_rejected;
        totals.counted_queries += local.counted_queries;
        totals.prefix_queries += local.prefix_queries;
        totals.native_checks += local.native_checks;
        totals.prefix_stops += local.prefix_stops;
    }
    std::cerr << "BinDash inverted Greedy done: representatives=" << clusters.size()
              << " numa_bound_workers=" << std::count_if(numa_workers.begin(), numa_workers.end(), [](int n) { return n >= 0; })
              << " numa_active_copies=" << node_indexes.size()
              << " index_keys=" << index.keys() << " index_postings=" << index.postings()
              << " queries=" << totals.queries << " exact_query_reuse=" << totals.reused
              << " available_posting_visits=" << totals.available_postings
              << " posting_visits=" << totals.postings
              << " pruned_posting_visits=" << (totals.available_postings - totals.postings)
              << " touched_candidates=" << totals.candidates
              << " threshold_candidates=" << totals.accepted_candidates
              << " empty_bin_bound_rejected=" << totals.bound_rejected
              << " count_path_queries=" << totals.counted_queries
              << " rare_prefix_queries=" << totals.prefix_queries
              << " native_prefix_checks=" << totals.native_checks
              << " remaining_bin_bound_stops=" << totals.prefix_stops
              << " batch_delta_queries=" << delta_queries
              << " batch_delta_posting_visits=" << delta_posting_visits
              << " batch_delta_candidates=" << delta_candidates
              << " batch_delta_threshold_candidates=" << delta_threshold_candidates
              << " batch_simd_comparisons=0"
              << " query_seconds=" << query_seconds << " commit_seconds=" << commit_seconds
              << " activation_seconds=" << activation_seconds
              << " batch_key_cache_bytes=" << batch_slots.size() * sizeof(uint64_t)
              << " total_seconds=" << (omp_get_wtime() - started) << '\n';
    return clusters;
}
