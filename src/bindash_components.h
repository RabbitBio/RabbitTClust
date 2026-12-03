#ifndef RABBIT_BINDASH_COMPONENTS_H
#define RABBIT_BINDASH_COMPONENTS_H

#include <cstdint>
#include <vector>

namespace rabbit_bindash {
struct Prepared;

struct ComponentStats {
    uint64_t unique = 0, posting_visits = 0, candidates = 0;
    uint64_t connected_skips = 0, comparisons = 0, verified_edges = 0, unions = 0;
    uint64_t counted_queries = 0, packed_groups = 0;
    uint64_t coarse_rejections = 0, accelerator_bytes = 0;
    uint32_t coarse_bits = 0;
    double duplicate_seconds = 0, search_seconds = 0, canonicalize_seconds = 0;
    double accelerator_seconds = 0;
    // Sum of per-worker wall intervals, NOT additive wall-clock phases.
    double lookup_worker_seconds = 0, order_worker_seconds = 0, scan_worker_seconds = 0;
    double verification_worker_seconds = 0; // populated only with profile=true
};

// Exact connected components of the complete BinDash graph with d <= cutoff.
// Not an MST: no weights/edges are retained. Already connected pairs may be
// skipped, and a distance test may stop as soon as its threshold is decided.
// IDs are canonicalized by first input member, independent of scheduling.
std::vector<uint32_t> connectedComponents(const Prepared& prepared, int threads,
    double cutoff, ComponentStats* stats = nullptr, bool profile = false, bool accelerate = true);
}
#endif
