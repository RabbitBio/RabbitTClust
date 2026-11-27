#ifndef RABBIT_BLOCK_GRAPH_H
#define RABBIT_BLOCK_GRAPH_H
#include <cstdint>
#include <string>
#include <vector>

namespace rabbitgraph {
struct Options {
    std::string list, output;
    // One FASTA record per input unit; file mode reproduces legacy assembly batches.
    std::string input_unit = "record";
    uint32_t limit = 0, batch = 32, threads = 8;
    uint32_t k = 19, anchor_scale = 64, tile_scale = 1024, max_tile = 4096;
    uint32_t min_match = 128, min_anchors = 3, max_postings = 64, candidates = 8;
    bool min_span_tiles = false; // Optional min-match-aware working partition; no relaxed acceptance.
    bool representative_consensus = true; // Substitution consensus; stored coordinates unchanged.
    bool postcommit_recheck = false; // One bounded recovery pass on proposal-covered private singletons.
    bool context_rescue = false; // Historical observed-member contexts; no graph-branch concatenation.
    bool endpoint_search = true; // Bounded anchored endpoint proposals after maximal extension fails.
    bool preserve_evidence = true; // Keep pre-extension candidates/gaps; select after collection.
    uint32_t max_edits = 128;
    double identity = .95;
    bool verify = true, within_batch = true, compact_paths = false;
    bool reference_search = false;
    bool query_reuse = true;
    bool trace_search = false;
    // Optional original contig IDs; preserves full construction context while
    // restricting expensive event traces to selected real sequences (<=32 Mb).
    std::vector<uint64_t> trace_contigs;
    bool diagnose_search = false;
    // Offline shadow requests; evaluated against the live immutable snapshot.
    // Never alter production matches, representatives, indexes or paths.
    std::string snapshot_probe;
    uint32_t rescue_anchor_scale = 8; // Dense search on uncovered gaps only; 0 disables.
    std::string rescue_postings = "shared"; // Dense-only capacity: shared, target, expanded.
    uint32_t terminal_window = 64; // Shared local flank guard; 0 disables.
    double terminal_identity = .8;
    std::string batch_matching = "verified";
    // Actual RabbitSketch candidate backend; anchors still locate hits.
    std::string sketch = "bindash";
    // 64 bins x 16 bits = 128 bytes packed signature (index overhead excluded).
    uint32_t sketch_k = 20, sketch_bins = 64, sketch_candidates = 16;
    uint32_t sketch_postings = 256, kssd_drlevel = 1, kssd_subk = 4;
    bool sketch_empty_fallback = false;
};
struct Alignment {
    bool ok = false;
    uint32_t distance = 0;
    std::string cigar, edits;
};
// Global unit edit-distance alignment, exact within the supplied edit budget.
// '=' consumes both, X both plus an edit base, I query plus an edit base, D reference.
Alignment align(const std::string &reference, const std::string &query, uint32_t budget);
std::string reconstruct(const std::string &reference, const std::string &cigar,
                        const std::string &edits);
std::string reverseComplement(const std::string &sequence);
void build(const Options &options);
// Offline counterfactual search only. Never updates a graph or consumes truth
// during normal construction. Requests specify explicit query/reference ranges.
void probe(const std::string &panel, const std::string &requests,
           const std::string &output, Options options);
// Offline only: project two verified Q->representative CIGARs through Q,
// then directly verify representative A against B using production acceptance.
// Never loads comparison truth, changes graph state, or performs transitive union.
void probeBridges(const std::string &panel, const std::string &requests,
                  const std::string &output, const Options &options);
// Direct, bounded offline interval controls. No candidate search or graph writes.
void probeIntervals(const std::string &panel, const std::string &requests,
                    const std::string &output, const Options &options);
// Materialize the exact occurrence/edge streams from a completed native graph.
// Copies its block/path metadata; original FASTA files are not needed.
void expand(const std::string &graph, const std::string &output, uint32_t threads,
            bool verify = true);
// Append columns along universally adjacent oriented blocks; no new homology.
void coalesce(const std::string &graph, const std::string &output, uint32_t threads);
} // namespace rabbitgraph
#endif
