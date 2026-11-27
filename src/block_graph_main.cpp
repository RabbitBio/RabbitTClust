#include "CLI11.hpp"
#include "block_graph.h"
#include <iostream>

int main(int argc, char **argv) {
    rabbitgraph::Options o;
    CLI::App app{"Experimental batch incremental homologous block graph (unit edit distance)"};
    std::string expand_graph, coalesce_graph;
    auto input = app.add_option("-i,--input", o.list,
                                "FASTA/FASTA.gz list; relative paths use cwd, then list directory");
    auto expand = app.add_option("--expand", expand_graph,
                                 "Expand paths from a completed native graph directory");
    input->excludes(expand);
    auto coalesce = app.add_option("--coalesce", coalesce_graph,
                                  "Losslessly merge universally adjacent blocks of a completed graph");
    coalesce->excludes(input)->excludes(expand);
    app.add_option("-o,--output", o.output, "New output directory; existing outputs are refused")
        ->required();
    app.add_option("--limit", o.limit, "First N nonempty list entries; 0 = all");
    app.add_option("--input-unit", o.input_unit,
                   "Batch unit: record (one FASTA sequence; default), file (legacy assembly)")
        ->check(CLI::IsMember({"record", "file"}))->capture_default_str();
    app.add_option("--batch", o.batch, "Input units per immutable snapshot batch");
    app.add_option("-t,--threads", o.threads, "Parallel workers");
    app.add_option("-k,--kmer", o.k, "Odd canonical k-mer size, 7..31");
    app.add_option("--anchor-scale", o.anchor_scale, "Expected bases per sampled anchor");
    app.add_option("--tile-scale", o.tile_scale, "Expected content-defined working tile length");
    app.add_option("--max-tile", o.max_tile, "Maximum working tile length");
    app.add_option("--min-match", o.min_match, "Minimum approximate matching interval length");
    app.add_flag("--min-span-tiles", o.min_span_tiles,
                 "Coarsen working cuts to min-match within known-DNA runs; max-tile must be >=2*min-match");
    app.add_flag("--representative-consensus,!--no-representative-consensus", o.representative_consensus,
                 "Match against substitution consensus of accepted members (default on; verified mode); keep stored coordinates")
        ->capture_default_str();
    app.add_flag("--postcommit-recheck,!--no-postcommit-recheck", o.postcommit_recheck,
                 "Optional single-pass recovery of proposal-covered private singleton roots after local commit (verified mode)");
    app.add_flag("--context-rescue,!--no-context-rescue", o.context_rescue,
                 "Optional tile-boundary rescue against historical real-member contexts (default off)");
    app.add_flag("--endpoint-search,!--no-endpoint-search", o.endpoint_search,
                 "Anchored endpoint search after maximal extension fails (default on; disabling also disables implicit evidence preservation)")
        ->capture_default_str();
    auto evidence = app.add_flag("--preserve-evidence,!--no-preserve-evidence", o.preserve_evidence,
                 "Keep original endpoint candidates and rescue opportunities until joint selection (default on; requires endpoint-search)")
        ->capture_default_str();
    app.add_option("--min-anchors", o.min_anchors, "Minimum collinear seed support");
    app.add_option("--max-postings", o.max_postings, "Position postings per seed; 0 = exhaustive");
    app.add_option("--candidates", o.candidates,
                   "Alignment candidates per tile/orientation search");
    app.add_option("--max-edits", o.max_edits, "Maximum unit edit distance per local interval");
    app.add_option("--identity", o.identity,
                   "Require 1-edit_distance/max(lengths) >= this threshold");
    bool no_verify = false, no_within = false, no_query_reuse = false;
    app.add_flag("--no-verify", no_verify,
                 "Disable occurrence and final path reconstruction checks");
    app.add_flag("--no-within-batch", no_within,
                 "Disable approximate batch-new matching (exact dedup stays on)");
    app.add_flag("--compact-paths", o.compact_paths,
                 "Keep lossless interval paths; defer occurrence/edge materialization");
    app.add_flag("--reference-search", o.reference_search,
                 "Use sort-all anchor retrieval for equivalence checks/ablation");
    app.add_flag("--no-query-reuse", no_query_reuse,
                 "Query every tile independently instead of sharing identical snapshot queries");
    app.add_flag("--trace-search", o.trace_search,
                 "Write original-coordinate stage diagnostics (small inputs, <=2 Mb)");
    app.add_option("--trace-contigs", o.trace_contigs,
                   "Trace selected original contig IDs in full context (comma-separated; <=32 Mb)")->delimiter(',');
    app.add_flag("--diagnose-search", o.diagnose_search,
                 "Diagnose capped alignment rejections without changing acceptance (<=2 Mb)");
    app.add_option("--snapshot-probe", o.snapshot_probe,
                   "Offline TSV shadow interventions on historical snapshots; never changes graph matches");
    app.add_option("--rescue-anchor-scale", o.rescue_anchor_scale,
                   "Dense anchors on uncovered gaps within Sketch candidates; 0 disables")
        ->capture_default_str();
    app.add_option("--rescue-postings", o.rescue_postings,
                   "Dense posting capacity: shared (legacy), target (per target), expanded (shared cap times targets)")
        ->check(CLI::IsMember({"shared", "target", "expanded"}))->capture_default_str();
    app.add_option("--terminal-window", o.terminal_window,
                   "Check/clip low-quality alignment flanks using this column window; 0 disables")
        ->capture_default_str();
    app.add_option("--terminal-identity", o.terminal_identity,
                   "Minimum local alignment-column identity for terminal windows (default 0.8)");
    app.add_option("--batch-matching", o.batch_matching,
                   "Within-batch matching: whole (legacy), local (root intervals), verified (project and re-align)")
        ->check(CLI::IsMember({"whole", "local", "verified"}))->capture_default_str();
    app.add_option("--sketch", o.sketch, "Candidate backend: none, bindash, kssd")
        ->check(CLI::IsMember({"none", "bindash", "kssd"}))->capture_default_str();
    app.add_option("--sketch-k", o.sketch_k,
                   "Sketch k-mer size (independent of position-anchor k; KSSD requires even k)");
    app.add_option("--sketch-bins", o.sketch_bins,
                   "BinDash bins, multiple of 64; fixed 16-bit signatures and seed 42")
        ->capture_default_str();
    app.add_option("--sketch-candidates", o.sketch_candidates,
                   "Sketch candidate blocks per query; 0 = all shared-feature candidates");
    app.add_option("--sketch-postings", o.sketch_postings,
                   "Posting cap per sketch feature; 0 = exhaustive");
    app.add_option("--kssd-drlevel", o.kssd_drlevel, "KSSD dimension reduction level");
    app.add_option("--kssd-subk", o.kssd_subk, "KSSD half-subcontext (>= drlevel+3)");
    app.add_flag("--sketch-empty-fallback", o.sketch_empty_fallback,
                 "Explicitly fall back to anchors when the sketch shortlist is empty");
    CLI11_PARSE(app, argc, argv);
    // Preserve the one-switch opt-out of endpoint search. An explicitly
    // requested incompatible evidence mode still fails normal validation.
    if (!o.endpoint_search && evidence->count() == 0) o.preserve_evidence = false;
    o.verify = !no_verify;
    o.within_batch = !no_within;
    o.query_reuse = !no_query_reuse;
    if (!o.trace_contigs.empty()) o.trace_search = true;
    try {
        if (!coalesce_graph.empty()) {
            if (no_verify)
                throw std::runtime_error("--coalesce requires reconstruction verification");
            rabbitgraph::coalesce(coalesce_graph, o.output, o.threads);
        } else if (!expand_graph.empty()) {
            if (o.compact_paths)
                throw std::runtime_error("--expand cannot use --compact-paths");
            rabbitgraph::expand(expand_graph, o.output, o.threads, o.verify);
        } else {
            if (o.list.empty())
                throw std::runtime_error("--input, --expand or --coalesce is required");
            rabbitgraph::build(o);
        }
    } catch (const std::exception &e) {
        std::cerr << "block-graph: " << e.what() << '\n';
        return 1;
    }
}
