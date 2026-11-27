#include "block_graph.h"
#include <iostream>
#include <exception>
int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "Usage: block-graph-probe panel.fa requests.tsv new-output.tsv\n";
        return 2;
    }
    try {
        rabbitgraph::Options o;
        o.threads = 1; o.sketch = "bindash"; o.sketch_bins = 64;
        // Preserve the historical counterfactual probe profile independently
        // of the production builder's quality-default migration.
        o.batch_matching = "whole"; o.representative_consensus = false;
        o.rescue_anchor_scale = 0; o.terminal_window = 0;
        o.endpoint_search = false; o.preserve_evidence = false;
        rabbitgraph::probe(argv[1], argv[2], argv[3], o);
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n'; return 1;
    }
}
