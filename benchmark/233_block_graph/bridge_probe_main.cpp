#include "block_graph.h"
#include "CLI11.hpp"
#include <iostream>
int main(int argc, char **argv) {
    rabbitgraph::Options o;
    CLI::App app{"Offline query-bridge projection and direct verification; never edits a graph"};
    std::string panel, requests, output;
    app.add_option("--panel",panel)->required();
    app.add_option("--requests",requests)->required();
    app.add_option("--output",output)->required();
    app.add_option("--k",o.k)->required();
    app.add_option("--min-match",o.min_match)->required();
    app.add_option("--max-edits",o.max_edits)->required();
    app.add_option("--identity",o.identity)->required();
    app.add_option("--terminal-window",o.terminal_window)->required();
    app.add_option("--terminal-identity",o.terminal_identity)->required();
    CLI11_PARSE(app,argc,argv);
    try { rabbitgraph::probeBridges(panel,requests,output,o); }
    catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
