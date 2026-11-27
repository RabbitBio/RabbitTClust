// Exact all-pairs distances of actual RabbitSketch BinDash signatures.
// Deliberately capped: this is a small-fixture experimental oracle, not the
// repository's scalable inverted-index MST implementation.
#include "BinDash.h"
#include "kseq.h"
#include <zlib.h>
#include <omp.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
KSEQ_INIT(gzFile, gzread)

int main(int argc, char **argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: order-distances INPUT.list THREADS");
        const int threads = std::stoi(argv[2]);
        if (threads < 1) throw std::runtime_error("positive thread count required");
        std::ifstream list(argv[1]);
        if (!list) throw std::runtime_error("cannot open input list");
        std::vector<std::string> paths;
        std::string line;
        while (std::getline(list, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] != '#') paths.push_back(line);
        }
        if (paths.empty() || paths.size() > 512)
            throw std::runtime_error("small-fixture helper requires 1..512 assemblies");
        std::vector<Sketch::BinDash> sketches(paths.size(), Sketch::BinDash(1, 20, 16, 42));
        std::vector<std::string> errors(paths.size());
        const auto start = std::chrono::steady_clock::now();
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t i = 0; i < paths.size(); ++i) {
            gzFile file = gzopen(paths[i].c_str(), "rb");
            if (!file) { errors[i] = "cannot open " + paths[i]; continue; }
            kseq_t *seq = kseq_init(file);
            int status;
            size_t records = 0;
            while ((status = kseq_read(seq)) >= 0) {
                // Separate updates do NOT create k-mers across contig boundaries.
                sketches[i].update(seq->seq.s, seq->seq.l);
                ++records;
            }
            int gzstatus = Z_OK;
            gzerror(file, &gzstatus);
            if (status < -1 || !records || !sketches[i].getRawNonempty() ||
                (gzstatus != Z_OK && gzstatus != Z_STREAM_END))
                errors[i] = "empty, malformed, or unsketchable FASTA: " + paths[i];
            kseq_destroy(seq);
            gzclose(file);
            sketches[i].finalize();
        }
        for (const auto &error : errors) if (!error.empty()) throw std::runtime_error(error);
        const auto ready = std::chrono::steady_clock::now();
        std::vector<std::vector<double>> distances(paths.size(), std::vector<double>(paths.size()));
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t i = 0; i < paths.size(); ++i)
            for (size_t j = i + 1; j < paths.size(); ++j)
                // distance() currently returns a Mash-style log distance despite
                // the header's historical 1-J description. Use jaccard explicitly
                // to keep zero-overlap inputs finite and match this experiment.
                distances[i][j] = distances[j][i] = 1.0 - sketches[i].jaccard(sketches[j]);
        const auto done = std::chrono::steady_clock::now();
        std::cout << std::setprecision(17)
                  << "{\"backend\":\"RabbitSketch::BinDash\",\"k\":20,\"bins\":64,"
                  << "\"bbits\":16,\"seed\":42,\"distance\":\"1-jaccard (library correction)\","
                  << "\"sketch_seconds\":" << std::chrono::duration<double>(ready-start).count()
                  << ",\"distance_seconds\":" << std::chrono::duration<double>(done-ready).count()
                  << ",\"distances\":[";
        for (size_t i = 0; i < paths.size(); ++i) {
            if (i) std::cout << ',';
            std::cout << '[';
            for (size_t j = 0; j < paths.size(); ++j) {
                if (j) std::cout << ',';
                std::cout << distances[i][j];
            }
            std::cout << ']';
        }
        std::cout << "]}\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
