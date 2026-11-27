// Actual KSSD record sketches, exact inverted-index intersections.
// Reuses the counting organization in src/MST.cpp and src/greedy.cpp:
// immutable postings + per-worker count/stamp/touched arrays (no per-query N clear).
// No threshold, size-ratio, top-k, or high-frequency pruning in this oracle.
// The exported matrix is deliberately capped at 512 input units: this is an
// order-quality ablation, not a claim of scalable dense-matrix MST construction.
#include "Sketch.h"
#include "kseq.h"
#include "phmap.h"
#include <zlib.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
KSEQ_INIT(gzFile, gzread)
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double>(b-a).count();
}
std::string quoted(const std::string &s) {
    const char hex[] = "0123456789abcdef";
    std::string out = "\"";
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') { out += '\\'; out += c; }
        else if (c < 32) { out += "\\u00"; out += hex[c >> 4]; out += hex[c & 15]; }
        else out += c;
    }
    return out + '"';
}
struct Unit {
    size_t file, record;
    std::string name;
    uint64_t bases = 0;
    std::vector<std::string> sequences;
};
constexpr auto VALID_BASE = [] {
    std::array<bool, 256> result{};
    for (char c : "ACGTRYSWKMBDHVN") if (c) result[static_cast<unsigned char>(c)] = true;
    return result;
}();

int main(int argc, char **argv) {
    try {
        if (argc < 3)
            throw std::runtime_error("usage: kssd-order-distances INPUT.list THREADS [--drlevel 2|3] [--input-unit record|file] [--verify]");
        bool verify = false;
        int drlevel = 3;
        std::string inputUnit = "record";
        for (int i = 3; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--verify") verify = true;
            else if (option == "--drlevel" && i + 1 < argc) drlevel = std::stoi(argv[++i]);
            else if (option == "--input-unit" && i + 1 < argc) inputUnit = argv[++i];
            else throw std::runtime_error("unknown/missing option: " + option);
        }
        if (drlevel != 2 && drlevel != 3) throw std::runtime_error("this ablation supports drlevel 2 or 3");
        if (inputUnit != "record" && inputUnit != "file") throw std::runtime_error("invalid input unit");
        const int threads = std::stoi(argv[2]);
        if (threads < 1 || threads > 1024) throw std::runtime_error("threads must be 1..1024");
        const auto start = Clock::now();
        std::ifstream list(argv[1]);
        if (!list) throw std::runtime_error("cannot open input list");
        std::vector<std::string> paths;
        std::string line;
        while (std::getline(list, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] != '#') {
                std::filesystem::path path = line;
                if (!std::filesystem::exists(path) && path.is_relative())
                    path = std::filesystem::path(argv[1]).parent_path() / path;
                paths.push_back(std::filesystem::absolute(path).string());
            }
        }
        if (paths.empty() || paths.size() > 512)
            throw std::runtime_error("bounded dense-matrix helper requires 1..512 files and <=512 input units");
        // Initialize the canonical shuffle once, before starting worker threads.
        auto params = std::make_shared<const Sketch::kssd_parameter_t>(10, 6, drlevel);
        const auto setup = Clock::now();
        std::vector<Unit> units;
        uint64_t inputBases = 0;
        for (size_t i=0; i<paths.size(); ++i) {
            gzFile file = gzopen(paths[i].c_str(), "rb");
            if (!file) throw std::runtime_error("cannot open " + paths[i]);
            gzbuffer(file, 1 << 20);
            kseq_t *seq = kseq_init(file);
            int status = -1;
            size_t records = 0;
            try {
                if (inputUnit == "file") units.push_back({i, 0, paths[i], 0, {}});
                while ((status = kseq_read(seq)) >= 0) {
                    if (inputUnit == "record") units.push_back({i, records, seq->name.s, 0, {}});
                    if (units.size() > 512) throw std::runtime_error("dense matrix capped at 512 input units");
                    if (!seq->seq.l) throw std::runtime_error("empty FASTA record: " + paths[i]);
                    if (seq->seq.l > INT32_MAX) throw std::runtime_error("KSSD record exceeds signed 32-bit length");
                    inputBases += seq->seq.l;
                    if (inputBases > 3000000000ULL) throw std::runtime_error("helper input exceeds 3 Gbp memory guard");
                    std::string sequence(seq->seq.s, seq->seq.l);
                    for (auto &c : sequence) {
                        if (c >= 'a' && c <= 'z') c -= 'a'-'A';
                        if (!VALID_BASE[static_cast<unsigned char>(c)])
                            throw std::runtime_error("non-IUPAC base in " + paths[i]);
                    }
                    units.back().bases += sequence.size();
                    units.back().sequences.push_back(std::move(sequence));
                    ++records;
                }
                int gzstatus = Z_OK;
                gzerror(file, &gzstatus);
                if (status < -1 || !records ||
                    (gzstatus != Z_OK && gzstatus != Z_STREAM_END))
                    throw std::runtime_error("empty or malformed FASTA: " + paths[i]);
            } catch (...) { kseq_destroy(seq); gzclose(file); throw; }
            kseq_destroy(seq);
            if (gzclose(file) != Z_OK) throw std::runtime_error("input close failed: " + paths[i]);
        }
        const auto loaded = Clock::now();
        std::vector<Sketch::Kssd> sketches;
        sketches.reserve(units.size());
        for (size_t i=0; i<units.size(); ++i) sketches.emplace_back(params, 42);
        std::vector<std::string> errors(units.size());
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t i=0; i<units.size(); ++i) {
            try {
                for (const auto &sequence : units[i].sequences) sketches[i].update(sequence.c_str());
                sketches[i].finalize();
                std::vector<std::string>{}.swap(units[i].sequences);
            } catch (const std::exception &e) { errors[i] = e.what(); }
        }
        for (const auto &error : errors) if (!error.empty()) throw std::runtime_error(error);
        const auto sketched = Clock::now();
        phmap::flat_hash_map<uint32_t, std::vector<uint32_t>> mutable_index;
        uint64_t total_records = 0, empty_sketches = 0;
        for (size_t i=0; i<sketches.size(); ++i) {
            const auto &hashes = sketches[i].getHashes();
            if (!std::is_sorted(hashes.begin(), hashes.end()) ||
                std::adjacent_find(hashes.begin(), hashes.end()) != hashes.end())
                throw std::runtime_error("KSSD hashes must be sorted and unique");
            for (uint32_t hash : hashes) mutable_index[hash].push_back(i);
            total_records += hashes.size();
            empty_sketches += hashes.empty();
        }
        const auto &index = mutable_index;
        const auto indexed = Clock::now();
        const size_t n = sketches.size();
        std::vector<std::vector<double>> distances(n, std::vector<double>(n, 1.));
        uint64_t visits = 0, pairs = 0;
        #pragma omp parallel num_threads(threads) reduction(+:visits,pairs)
        {
            std::vector<uint32_t> count(n), stamp(n), touched;
            uint32_t epoch = 0;
            #pragma omp for schedule(dynamic)
            for (size_t i=0; i<n; ++i) {
                ++epoch; // n<=512, so the worker epoch cannot overflow.
                touched.clear();
                distances[i][i] = 0.;
                for (uint32_t hash : sketches[i].getHashes()) {
                    const auto &postings = index.at(hash);
                    // Posting IDs are appended in sorted order. Only one triangle
                    // needs counting; write each mirrored matrix pair once.
                    for (uint32_t j : postings) {
                        if (j >= i) break;
                        ++visits;
                        if (stamp[j] != epoch) {
                            stamp[j] = epoch;
                            count[j] = 1;
                            touched.push_back(j);
                        } else ++count[j];
                    }
                }
                for (uint32_t j : touched) {
                    const uint64_t denom = sketches[i].getHashes().size() +
                                           sketches[j].getHashes().size() - count[j];
                    distances[i][j] = distances[j][i] = 1. - double(count[j])/double(denom);
                    ++pairs;
                }
            }
        }
        const auto compared = Clock::now();
        if (verify) {
            // Independent sorted-list intersection inside the library, only in
            // tests/offline checks. Production timing does not include this.
            for (size_t i=0; i<n; ++i) for (size_t j=0; j<n; ++j)
                if (i != j && std::abs(distances[i][j] - (1. - sketches[i].jaccard(&sketches[j]))) > 1e-14)
                    throw std::runtime_error("inverted intersection disagrees with KSSD jaccard");
        }
        std::cout << std::setprecision(17)
          << "{\"backend\":\"RabbitSketch::Kssd\",\"k\":20,\"half_subk\":6,\"drlevel\":" << drlevel << ','
          << "\"seed\":42,\"shuffle_seed\":348842630,\"admission_probability\":" << std::ldexp(1., -4*drlevel) << ','
          << "\"input_unit\":" << quoted(inputUnit) << ",\"input_files\":" << paths.size()
          << ",\"input_bases\":" << inputBases << ','
          << "\"tuple_bytes\":4,\"empty_pair_rule\":\"off-diagonal 1, diagonal 0; not homology evidence\","
          << "\"empty_sketches\":" << empty_sketches
          << ",\"shuffle_fingerprint\":\"" << params->shuffle_fingerprint << "\","
          << "\"distance\":\"1-Jaccard of actual KSSD features\",\"counting\":\"inverted stamp/touched\","
          << "\"setup_seconds\":" << seconds(start,setup)
          << ",\"read_seconds\":" << seconds(setup,loaded)
          << ",\"sketch_seconds\":" << seconds(loaded,sketched)
          << ",\"index_seconds\":" << seconds(sketched,indexed)
          << ",\"distance_seconds\":" << seconds(indexed,compared)
          << ",\"verification_seconds\":" << seconds(compared,Clock::now())
          << ",\"verified_pairwise\":" << (verify ? "true" : "false")
          << ",\"posting_keys\":" << index.size()
          << ",\"posting_records\":" << total_records
          << ",\"posting_visits\":" << visits
          << ",\"nonzero_pairs\":" << pairs
          << ",\"sketch_sizes\":[";
        for (size_t i=0; i<n; ++i) {
            if (i) std::cout << ',';
            std::cout << sketches[i].getHashes().size();
        }
        std::cout << "],\"units\":[";
        for (size_t i=0; i<n; ++i) {
            if (i) std::cout << ',';
            std::cout << "{\"source_file\":" << units[i].file << ",\"source_record\":" << units[i].record
                      << ",\"name\":" << quoted(units[i].name) << ",\"bases\":" << units[i].bases << '}';
        }
        std::cout << "],\"distances\":[";
        for (size_t i=0; i<n; ++i) {
            if (i) std::cout << ',';
            std::cout << '[';
            for (size_t j=0; j<n; ++j) {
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
