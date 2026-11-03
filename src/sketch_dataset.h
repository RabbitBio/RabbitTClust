#ifndef RABBITTCLUST_SKETCH_DATASET_H
#define RABBITTCLUST_SKETCH_DATASET_H

#include "containment_scc.h"
#include <cstdint>
#include <string>
#include <vector>

namespace rabbittclust {
struct FracNode {
    uint32_t id = 0;
    std::string file_name;
    std::string sequence_name;
    std::string comment;
    uint64_t length = 0;
    std::vector<uint64_t> hashes;
};

struct SketchDataset {
    std::vector<FracNode> nodes;
    int kmer_size = 20;
    uint32_t scaled = 10000;
    uint64_t seed = 42;
    bool by_file = true;
};

// Shares the exact native FracMinHash construction and RTCFMH01 cache format.
bool prepareSketchDataset(const ContainmentSccOptions& options,
                          SketchDataset& data, std::string& error);
}
#endif
