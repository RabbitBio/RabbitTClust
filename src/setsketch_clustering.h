#ifndef RABBITTCLUST_SETSKETCH_CLUSTERING_H
#define RABBITTCLUST_SETSKETCH_CLUSTERING_H

#include "MSTTypes.h"
#include "SketchInfo.h"
#include <cstdint>
#include <memory>
#include <vector>

namespace rabbit_setsketch {

// Immutable native-SetSketch metadata and construction-time register CSR.
// The implementation retains all register values, including zero/saturation.
struct Prepared {
    struct Impl;
    std::unique_ptr<Impl> impl;
    Prepared();
    ~Prepared();
    Prepared(const Prepared&) = delete;
    Prepared& operator=(const Prepared&) = delete;
};

class Builder {
public:
    Builder(int np, int threads);
    ~Builder();
    Builder(const Builder&) = delete;
    Builder& operator=(const Builder&) = delete;
    void append(const Sketch::SetSketch& sketch, uint32_t original_id);
    // After append workers join, remap SketchInfo::id to final vector indices.
    // CSR/cache come from emitted postings, not a second core-scanning pass.
    std::unique_ptr<Prepared> finish(const std::vector<SketchInfo>& finalsorted,
                                     int threads);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace rabbit_setsketch

// Exact native joint-MLE Mash-distance MST and ordered nearest-representative
// Greedy. Index misses are never silently treated as nonhomologous/distance 1.
std::vector<EdgeInfo> compute_setsketch_mst(
    const std::vector<SketchInfo>& sketches, int threads,
    const rabbit_setsketch::Prepared* prepared = nullptr, double max_distance = 1.0);
std::vector<std::vector<int>> setsketchGreedyCluster(
    const std::vector<SketchInfo>& sketches, double threshold, int threads,
    const rabbit_setsketch::Prepared* prepared = nullptr);

#endif
