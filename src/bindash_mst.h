#ifndef RABBITTCLUST_BINDASH_MST_H
#define RABBITTCLUST_BINDASH_MST_H

#include "MSTTypes.h"
#include "SketchInfo.h"

#include <vector>

namespace rabbit_bindash { struct Prepared; }

// Exact MST of the complete graph under sketchDistance(..., SKETCH_BINDASH).
// Bin/value posting lists only accelerate candidate discovery; they do not
// change distances. An optional max_distance constructs the exact minimum
// spanning forest of edges <= max_distance; the default preserves full MSTs.
std::vector<EdgeInfo> compute_bindash_mst(
    const std::vector<SketchInfo>& sketches, int threads,
    const rabbit_bindash::Prepared* prepared = nullptr, double max_distance = 1.0);

#endif
