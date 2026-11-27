#ifndef RABBIT_BINDASH_GREEDY_H
#define RABBIT_BINDASH_GREEDY_H

#include "SketchInfo.h"
#include <vector>

namespace rabbit_bindash { struct Prepared; }

// Exact nearest-representative Greedy in the supplied vector order. Cluster
// members are vector positions (not SketchInfo::id); equal distances select
// the smallest representative position, independently of the thread count.
std::vector<std::vector<int>> bindashGreedyCluster(
    const std::vector<SketchInfo>& sketches, double threshold, int threads,
    const rabbit_bindash::Prepared* prepared = nullptr);

#endif
