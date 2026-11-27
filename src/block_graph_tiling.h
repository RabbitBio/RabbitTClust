#ifndef RABBIT_BLOCK_GRAPH_TILING_H
#define RABBIT_BLOCK_GRAPH_TILING_H
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace rabbitgraph::detail {
// Coarsen content-defined cut proposals within ONE homogeneous sequence run.
// Minimum length comes from the existing acceptance rule, not a tuned threshold.
// Runs shorter than minimum remain intact; callers never join across IUPAC gaps.
inline std::vector<uint32_t> minSpanPartition(std::vector<uint32_t> cuts,
        uint32_t minimum, uint32_t maximum, bool reverse) {
    if (cuts.size()<2 || cuts.front()!=0 || !minimum || uint64_t(maximum)<2ULL*minimum ||
        !std::is_sorted(cuts.begin(),cuts.end()) ||
        std::adjacent_find(cuts.begin(),cuts.end())!=cuts.end())
        throw std::runtime_error("invalid minimum-span partition");
    uint32_t length=cuts.back();
    if (reverse) {
        for (auto &p:cuts)p=length-p;
        std::reverse(cuts.begin(),cuts.end());
    }
    std::vector<uint32_t> retained{0};
    for (size_t i=1;i+1<cuts.size();++i)
        if (cuts[i]-retained.back()>=minimum && length-cuts[i]>=minimum)
            retained.push_back(cuts[i]);
    retained.push_back(length);
    std::vector<uint32_t> result{0};
    for (size_t i=1;i<retained.size();++i) {
        uint32_t begin=retained[i-1],span=retained[i]-begin;
        uint32_t parts=uint32_t((uint64_t(span)+maximum-1)/maximum);
        for (uint32_t j=1;j<=parts;++j)
            result.push_back(begin+uint32_t(uint64_t(j)*span/parts));
    }
    if (reverse) {
        for (auto &p:result)p=length-p;
        std::reverse(result.begin(),result.end());
    }
    return result;
}
} // namespace rabbitgraph::detail
#endif
