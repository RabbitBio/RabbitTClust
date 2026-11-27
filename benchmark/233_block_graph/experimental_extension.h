#ifndef RABBIT_BLOCK_GRAPH_EXTENSION_H
#define RABBIT_BLOCK_GRAPH_EXTENSION_H
#include "block_graph.h"
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace rabbitgraph::detail {
struct ExtensionInterval {
    uint32_t qb, qe, rb, re;
    Alignment alignment;
};

// Optional bounded retry after joint end-to-end extension has failed. Search
// each flank independently from the same already-verified core, then verify
// their combination. The callback must directly align each proposed interval
// with the normal edit budget AND terminal guard; no homology is inferred by
// concatenation. Equal coordinate increments intentionally retain the core
// diagonal; this is not a general gapped extension optimizer.
//
// Midpoint retries bound the number of full alignments to O(log flank length).
// Acceptance need not be monotone in length, so the result is a verified
// heuristic improvement, NOT a promise of the longest possible extension.
template<class Verify>
ExtensionInterval extendLocalFlanks(const ExtensionInterval &core,
                                   uint32_t queryLength, uint32_t referenceLength,
                                   Verify verify) {
    if (!core.alignment.ok || core.qb>=core.qe || core.rb>=core.re ||
        core.qe>queryLength || core.re>referenceLength)
        throw std::invalid_argument("invalid verified extension core");
    auto span = [](const ExtensionInterval &x) {
        return std::min(x.qe-x.qb, x.re-x.rb);
    };
    auto better = [&](const ExtensionInterval &a, const ExtensionInterval &b) {
        if (span(a) != span(b)) return span(a) > span(b);
        return a.alignment.distance < b.alignment.distance;
    };
    auto flank = [&](bool left) {
        auto best = core;
        uint32_t available = left ? std::min(core.qb,core.rb)
            : std::min(queryLength-core.qe,referenceLength-core.re);
        if (!available) return best;
        auto attempt = [&](uint32_t length) {
            auto proposed = core;
            if (left) { proposed.qb -= length; proposed.rb -= length; }
            else { proposed.qe += length; proposed.re += length; }
            if (!verify(proposed)) return false;
            if (better(proposed,best)) best = std::move(proposed);
            return true;
        };
        if (attempt(available)) return best;
        uint32_t lo=0,hi=available-1;
        while (lo<hi) {
            uint32_t mid=lo+(hi-lo+1)/2;
            if (attempt(mid)) lo=mid;
            else hi=mid-1;
        }
        return best;
    };
    auto left=flank(true),right=flank(false);
    auto best=better(left,right) ? left : right;
    if (left.qb<core.qb && right.qe>core.qe) {
        ExtensionInterval combined{left.qb,right.qe,left.rb,right.re,{}};
        if (verify(combined) && better(combined,best)) best=std::move(combined);
    }
    return best;
}
} // namespace rabbitgraph::detail
#endif
