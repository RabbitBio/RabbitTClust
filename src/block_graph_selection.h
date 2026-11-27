#ifndef RABBIT_BLOCK_GRAPH_SELECTION_H
#define RABBIT_BLOCK_GRAPH_SELECTION_H

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace rabbitgraph { namespace detail {
struct WeightedInterval {
    uint32_t begin, end;
    int64_t score;
};

// Maximum-weight disjoint interval set, not a first-hit-wins filter. Input order
// is the caller's deterministic tie order. Adjacent half-open intervals do not
// conflict. No endpoints or alignment columns are modified by selection.
inline std::vector<size_t> selectIntervals(const std::vector<WeightedInterval> &intervals) {
    std::vector<size_t> order(intervals.size());
    std::iota(order.begin(), order.end(), 0);
    for (const auto &i : intervals)
        if (i.begin >= i.end) throw std::invalid_argument("empty selection interval");
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return std::tie(intervals[a].end, intervals[a].begin, a) <
               std::tie(intervals[b].end, intervals[b].begin, b);
    });
    struct Value {
        int64_t score = 0, coverage = 0, negativeCount = 0;
        bool better(const Value &b) const {
            return std::tie(score, coverage, negativeCount) >
                   std::tie(b.score, b.coverage, b.negativeCount);
        }
    };
    std::vector<Value> best(order.size()+1);
    std::vector<size_t> predecessor(order.size());
    std::vector<bool> take(order.size(), false);
    for (size_t j=0;j<order.size();++j) {
        const auto &item=intervals[order[j]];
        auto end=std::upper_bound(order.begin(),order.begin()+j,item.begin,
            [&](uint32_t start,size_t i) {return start<intervals[i].end;});
        size_t p=size_t(end-order.begin());
        predecessor[j]=p;
        Value with=best[p];
        with.score+=item.score;
        with.coverage+=uint64_t(item.end)-item.begin;
        --with.negativeCount;
        take[j]=with.better(best[j]);
        best[j+1]=take[j] ? with : best[j];
    }
    std::vector<size_t> selected;
    for (size_t j=order.size();j;) {
        if (take[j-1]) {selected.push_back(order[j-1]);j=predecessor[j-1];}
        else --j;
    }
    std::reverse(selected.begin(),selected.end());
    return selected;
}
}} // namespace rabbitgraph::detail
#endif
