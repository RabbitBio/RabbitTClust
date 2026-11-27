#ifndef RABBIT_BLOCK_GRAPH_TERMINAL_H
#define RABBIT_BLOCK_GRAPH_TERMINAL_H
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace rabbitgraph::detail {
struct TerminalBounds {
    bool ok = true, changed = false;
    uint32_t qb = 0, qe = 0, rb = 0, re = 0;
};
// Local identity uses alignment columns: X, I and D each cost one. A failing
// flank is clipped to a sufficiently long exact run with a passing local
// window. Interior alignment is not reinterpreted; the caller must re-align
// the clipped sequences and retain the ordinary length/edit acceptance rules.
template<class Runs>
TerminalBounds terminalBounds(const Runs &runs, uint32_t window, double identity, uint32_t anchor) {
    if (!std::isfinite(identity) || identity <= 0 || identity > 1 || !anchor)
        throw std::runtime_error("invalid terminal quality options");
    uint64_t columns = 0, q = 0, r = 0;
    for (auto run : runs) {
        if (!run.n || (run.op!='=' && run.op!='X' && run.op!='I' && run.op!='D'))
            throw std::runtime_error("invalid terminal CIGAR");
        columns += run.n; q += run.op!='D' ? run.n : 0; r += run.op!='I' ? run.n : 0;
    }
    if (columns > std::numeric_limits<uint32_t>::max() || !columns)
        throw std::runtime_error("invalid terminal alignment size");
    TerminalBounds result{true,false,0,uint32_t(q),0,uint32_t(r)};
    if (!window) return result;
    uint32_t n = uint32_t(columns), w = std::min(window,n), leftErrors = 0, rightErrors = 0, offset = 0;
    for (auto run : runs) {
        if (run.op!='=') {
            if (offset < w) leftErrors += std::min(run.n,w-offset);
            if (offset+run.n > n-w) rightErrors += offset+run.n-std::max(offset,n-w);
        }
        offset += run.n;
    }
    auto good = [&](uint32_t edits, uint32_t length) {
        return edits <= std::floor((1-identity)*length+1e-9);
    };
    bool leftBad = !good(leftErrors,w), rightBad = !good(rightErrors,w);
    if (!leftBad && !rightBad) return result;
    // Allocate per-column coordinates only for a failing terminal window.
    std::vector<uint32_t> edits(n+1), query(n+1), reference(n+1), starts, ends;
    offset=0;
    for (auto run : runs) {
        if (run.op=='=' && run.n>=anchor) { starts.push_back(offset); ends.push_back(offset+run.n); }
        for (uint32_t j=0;j<run.n;++j) {
            edits[offset+1]=edits[offset]+(run.op!='=');
            query[offset+1]=query[offset]+(run.op!='D');
            reference[offset+1]=reference[offset]+(run.op!='I'); ++offset;
        }
    }
    uint32_t lo=0,hi=n;
    if (leftBad) {
        lo=n;
        for (auto start:starts) {
            uint32_t end=std::min(n,start+std::min(window,n-start));
            if (good(edits[end]-edits[start],end-start)) {lo=start;break;}
        }
    }
    if (rightBad) {
        hi=0;
        for (auto it=ends.rbegin();it!=ends.rend();++it) {
            uint32_t start=*it-std::min(window,*it);
            if (good(edits[*it]-edits[start],*it-start)) {hi=*it;break;}
        }
    }
    if (lo>=hi) return {false,true,0,0,0,0};
    w=std::min(window,hi-lo);
    if (!good(edits[lo+w]-edits[lo],w) || !good(edits[hi]-edits[hi-w],w))
        return {false,true,0,0,0,0};
    return {true,true,query[lo],query[hi],reference[lo],reference[hi]};
}
} // namespace rabbitgraph::detail
#endif
