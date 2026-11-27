#ifndef RABBIT_BLOCK_GRAPH_PROJECTION_H
#define RABBIT_BLOCK_GRAPH_PROJECTION_H
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbitgraph::detail {
// Only aligned bases (= and X) establish coordinate anchors. Indels contribute
// to offsets, but are never invented as transitive homology columns.
struct LinearSpan {
    uint32_t begin, end, mapped;
    int step;
    uint32_t at(uint32_t position) const {
        return uint32_t(int64_t(mapped) + int64_t(step) * (position - begin));
    }
};
template<class Runs>
std::vector<LinearSpan> alignmentSpans(uint32_t qb, uint32_t qe, uint32_t rb, uint32_t re,
                                     bool reverse, const Runs &runs, bool referenceDomain) {
    std::vector<LinearSpan> spans;
    if (qe < qb || re < rb) throw std::runtime_error("invalid projection interval");
    uint32_t q = 0, r = rb;
    for (auto run : runs) {
        if (!run.n || (run.op != '=' && run.op != 'X' && run.op != 'I' && run.op != 'D') ||
            (run.op != 'D' && run.n > qe - qb - q) ||
            (run.op != 'I' && run.n > re - r))
            throw std::runtime_error("invalid projection CIGAR");
        if (run.op == '=' || run.op == 'X') {
            if (referenceDomain)
                spans.push_back({r, r + run.n, reverse ? qe - q - 1 : qb + q, reverse ? -1 : 1});
            else if (reverse)
                spans.push_back({qe - q - run.n, qe - q, r + run.n - 1, -1});
            else
                spans.push_back({qb + q, qb + q + run.n, r, 1});
        }
        if (run.op != 'D') q += run.n;
        if (run.op != 'I') r += run.n;
    }
    if (q != qe - qb || r != re) throw std::runtime_error("projection consumption mismatch");
    if (!referenceDomain && reverse) std::reverse(spans.begin(), spans.end());
    return spans;
}
struct ProjectedInterval {
    uint32_t qb = 0, qe = 0, rb = 0, re = 0;
    bool ok = false;
};
struct SlicedAlignment {
    struct Run {uint32_t n;char op;};
    bool ok=false;
    uint32_t rb=0,re=0,distance=0;
    std::vector<Run> runs;
    std::string edits;
};
// Slice an existing verified alignment on its oriented query axis. This never
// realigns or invents a homology column; terminal D-only columns are discarded.
template<class Runs>
SlicedAlignment sliceAlignment(const Runs &runs,const std::string &edits,
                               uint32_t begin,uint32_t end) {
    if (begin>=end) throw std::invalid_argument("empty query alignment slice");
    SlicedAlignment result;
    uint32_t q=0,r=0,kept=0;size_t e=0;
    for (auto run:runs) {
        if (!run.n || (run.op!='=' && run.op!='X' && run.op!='I' && run.op!='D'))
            throw std::invalid_argument("invalid slice CIGAR");
        uint32_t lo=0,hi=0;
        if (run.op=='D') {if (begin<q && q<end) hi=run.n;}
        else {lo=std::min(run.n,begin>q ? begin-q : 0);hi=std::min(run.n,end>q ? end-q : 0);}
        if ((run.op=='X' || run.op=='I') && (e>edits.size() || run.n>edits.size()-e))
            throw std::invalid_argument("slice CIGAR exceeds edits");
        if (lo<hi) {
            if (result.runs.empty()) result.rb=r+(run.op=='I' ? 0 : lo);
            uint32_t n=hi-lo;
            if (!result.runs.empty() && result.runs.back().op==run.op)result.runs.back().n+=n;
            else result.runs.push_back({n,run.op});
            if (run.op=='X' || run.op=='I')result.edits.append(edits,e+lo,n);
            if (run.op!='=')result.distance+=n;
            if (run.op!='D')kept+=n;
            result.re=r+(run.op=='I' ? 0 : hi);
        }
        if (run.op!='D')q+=run.n;
        if (run.op!='I')r+=run.n;
        if (run.op=='X' || run.op=='I')e+=run.n;
    }
    if (q<end || kept!=end-begin || e!=edits.size())
        throw std::invalid_argument("query slice outside CIGAR");
    result.ok=result.rb<result.re;
    return result;
}
inline ProjectedInterval projectSpanOverlap(const std::vector<LinearSpan> &query,
                                            const std::vector<LinearSpan> &representative) {
    ProjectedInterval p;
    uint32_t minq = UINT32_MAX, minr = UINT32_MAX, maxq = 0, maxr = 0;
    size_t i = 0, j = 0;
    while (i < query.size() && j < representative.size()) {
        const auto &a = query[i]; const auto &b = representative[j];
        uint32_t lo = std::max(a.begin, b.begin), hi = std::min(a.end, b.end);
        if (lo < hi) {
            auto q0 = a.at(lo), q1 = a.at(hi - 1), r0 = b.at(lo), r1 = b.at(hi - 1);
            minq = std::min(minq, std::min(q0, q1)); maxq = std::max(maxq, std::max(q0, q1));
            minr = std::min(minr, std::min(r0, r1)); maxr = std::max(maxr, std::max(r0, r1));
            p.ok = true;
        }
        if (a.end <= b.end) ++i;
        else ++j;
    }
    if (p.ok) { p.qb = minq; p.qe = maxq + 1; p.rb = minr; p.re = maxr + 1; }
    return p;
}
// A short child is admissible only in the context of an already verified long
// match. Its new direct alignment must preserve EVERY shared parent column,
// not merely pass a short-string identity test in a repetitive region.
inline bool agreesWithProjection(const std::vector<LinearSpan> &query,
                                  const std::vector<LinearSpan> &representative,
                                  const std::vector<LinearSpan> &direct) {
    size_t i=0,j=0;
    bool found=false;
    while (i<query.size() && j<representative.size()) {
        const auto &a=query[i];const auto &b=representative[j];
        uint32_t lo=std::max(a.begin,b.begin),hi=std::min(a.end,b.end);
        if (lo<hi) {
            uint32_t q0=a.at(lo),q1=a.at(hi-1);
            uint32_t qb=std::min(q0,q1),qe=std::max(q0,q1)+1;
            auto it=std::lower_bound(direct.begin(),direct.end(),qb,
                [](const LinearSpan &s,uint32_t p) {return s.end<=p;});
            uint32_t pos=qb;
            while (pos<qe) {
                if (it==direct.end() || it->begin>pos) return false;
                uint32_t end=std::min(qe,it->end);
                auto expected=[&](uint32_t q) {
                    int64_t parent=int64_t(lo)+int64_t(a.step)*(int64_t(q)-q0);
                    return b.at(uint32_t(parent));
                };
                if (it->at(pos)!=expected(pos) || it->at(end-1)!=expected(end-1)) return false;
                pos=end;++it;
            }
            found=true;
        }
        if (a.end<=b.end) ++i;else ++j;
    }
    return found;
}
} // namespace rabbitgraph::detail
#endif
