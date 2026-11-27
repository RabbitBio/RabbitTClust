// Query-local evidence only; neither representatives nor stored graph format
// change. Stable coverage is what the pre-endpoint search would have accepted.
struct SearchEvidence { std::vector<Match> stable; };

std::vector<Match> deduplicateMatches(std::vector<Match> matches) {
    auto key=[](const Match &m) {
        return std::tie(m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar,m.alignment.edits);
    };
    std::sort(matches.begin(),matches.end(),[&](const Match &a,const Match &b) {return key(a)<key(b);});
    size_t kept=0;
    for (size_t i=0;i<matches.size();++i) {
        if (kept && key(matches[kept-1])==key(matches[i]))
            matches[kept-1].rescued=matches[kept-1].rescued || matches[i].rescued;
        else {
            if (kept!=i)matches[kept]=std::move(matches[i]);
            ++kept;
        }
    }
    matches.resize(kept);return matches;
}

std::vector<std::pair<uint32_t,uint32_t>> evidenceGaps(uint32_t length,
        const std::vector<Match> &coverage,uint32_t minimum) {
    std::vector<std::pair<uint32_t,uint32_t>> spans,gaps;
    for (const auto &m:coverage) {
        check(m.qb<=m.qe && m.qe<=length,"invalid stable evidence coverage");
        spans.push_back({m.qb,m.qe});
    }
    std::sort(spans.begin(),spans.end());uint32_t end=0;
    for (auto span:spans) {
        if (span.first>end && span.first-end>=minimum)gaps.push_back({end,span.first});
        end=std::max(end,span.second);
    }
    if (length>end && length-end>=minimum)gaps.push_back({end,length});
    return gaps;
}
