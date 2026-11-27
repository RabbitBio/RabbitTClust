#ifndef RABBIT_BLOCK_GRAPH_CONSENSUS_H
#define RABBIT_BLOCK_GRAPH_CONSENSUS_H
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbitgraph::detail {
// Substitution-only matching profile: coordinates and stored reference never
// change. Uncovered columns retain the stored base, as do ties involving it;
// other ties use A/C/G/T order. Exact full
// copies need only a counter; dense counts are allocated on the first variant
// or partial observation. No insertion is promoted to a homology column.
struct ColumnConsensus {
    std::vector<std::array<uint32_t,4>> counts;
    std::string sequence;
    uint32_t exactCopies=0;
    uint64_t changed=0,revision=0;
    static uint32_t code(char c) {
        switch(c) {case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;}
        throw std::invalid_argument("ambiguous consensus observation");
    }
    bool empty() const {return counts.empty() && exactCopies==0;}
    void exactCopy() {
        if (!counts.empty())throw std::logic_error("exact-copy shortcut on dense consensus");
        if (exactCopies==UINT32_MAX)throw std::overflow_error("consensus observation overflow");
        ++exactCopies;
    }
    template<class Runs>
    void observe(const std::string &stored,uint32_t begin,const std::string &query,const Runs &runs) {
        if (begin>stored.size())throw std::invalid_argument("consensus offset outside reference");
        if (!counts.empty() && counts.size()!=stored.size())
            throw std::invalid_argument("consensus reference length changed");
        if (counts.empty() && begin==0 && query==stored) {
            size_t n=0;bool equal=true;
            for (auto run:runs) {equal&=run.op=='=';n+=run.n;}
            if (equal && n==stored.size()) {exactCopy();return;}
        }
        if (counts.empty()) {
            counts.resize(stored.size());sequence=stored;
            for (size_t i=0;i<stored.size();++i)counts[i][code(stored[i])]=exactCopies;
        }
        uint32_t q=0,r=begin;
        for (auto run:runs) {
            if (!run.n || (run.op!='=' && run.op!='X' && run.op!='I' && run.op!='D') ||
                (run.op!='D' && run.n>query.size()-q) || (run.op!='I' && run.n>stored.size()-r))
                throw std::invalid_argument("invalid consensus observation CIGAR");
            if (run.op=='=' || run.op=='X')for (uint32_t j=0;j<run.n;++j) {
                uint32_t pos=r+j,base=code(query[q+j]);
                auto &c=counts[pos];
                if (c[base]==UINT32_MAX)throw std::overflow_error("consensus depth overflow");
                ++c[base];
                // Re-evaluate four alleles so order cannot affect tied votes.
                uint32_t winner=code(stored[pos]);
                for (uint32_t b=0;b<4;++b)if (c[b]>c[winner])winner=b;
                changed-=sequence[pos]!=stored[pos];
                revision+=sequence[pos]!="ACGT"[winner];
                sequence[pos]="ACGT"[winner];
                changed+=sequence[pos]!=stored[pos];
            }
            if (run.op!='D')q+=run.n;
            if (run.op!='I')r+=run.n;
        }
        if (q!=query.size())throw std::invalid_argument("consensus query not consumed");
    }
    const std::string &matching(const std::string &stored) const {return changed ? sequence : stored;}
    uint64_t bytes() const {return counts.capacity()*sizeof(counts[0])+(sequence.empty() ? 0 : sequence.capacity());}
};
} // namespace rabbitgraph::detail
#endif
