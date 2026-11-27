#include "block_graph.h"
#include "block_graph_consensus.h"
#include "block_graph_index.h"
#include "block_graph_projection.h"
#include "block_graph_selection.h"
#include "block_graph_terminal.h"
#include "../benchmark/233_block_graph/experimental_extension.h"
#include "block_graph_sketch.h"
#include "BinDash.h"
#include "Sketch.h"
#include "phmap.h"
#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_map>
using namespace rabbitgraph;
namespace {
void require(bool p, const char *s) {
    if (!p)
        throw std::runtime_error(s);
}
unsigned oracle(const std::string &a, const std::string &b) {
    std::vector<unsigned> row(b.size() + 1);
    std::iota(row.begin(), row.end(), 0);
    for (unsigned i = 1; i <= a.size(); ++i) {
        unsigned diagonal = row[0];
        row[0] = i;
        for (unsigned j = 1; j <= b.size(); ++j) {
            unsigned previous = row[j];
            row[j] = std::min({row[j] + 1, row[j - 1] + 1, diagonal + (a[i - 1] != b[j - 1])});
            diagonal = previous;
        }
    }
    return row.back();
}
} // namespace
int main() {
    try {
        std::mt19937 rng(51237);
        {
            detail::PositionList postings;
            for (uint32_t i=0;i<100;++i)postings.push_back({i%7,i});
            require(postings.eraseBlock(3)==14,"posting removal count");
            uint32_t previous=0;
            for (uint32_t i=0;i<postings.size();++i) {
                require(postings.data()[i].block!=3 && (!i || postings.data()[i].pos_direction>previous),
                        "posting removal changed retained order");
                previous=postings.data()[i].pos_direction;
            }
            for (uint32_t id=0;id<7;++id)postings.eraseBlock(id);
            require(postings.size()==0,"posting removal left stale entries");
            postings.push_back({9,77});
            require(postings.size()==1 && postings.data()[0].block==9,"empty posting storage not reusable");
        }
        // Weighted scheduling is checked against every subset, independently
        // of sequence data, including negative weights and touching endpoints.
        {
            using I=detail::WeightedInterval;
            auto picked=detail::selectIntervals({{0,100,90},{0,60,58},{60,120,58}});
            require(picked==std::vector<size_t>({1,2}),"interval selection remained greedy");
            require(detail::selectIntervals({}).empty(),"empty interval selection");
            for (unsigned trial=0;trial<1000;++trial) {
                std::vector<I> intervals;
                for (unsigned j=0,n=rng()%12;j<n;++j) {
                    uint32_t start=rng()%20;
                    intervals.push_back({start,start+1+uint32_t(rng()%12),int64_t(rng()%30)-5});
                }
                using Score=std::tuple<int64_t,int64_t,int64_t>;
                auto score=[&](const std::vector<size_t> &chosen) {
                    Score v{};
                    for (size_t j=0;j<chosen.size();++j) {
                        const auto &a=intervals[chosen[j]];
                        for (size_t k=0;k<j;++k) {
                            const auto &b=intervals[chosen[k]];
                            if (a.begin<b.end && b.begin<a.end)
                                return Score{INT64_MIN,0,0};
                        }
                        std::get<0>(v)+=a.score;
                        std::get<1>(v)+=a.end-a.begin;
                        --std::get<2>(v);
                    }
                    return v;
                };
                Score best{};
                for (unsigned mask=0;mask<(1u<<intervals.size());++mask) {
                    std::vector<size_t> subset;
                    for (size_t j=0;j<intervals.size();++j) if (mask&(1u<<j)) subset.push_back(j);
                    best=std::max(best,score(subset));
                }
                auto selected=detail::selectIntervals(intervals);
                require(score(selected)==best,"interval schedule differs from exhaustive oracle");
                require(selected==detail::selectIntervals(intervals),"non-deterministic interval selection");
            }
        }
        struct ProjectionRun { uint32_t n; char op; };
        {
            detail::ColumnConsensus profile;
            const std::string stored="ACGT";
            std::vector<ProjectionRun> equal{{4,'='}},substitution{{1,'X'},{3,'='}};
            profile.observe(stored,0,stored,equal);
            require(profile.counts.empty() && profile.exactCopies==1,"exact copies allocated dense profile");
            profile.observe(stored,0,"CCGT",substitution);
            require(profile.matching(stored)==stored,"consensus tie did not retain stored base");
            profile.observe(stored,0,"CCGT",substitution);
            require(profile.matching(stored)=="CCGT" && profile.changed==1,"accepted majority not reflected");
            profile.observe(stored,0,stored,equal);
            require(profile.matching(stored)==stored && !profile.changed,"restored tie not deterministic");
            profile.observe(stored,0,"TACGT",std::vector<ProjectionRun>{{1,'I'},{4,'='}});
            require(profile.matching(stored)==stored,"insertion changed consensus coordinates");
            profile.observe(stored,0,"ACT",std::vector<ProjectionRun>{{2,'='},{1,'D'},{1,'='}});
            require(profile.matching(stored)==stored,"deletion collapsed consensus coordinates");
            // Vote order and partial coverage do not alter the majority rule.
            std::vector<std::string> observations{"ACGT","CCGT","GCGA","CCGA","ACGA"};
            detail::ColumnConsensus first,second;
            for (const auto &q:observations)first.observe(stored,0,q,equal);
            std::reverse(observations.begin(),observations.end());
            for (const auto &q:observations)second.observe(stored,0,q,equal);
            require(first.sequence==second.sequence && first.counts==second.counts,
                    "consensus votes depend on observation order");
        }
        // CIGAR slices must be literal subsets of the original columns, even
        // when a boundary lands in an insertion or next to a deletion.
        for (unsigned trial=0;trial<1500;++trial) {
            std::string reference,query,edits;
            std::vector<ProjectionRun> runs;
            std::map<uint32_t,uint32_t> columns;
            for (unsigned j=0;j<80;++j) {
                char op="=XID"[rng()%4],r="ACGT"[rng()%4],q="ACGT"[rng()%4];
                if (op=='=')q=r;
                if (op=='=' || op=='X')columns[query.size()]=reference.size();
                if (op!='I')reference+=r;
                if (op!='D')query+=q;
                if (op=='I' || op=='X')edits+=q;
                runs.push_back({1,op});
            }
            if (query.empty())continue;
            uint32_t lo=rng()%query.size(),hi=lo+1+rng()%(query.size()-lo);
            auto s=detail::sliceAlignment(runs,edits,lo,hi);
            std::string cigar;
            uint32_t q=lo,r=s.rb;
            std::map<uint32_t,uint32_t> sliced;
            for (auto run:s.runs) {
                cigar+=std::to_string(run.n)+run.op;
                if (run.op=='=' || run.op=='X')
                    for (uint32_t i=0;i<run.n;++i)sliced[q+i]=r+i;
                if (run.op!='D')q+=run.n;
                if (run.op!='I')r+=run.n;
            }
            require(q==hi && r==s.re,"slice consumption differs from coordinates");
            require(reconstruct(reference.substr(s.rb,s.re-s.rb),cigar,s.edits)==query.substr(lo,hi-lo),
                    "slice does not reconstruct original substring");
            std::map<uint32_t,uint32_t> expected(columns.lower_bound(lo),columns.lower_bound(hi));
            require(sliced==expected,"slice changed homologous coordinate pairs");
        }
        {
            using S=detail::LinearSpan;
            require(detail::agreesWithProjection({S{0,20,100,1}},{S{0,20,200,1}},
                    {S{100,120,200,1}}),"straight context projection failed");
            require(detail::agreesWithProjection({S{0,20,119,-1}},{S{0,20,200,1}},
                    {S{100,120,219,-1}}),"reverse context projection failed");
            require(!detail::agreesWithProjection({S{0,20,100,1}},{S{0,20,200,1}},
                    {S{100,120,201,1}}),"shifted short repeat accepted");
            require(!detail::agreesWithProjection({S{0,20,100,1}},{S{0,20,200,1}},
                    {S{100,108,200,1},S{109,120,209,1}}),"missing composed column accepted");
            require(!detail::agreesWithProjection({S{0,20,100,1}},{S{0,20,200,1}},
                    {S{101,120,201,1}}),"trimmed context anchor accepted");
        }
        // Archived experiment only, not part of the production search. Checks
        // search bounds, independent flank budgets and failed joint validation.
        {
            detail::ExtensionInterval core{100,300,200,400,{true,0,"200=",""}};
            unsigned calls=0;
            auto result=detail::extendLocalFlanks(core,1000,900,
                [&](detail::ExtensionInterval &p) {
                    ++calls;
                    require(p.qb<=100 && p.qe>=300 && p.rb<=200 && p.re>=400,
                            "flank retry shrank core");
                    require(p.qe<=1000 && p.re<=900 && 100-p.qb==200-p.rb &&
                            p.qe-300==p.re-400,"flank retry outside diagonal or sequence");
                    auto left=100-p.qb,right=p.qe-300;
                    p.alignment={true,0,std::to_string(p.qe-p.qb)+"=",""};
                    return left<=17 && right<=29 && left+right<=30;
                });
            require(result.qb==100 && result.qe==329 && calls<=24,
                    "independent flanks must not bypass combined budget");
            result=detail::extendLocalFlanks(core,1000,900,
                [&](detail::ExtensionInterval &) { return false; });
            require(result.qb==core.qb && result.qe==core.qe &&
                    result.alignment.cigar==core.alignment.cigar,"failed retries changed core");
            auto edge=core;edge.qb=0;edge.qe=200;edge.rb=0;edge.re=200;
            calls=0;
            result=detail::extendLocalFlanks(edge,200,200,
                [&](detail::ExtensionInterval &) {++calls;return false;});
            require(!calls && result.qe==200,"zero-length flank must not be probed");
            bool bad=false;
            try { (void)detail::extendLocalFlanks(core,299,900,
                    [](detail::ExtensionInterval &) {return true;}); }
            catch (const std::invalid_argument &) {bad=true;}
            require(bad,"invalid extension coordinates accepted");
        }
        // A verified core plus modestly diverged flanks followed by unrelated
        // sequence. Ordinary global edit and terminal-window criteria apply to
        // EVERY retry, and the final CIGAR must independently reconstruct DNA.
        {
            std::mt19937 extensionRng(43571);
            auto dna=[&](size_t n) {std::string s;while(n--)s+="ACGT"[extensionRng()%4];return s;};
            std::string reference=dna(880),query=reference;
            query.replace(0,100,dna(100));query.replace(780,100,dna(100));
            for (auto pos:{111,131,749,769})
                query[pos]="ACGT"[(std::string("ACGT").find(query[pos])+1)%4];
            auto verify=[&](detail::ExtensionInterval &p) {
                auto r=reference.substr(p.rb,p.re-p.rb),q=query.substr(p.qb,p.qe-p.qb);
                auto a=align(r,q,std::min(128u,uint32_t(std::floor(.05*std::max(r.size(),q.size())+1e-9))));
                if (!a.ok) return false;
                std::vector<ProjectionRun> runs;
                uint32_t count=0;
                for(char c:a.cigar) {
                    if(c>='0' && c<='9') count=10*count+uint32_t(c-'0');
                    else {runs.push_back({count,c});count=0;}
                }
                auto bounds=detail::terminalBounds(runs,64,.8,19);
                if (!bounds.ok || bounds.changed) return false;
                p.alignment=std::move(a);return true;
            };
            detail::ExtensionInterval core{140,740,140,740,{true,0,"600=",""}};
            auto full=core;full.qb=full.rb=0;full.qe=full.re=880;
            require(!verify(full),"unrelated full flanks unexpectedly accepted");
            auto result=detail::extendLocalFlanks(core,query.size(),reference.size(),verify);
            require(result.qb<=110 && result.qe>=770,"verified partial flanks not recovered");
            require(reconstruct(reference.substr(result.rb,result.re-result.rb),result.alignment.cigar,
                    result.alignment.edits)==query.substr(result.qb,result.qe-result.qb),
                    "extension CIGAR reconstruction mismatch");
        }
        // The global 5% budget can hide a poor flank; local checks preserve
        // the long supported core, including both asymmetric indel axes.
        {
            using V=std::vector<ProjectionRun>;
            auto clip=detail::terminalBounds(V{{3000,'='},{40,'X'},{5,'='},{20,'I'},{40,'X'}},64,.8,19);
            require(clip.ok && clip.changed && clip.qb==0 && clip.qe==3000 && clip.re==3000,
                    "right poor tail must be clipped");
            clip=detail::terminalBounds(V{{40,'D'},{20,'X'},{3000,'='}},64,.8,19);
            require(clip.ok && clip.changed && clip.qb==20 && clip.rb==60 && clip.qe==3020 && clip.re==3060,
                    "left tail indel coordinate clipping");
            clip=detail::terminalBounds(V{{10,'X'},{3000,'='},{5,'X'}},64,.8,19);
            require(clip.ok && !clip.changed,"good differing ends must stay");
            clip=detail::terminalBounds(V{{100,'X'}},64,.8,19);
            require(!clip.ok,"no supported interior");
            clip=detail::terminalBounds(V{{3000,'='},{100,'X'}},0,.8,19);
            require(clip.ok && !clip.changed && clip.qe==3100,"disabled guard equivalence");
            bool rejected=false;
            try { (void)detail::terminalBounds(V{{1,'M'}},64,.8,19); }
            catch (const std::exception &) {rejected=true;}
            require(rejected,"invalid terminal CIGAR must fail");
            std::mt19937 terminalRng(8197);
            for (unsigned trial=0;trial<1000;++trial) {
                std::string ops;
                for (unsigned side=0;side<2;++side) {
                    for (unsigned j=0,n=terminalRng()%150;j<n;++j) ops += "=XID"[terminalRng()%4];
                    if (!side) ops += std::string(150,'=');
                }
                V runs;
                for (char op:ops) {
                    if (!runs.empty() && runs.back().op==op) ++runs.back().n;
                    else runs.push_back({1,op});
                }
                auto a=detail::terminalBounds(runs,64,.8,19);
                std::reverse(runs.begin(),runs.end());
                auto b=detail::terminalBounds(runs,64,.8,19);
                uint32_t q=0,r=0;
                for (char op:ops) {q+=op!='D';r+=op!='I';}
                require(a.ok && b.ok && a.changed==b.changed && a.qb==q-b.qe && a.qe==q-b.qb &&
                        a.rb==r-b.re && a.re==r-b.rb,"terminal reverse-coordinate symmetry");
                require(a.qe-a.qb>=150 && a.re-a.rb>=150,"supported core preserved");
            }
        }
        struct ProjectionCase {
            uint32_t qb, qe, rb, re; bool reverse;
            std::vector<ProjectionRun> runs;
        };
        // Independent per-base oracle, including both strand combinations,
        // insertions/deletions and clipped common-coordinate intervals.
        for (unsigned trial = 0; trial < 3000; ++trial) {
            auto make = [&](bool referenceDomain) {
                ProjectionCase c{};
                c.qb = rng() % 8; c.rb = rng() % 8; c.reverse = rng() & 1;
                uint32_t q = 0, r = 0;
                auto add = [&](char op) {
                    c.runs.push_back({1, op}); q += op != 'D'; r += op != 'I';
                };
                for (unsigned n = 5 + rng() % 70; n; --n) {
                    if (rng() % 4 == 0) add(referenceDomain ? 'I' : 'D');
                    add(rng() % 4 == 0 ? (referenceDomain ? 'D' : 'I') : (rng() % 2 ? '=' : 'X'));
                }
                c.qe = c.qb + q; c.re = c.rb + r;
                return c;
            };
            auto oracleMap = [&](const ProjectionCase &c, bool referenceDomain) {
                std::map<uint32_t, uint32_t> mapping;
                uint32_t q = 0, r = c.rb;
                for (auto run : c.runs) {
                    if (run.op == '=' || run.op == 'X') {
                        uint32_t qp = c.reverse ? c.qe - q - 1 : c.qb + q;
                        if (referenceDomain) mapping[r] = qp;
                        else mapping[qp] = r;
                    }
                    q += run.op != 'D'; r += run.op != 'I';
                }
                return mapping;
            };
            auto a = make(true), b = make(false);
            auto am = oracleMap(a, true), bm = oracleMap(b, false);
            auto as = detail::alignmentSpans(a.qb, a.qe, a.rb, a.re, a.reverse, a.runs, true);
            auto bs = detail::alignmentSpans(b.qb, b.qe, b.rb, b.re, b.reverse, b.runs, false);
            auto result = detail::projectSpanOverlap(as, bs);
            uint32_t minq = UINT32_MAX, minr = UINT32_MAX, maxq = 0, maxr = 0;
            bool found = false;
            std::map<uint32_t,uint32_t> composed;
            for (auto pair : am) {
                auto it = bm.find(pair.first);
                if (it == bm.end()) continue;
                found = true;
                composed[pair.second]=it->second;
                minq = std::min(minq, pair.second); maxq = std::max(maxq, pair.second);
                minr = std::min(minr, it->second); maxr = std::max(maxr, it->second);
            }
            require(result.ok == found, "projection existence differs from base oracle");
            if (found) require(result.qb == minq && result.qe == maxq + 1 &&
                               result.rb == minr && result.re == maxr + 1,
                               "projection bounds differ from base oracle");
            std::vector<detail::LinearSpan> direct;
            for (auto pair:composed)direct.push_back({pair.first,pair.first+1,pair.second,1});
            require(detail::agreesWithProjection(as,bs,direct)==found,
                    "projection agreement differs from per-base composition oracle");
            if (found) {
                ++direct[direct.size()/2].mapped;
                require(!detail::agreesWithProjection(as,bs,direct),"changed composed column accepted");
            }
        }
        for (const auto &runs : std::vector<std::vector<ProjectionRun>>{
                 {{0, '='}}, {{1, 'M'}}, {{2, '='}}, {{1, 'I'}, {1, 'I'}},
                 {{1, 'D'}, {1, 'D'}}, {}}) {
            bool rejected = false;
            try { detail::alignmentSpans(0, 1, 0, 1, false, runs, true); }
            catch (const std::runtime_error &) { rejected = true; }
            require(rejected, "malformed projection CIGAR accepted");
        }
        require(detail::alignmentSpans(0, 0, 0, 5, false,
                    std::vector<ProjectionRun>{{5, 'D'}}, true).empty(),
                "deletion-only interval invents homology anchors");
        require(detail::alignmentSpans(0, 5, 0, 0, true,
                    std::vector<ProjectionRun>{{5, 'I'}}, false).empty(),
                "insertion-only interval invents homology anchors");
        std::cout << "3000 randomized CIGAR composition cases and malformed inputs passed\n";
        rng.seed(51237);
        const Options defaults;
        require(defaults.sketch == "bindash" && defaults.sketch_bins == 64 &&
                defaults.batch_matching == "verified" && defaults.rescue_anchor_scale == 8 &&
                defaults.terminal_window == 64 && defaults.terminal_identity == .8 &&
                defaults.representative_consensus && !defaults.min_span_tiles &&
                defaults.endpoint_search && defaults.preserve_evidence &&
                !defaults.context_rescue && !defaults.postcommit_recheck,
                "validated quality pipeline defaults changed");
        std::string fixture;
        for (unsigned i = 0; i < 6000; ++i) fixture += "ACGT"[rng() % 4];
        for (const auto &backend : {"bindash", "kssd"}) {
            for (uint32_t k : {16u, 20u}) {
                Options options; options.sketch = backend; options.sketch_k = k;
                detail::CandidateSketcher wrapper(options);
                auto features = wrapper.features(fixture);
                require(!features.empty(), "nonempty sketch fixture");
                require(std::is_sorted(features.begin(), features.end()), "sketch feature ordering");
                require(std::adjacent_find(features.begin(), features.end()) == features.end(),
                        "duplicate sketch feature counted twice");
                require(features == wrapper.features(reverseComplement(fixture)), "sketch reverse complement");
                require(wrapper.features("ACGT").empty() && wrapper.features(std::string(100, 'N')).empty(),
                        "empty/unknown sketch falsely indexed");
                if (options.sketch == "bindash") {
                    Sketch::BinDash direct(options.sketch_bins / 64, k, 16, 42);
                    direct.update(fixture.data(), fixture.size()); direct.finalize();
                    require(features.size() == 64, "default BinDash bin count");
                    require(direct.memoryBytes() == 128, "default BinDash packed signature must be 128 bytes");
                    for (uint32_t i = 0; i < options.sketch_bins; ++i)
                        require(features[i] == ((uint64_t(i) << 16) | direct.getBinValue(i)),
                                "adapter differs from actual BinDash implementation");
                    Options large = options; large.sketch_bins = 4096;
                    const auto largeFeatures = detail::CandidateSketcher(large).features(fixture);
                    Sketch::BinDash largeDirect(large.sketch_bins / 64, k, 16, 42);
                    largeDirect.update(fixture.data(), fixture.size()); largeDirect.finalize();
                    require(largeFeatures.size() == 4096 && largeDirect.memoryBytes() == 8192,
                            "explicit 4096-bin / 8 KiB BinDash configuration ignored");
                    for (uint32_t i = 0; i < large.sketch_bins; ++i)
                        require(largeFeatures[i] == ((uint64_t(i) << 16) | largeDirect.getBinValue(i)),
                                "explicit BinDash adapter differs from RabbitSketch");
                } else {
                    auto parameters = std::make_shared<const Sketch::kssd_parameter_t>(k / 2, 4, 1);
                    Sketch::Kssd direct(parameters, 42); direct.update(fixture.c_str()); direct.finalize();
                    auto expected = k == 20 ? direct.getHashes64()
                        : std::vector<uint64_t>(direct.getHashes().begin(), direct.getHashes().end());
                    require(features == expected, "adapter differs from actual KSSD implementation");
                    require(wrapper.shuffleFingerprint() == direct.getShuffleFingerprint(),
                            "KSSD shuffle identity differs");
                }
            }
        }
        for (unsigned bad = 0; bad < 5; ++bad) {
            Options options; options.sketch = "kssd";
            if (bad == 0) options.sketch_k = 19;
            if (bad == 1) options.kssd_subk = 7;
            if (bad == 2) options.kssd_drlevel = 3;
            if (bad == 3) { options.sketch = "bindash"; options.sketch_bins = 65; }
            if (bad == 4) options.sketch = "unimplemented";
            bool failed = false;
            try { detail::CandidateSketcher wrapper(options); }
            catch (const std::invalid_argument &) { failed = true; }
            require(failed, "invalid sketch configuration accepted");
        }
        rng.seed(51237); // Preserve the historical alignment/index oracle cases.
        // Sparse clearing, rehashing, repeated keys, large IDs, and epoch wrap.
        detail::EpochGroups groups(UINT32_MAX - 1);
        for (unsigned trial = 0; trial < 300; ++trial) {
            groups.reset();
            std::unordered_map<uint64_t, uint32_t> expected;
            unsigned count = trial < 2 ? 20000 : 200;
            for (unsigned i = 0; i < count; ++i) {
                uint64_t key = (uint64_t(1) << 40) | (rng() % (count / 2 + 1));
                auto &group = groups.touch(key);
                require(group.count == expected[key], "epoch count before update");
                if (!expected[key])
                    require(group.head == UINT32_MAX, "stale epoch payload");
                group.head = uint32_t(key);
                ++group.count;
                ++expected[key];
            }
            require(groups.groups.size() == expected.size(), "touched candidate count");
            for (const auto &group : groups.groups)
                require(group.count == expected.at(group.key) && group.head == uint32_t(group.key),
                        "epoch payload changed during table growth");
        }
        require(groups.capacityBytes() < (4u << 20), "candidate memory scales with IDs");
        // Flat-map rehashes move both inline and heap-backed lists. Moved-from
        // lists must remain reusable, with no sharing or double frees.
        phmap::flat_hash_map<uint64_t, detail::PositionList> lists;
        for (uint32_t key = 0; key < 4096; ++key)
            for (uint32_t i = 0; i < key % 97 + 1; ++i)
                lists[key].push_back({key, i * 2 + (key & 1)});
        for (uint32_t key = 0; key < 4096; ++key) {
            detail::PositionList moved(std::move(lists.at(key)));
            require(lists.at(key).size() == 0, "moved-from posting list");
            lists.at(key).push_back({42, 13});
            lists.at(key) = std::move(moved);
            const auto &list = lists.at(key);
            require(list.size() == key % 97 + 1, "posting count after moves");
            for (uint32_t i = 0; i < list.size(); ++i)
                require(list.data()[i].block == key &&
                            list.data()[i].pos_direction == i * 2 + (key & 1),
                        "posting order changed");
        }
        for (unsigned trial = 0; trial < 4000; ++trial) {
            std::string a, b;
            for (unsigned n = rng() % 45; n; --n)
                a += "ACGT"[rng() % 4];
            if (trial % 2)
                b = a;
            else
                for (unsigned n = rng() % 45; n; --n)
                    b += "ACGT"[rng() % 4];
            if (!b.empty() && trial % 2) {
                b[rng() % b.size()] = 'A';
                if (trial % 3 == 0)
                    b.insert(rng() % b.size(), "GG");
                if (trial % 5 == 0)
                    b.erase(rng() % b.size(), 1);
            }
            auto expected = oracle(a, b);
            for (unsigned budget : {0u, expected, expected + 2}) {
                auto result = align(a, b, budget);
                require(result.ok == (expected <= budget), "edit budget acceptance");
                if (result.ok) {
                    require(result.distance == expected, "wavefront differs from independent DP");
                    require(reconstruct(a, result.cigar, result.edits) == b,
                            "traceback reconstruction");
                }
            }
            if (expected)
                require(!align(a, b, expected - 1).ok, "subthreshold alignment accepted");
        }
        // Longer intervals and repetitive sequence exercise wavefront traceback
        // well beyond the small random oracle cases, including tied optimal paths.
        for (unsigned trial = 0; trial < 100; ++trial) {
            std::string a, b;
            for (unsigned i = 0; i < 600; ++i)
                a += trial % 3 ? "ACGT"[rng() % 4] : 'A';
            b = a;
            for (unsigned i = 0; i < 160; ++i) {
                unsigned position = rng() % b.size();
                switch (rng() % 3) {
                case 0:
                    b[position] = "ACGT"[rng() % 4];
                    break;
                case 1:
                    b.insert(position, 1, "ACGT"[rng() % 4]);
                    break;
                default:
                    b.erase(position, 1);
                    break;
                }
            }
            auto expected = oracle(a, b);
            auto result = align(a, b, expected);
            require(result.ok && result.distance == expected, "long wavefront differs from DP");
            require(reconstruct(a, result.cigar, result.edits) == b,
                    "long traceback reconstruction");
            if (expected)
                require(!align(a, b, expected - 1).ok, "long subthreshold alignment accepted");
        }
        require(reverseComplement(reverseComplement("ACGTRYSWKMBDHVN")) == "ACGTRYSWKMBDHVN",
                "IUPAC reverse complement");
        const std::string alphabet = "ACGTRYSWKMBDHVN", complements = "TGCAYRSWMKVHDBN";
        for (unsigned c = 0; c < 256; ++c) {
            auto position = alphabet.find(char(c));
            bool rejected = false;
            std::string result;
            try {
                result = reverseComplement(std::string(1, char(c)));
            } catch (const std::runtime_error &) {
                rejected = true;
            }
            require(rejected == (position == std::string::npos), "complement validation");
            if (!rejected)
                require(result == complements.substr(position, 1), "incorrect complement lookup");
        }
        std::cout << "4100 independent alignment/traceback cases passed\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
