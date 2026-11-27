// Endpoint discovery is an optional bounded heuristic, not a new acceptance
// rule. It keeps one balanced far-reaching prefix per edit layer, not the full
// Pareto frontier. Direct alignment below is the only acceptance authority.
struct PrefixEndpoint { uint32_t q=0,r=0,edits=0; };
std::vector<PrefixEndpoint> prefixEndpoints(std::string_view r,std::string_view q,
                                           uint32_t budget,Work &work) {
    check(r.size()<INT32_MAX && q.size()<INT32_MAX,"endpoint flank too large");
    const int n=int(r.size()),m=int(q.size()),bad=-1000000000;
    budget=std::min(budget,uint32_t(std::max(n,m)));
    const int offset=int(budget)+1,width=2*int(budget)+3;
    std::vector<int> previous(width,bad),current(width,bad);
    std::vector<PrefixEndpoint> result{{0,0,0}};
    auto extend=[&](int &x,int &y) {
        while (x<n && y<m) {
            ++work.endpoint_wavefront_bases;
            if (r[x]!=q[y]) break;
            ++x;++y;
        }
    };
    int initial=0,y=0;extend(initial,y);previous[offset]=initial;
    if (initial) result.push_back({uint32_t(initial),uint32_t(initial),0});
    auto better=[](const PrefixEndpoint &a,const PrefixEndpoint &b) {
        auto amin=std::min(a.q,a.r),bmin=std::min(b.q,b.r);
        if (amin!=bmin) return amin>bmin;
        return uint64_t(a.q)+a.r>uint64_t(b.q)+b.r;
    };
    if (initial==n && initial==m) return result;
    for (uint32_t d=1;d<=budget;++d) {
        std::fill(current.begin(),current.end(),bad);
        PrefixEndpoint best{};bool found=false;
        for (int k=-int(d);k<=int(d);++k) {
            int x=bad;
            auto take=[&](int old,int dx,int dy) {
                if (old<0) return;
                int oldy=old-(k-dx+dy);
                if (oldy<0 || old+dx>n || oldy+dy>m) return;
                x=std::max(x,old+dx);
            };
            take(previous[offset+k],1,1);
            take(previous[offset+k-1],1,0);
            take(previous[offset+k+1],0,1);
            if (x<0) continue;
            ++work.endpoint_wavefront_states;
            int qpos=x-k;extend(x,qpos);current[offset+k]=x;
            PrefixEndpoint candidate{uint32_t(qpos),uint32_t(x),d};
            if (!found || better(candidate,best)) {best=candidate;found=true;}
        }
        if (!found) break;
        result.push_back(best);previous.swap(current);
        if (best.r==uint32_t(n) && best.q==uint32_t(m)) break;
    }
    return result;
}

bool preservesChainAnchors(const Alignment &a,uint32_t qb,uint32_t rb,
                           const Chain &chain,uint32_t k) {
    if (!a.ok || chain.qe-chain.qb<k || chain.re-chain.rb<k) return false;
    uint32_t matched[2]={0,0};
    const uint32_t qanchor[2]={chain.qb,chain.qe-k};
    const uint32_t ranchor[2]={chain.rb,chain.re-k};
    for (auto run:parse(a.cigar)) {
        if (run.op=='=') for (unsigned i=0;i<2;++i) {
            const uint32_t lo=std::max(qb,qanchor[i]),hi=std::min(qb+run.n,qanchor[i]+k);
            if (lo<hi && uint64_t(rb)+lo-qb==uint64_t(ranchor[i])+lo-qanchor[i])
                matched[i]+=hi-lo;
        }
        if (run.op!='D') qb+=run.n;
        if (run.op!='I') rb+=run.n;
    }
    return matched[0]==k && matched[1]==k;
}

int64_t endpointAlignmentScore(const Alignment &a) {
    int64_t score=0;
    for (auto run:parse(a.cigar)) score+=run.op=='=' ? int64_t(run.n) : -int64_t(run.n);
    return score;
}

bool rescueEndpoints(const std::string &r,const std::string &q,const Chain &chain,
                     uint32_t coreQb,uint32_t coreQe,uint32_t coreRb,uint32_t coreRe,
                     const Options &o,Work &work,uint32_t &qb,uint32_t &qe,
                     uint32_t &rb,uint32_t &re,Alignment &best) {
    ++work.endpoint_searches;
    const uint32_t budget=std::min(o.max_edits,uint32_t(std::floor(
        (1-o.identity)*std::max(r.size(),q.size())+1e-9)));
    // Discovery may inspect a short/high-divergence core using the maximal
    // resource budget. It never accepts that core or changes final thresholds.
    ++work.endpoint_core_calls;++work.alignments;
    work.aligned_bases+=(coreRe-coreRb)+(coreQe-coreQb);
    auto core=align(r.substr(coreRb,coreRe-coreRb),q.substr(coreQb,coreQe-coreQb),budget);
    if (!core.ok || !preservesChainAnchors(core,coreQb,coreRb,chain,o.k)) return false;
    std::string leftR(r.begin(),r.begin()+coreRb),leftQ(q.begin(),q.begin()+coreQb);
    std::reverse(leftR.begin(),leftR.end());std::reverse(leftQ.begin(),leftQ.end());
    auto left=prefixEndpoints(leftR,leftQ,budget-core.distance,work);
    auto right=prefixEndpoints(std::string_view(r).substr(coreRe),std::string_view(q).substr(coreQe),
                               budget-core.distance,work);
    struct Proposal {uint32_t qb,qe,rb,re,cost;};
    auto better=[](const Proposal &a,const Proposal &b) {
        uint32_t as=std::min(a.qe-a.qb,a.re-a.rb),bs=std::min(b.qe-b.qb,b.re-b.rb);
        if (as!=bs) return as>bs;
        if (a.cost!=b.cost) return a.cost<b.cost;
        return std::tie(a.qb,a.qe,a.rb,a.re)<std::tie(b.qb,b.qe,b.rb,b.re);
    };
    std::vector<Proposal> proposals;
    for (const auto &l:left) for (const auto &h:right) {
        Proposal p{coreQb-l.q,coreQe+h.q,coreRb-l.r,coreRe+h.r,core.distance+l.edits+h.edits};
        uint32_t span=std::min(p.qe-p.qb,p.re-p.rb);
        if (span<o.min_match || (best.ok && (p.qe-p.qb<=qe-qb || span<std::min(qe-qb,re-rb)))) continue;
        const auto allowed=std::min(o.max_edits,uint32_t(std::floor(
            (1-o.identity)*std::max(p.qe-p.qb,p.re-p.rb)+1e-9)));
        if (p.cost>allowed || (p.qb==coreQb && p.qe==coreQe && p.rb==coreRb && p.re==coreRe)) continue;
        auto same=std::find_if(proposals.begin(),proposals.end(),[&](const auto &a) {
            return std::tie(a.qb,a.qe,a.rb,a.re)==std::tie(p.qb,p.qe,p.rb,p.re);
        });
        if (same!=proposals.end()) {
            if (same->cost<=p.cost) continue;
            proposals.erase(same);
        }
        ++work.endpoint_proposals;
        auto at=std::lower_bound(proposals.begin(),proposals.end(),p,better);
        if (proposals.size()<o.candidates || at!=proposals.end()) {
            proposals.insert(at,p);
            if (proposals.size()>o.candidates) {proposals.pop_back();++work.endpoint_truncated;}
        } else ++work.endpoint_truncated;
    }
    bool changed=false;
    for (auto p:proposals) {
        // Terminal clipping can only shorten a proposal. Once an incumbent
        // covers at least this much, no alignment of these bounds can win.
        if (best.ok && (p.qe-p.qb<=qe-qb || std::min(p.qe-p.qb,p.re-p.rb)<std::min(qe-qb,re-rb))) continue;
        ++work.endpoint_verified;
        auto candidate=measuredAlign(r.substr(p.rb,p.re-p.rb),q.substr(p.qb,p.qe-p.qb),o,work);
        if (!candidate.ok || !guardTerminal(q,r,p.qb,p.qe,p.rb,p.re,candidate,o,work)) continue;
        if (!preservesChainAnchors(candidate,p.qb,p.rb,chain,o.k)) {
            ++work.endpoint_anchor_rejected;continue;
        }
        if (best.ok && (p.qe-p.qb<=qe-qb || std::min(p.qe-p.qb,p.re-p.rb)<std::min(qe-qb,re-rb) ||
                        endpointAlignmentScore(candidate)<endpointAlignmentScore(best))) continue;
        qb=p.qb;qe=p.qe;rb=p.rb;re=p.re;best=std::move(candidate);changed=true;
    }
    work.endpoint_recovered+=changed;
    return changed;
}
