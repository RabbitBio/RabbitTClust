// Shadow-only historical snapshot diagnostic. Production graph/index state is
// const. Direct interval injection is appended after the baseline selections;
// it does NOT pretend to be a globally reranked chain or a rebuilt graph.
struct SnapshotProbe {
    struct Request {
        std::string id;
        uint32_t target, qb, qe, rb, re;
        bool reverse;
    };
    phmap::flat_hash_map<std::string, std::vector<Request>> pending;
    std::ofstream output, events;
    uint64_t expected = 0, done = 0, queryBases = 0;
    SnapshotProbe(const Options &o) {
        if (o.snapshot_probe.empty()) return;
        check(o.sketch != "none" && o.batch_matching == "verified" && !o.diagnose_search,
              "snapshot probe requires frozen verified/Sketch workflow");
        std::ifstream input(o.snapshot_probe); check(bool(input), "cannot read snapshot requests");
        std::string line; std::getline(input,line);
        check(line == "id\ttask\ttarget\tqb\tqe\trb\tre\treverse", "invalid snapshot request header");
        phmap::flat_hash_map<std::string,bool> ids;
        while (std::getline(input,line)) {
            auto f=tabFields<8>(line);
            check(++expected<=10000 && ids.emplace(std::string(f[0]),true).second,
                  "too many/duplicate snapshot requests");
            auto number=[&](size_t i) { return parseNumber<uint32_t>(f[i]); };
            check(number(7)<=1, "invalid snapshot strand");
            pending[std::string(f[1])].push_back({std::string(f[0]),number(2),number(3),number(4),
                                               number(5),number(6),bool(number(7))});
        }
        check(input.eof(), "snapshot request read error");
        output.open(o.output+"/snapshot_probe.tsv"); events.open(o.output+"/snapshot_probe_events.tsv");
        check(output && events, "cannot create snapshot diagnostics");
        output << "id\tmode\tstatus\tblock\tqb\tqe\trb\tre\tstrand\tcigar\tedits\n";
        events << "id\tmode\tstage\tqb\tqe\tblock\trb\tre\tstrand\tcigar\tsupport\trank\n";
    }
    void emit(const Request &r, const char *mode, const char *status, const Match *m=nullptr) {
        output << r.id << '\t' << mode << '\t' << status;
        if (!m) output << "\t.\t.\t.\t.\t.\t.\t.\t.\n";
        else output << '\t' << m->block << '\t' << m->qb << '\t' << m->qe << '\t' << m->rb
                    << '\t' << m->re << '\t' << (m->reverse ? '-' : '+') << '\t' << m->alignment.cigar
                    << '\t' << (m->alignment.edits.empty() ? "." : m->alignment.edits) << '\n';
    }
    void trace(const Request &r, const char *mode, const SearchTrace &t) {
        std::istringstream lines(t.rows);std::string line;
        while (std::getline(lines,line)) events << r.id << '\t' << mode << '\t' << line << '\n';
    }
    // Exercise the actual path-splitting routine on copied cut vectors. No new
    // representatives or accepted coordinates enter the production graph.
    void split(const Request &r,const char *mode,const std::string &sequence,const std::vector<Rep> &reps,
               const std::vector<Match> &matches) {
        for (const auto &m : matches) {
            Rep copy=reps[m.block];copy.cuts.push_back(0);copy.cuts.push_back(copy.seq.size());
            copy.cuts.push_back(m.rb);copy.cuts.push_back(m.re);
            std::sort(copy.cuts.begin(),copy.cuts.end());
            copy.cuts.erase(std::unique(copy.cuts.begin(),copy.cuts.end()),copy.cuts.end());
            auto slices=splitOccurrence(copy,m.rb,m.re,parse(m.alignment.cigar),m.alignment.edits);
            uint32_t consumed=0;std::string rebuilt;
            for (const auto &s : slices) {
                auto rb=copy.cuts[s.child],re=copy.cuts[s.child+1];
                auto cigar=cigarOf(s.runs);
                rebuilt+=reconstruct(copy.seq.substr(rb,re-rb),cigar,s.edits);
                auto qb=m.reverse ? m.qe-consumed-s.qsize : m.qb+consumed;
                auto qe=qb+s.qsize;consumed+=s.qsize;
                Match child{m.block,qb,qe,rb,re,m.reverse,{true,0,cigar,s.edits}};
                emit(r,mode,"split",&child);
            }
            if (m.reverse) rebuilt=reverseComplement(rebuilt);
            check(consumed==m.qe-m.qb && rebuilt==sequence.substr(m.qb,m.qe-m.qb),
                  "shadow path split reconstruction mismatch");
        }
    }
    static bool equal(const Match &a,const Match &b) {
        return std::tie(a.block,a.qb,a.qe,a.rb,a.re,a.reverse,a.alignment.cigar,a.alignment.edits)==
               std::tie(b.block,b.qb,b.qe,b.rb,b.re,b.reverse,b.alignment.cigar,b.alignment.edits);
    }
    // One read-only interface for old-graph snapshots and within-batch prefix
    // snapshots. Prefix visibility is identical to the production search.
    void task(const std::string &key,const std::string &sequence,const std::vector<Match> &actual,
              const std::vector<Rep> &reps,const Index &index,
              const Exact &exact,const RescueSeeds &cached,const SketchIndex &sketches,
              const detail::CandidateSketcher &sketcher,const Options &o,uint32_t before=NONE) {
        auto found=pending.find(key);if (found==pending.end()) return;
        queryBases+=sequence.size();check(queryBases<=32000000 && sequence.size()<=8192,
                                        "snapshot diagnostic query limit exceeded");
        SearchScratch scratch;Work work;SearchTrace normalTrace;
        auto mode=before==NONE ? SearchMode::Path : SearchMode::Proposals;
        auto normal=searchWithRescue(sequence,reps,index,exact,cached,sketches,sketcher,
                                    o,work,scratch,before,mode,&normalTrace);
        check(normal.size()==actual.size() && std::equal(normal.begin(),normal.end(),actual.begin(),equal),
              "shadow normal replay differs from actual snapshot result");
        // Natural counterfactuals: identical sparse primary, gaps, shortlist,
        // snapshot and chain budget; only dense posting allocation changes.
        // No forced target, no new representative, no production mutation.
        std::array<std::vector<Match>,3> capacityMatches;
        std::array<SearchTrace,3> capacityTrace;
        const char *capacityModes[]={"shared","target","expanded"};
        for (size_t i=0;i<3;++i) {
            auto options=o;options.rescue_postings=capacityModes[i];Work shadowWork;
            capacityMatches[i]=searchWithRescue(sequence,reps,index,exact,cached,sketches,
                sketcher,options,shadowWork,scratch,before,mode,&capacityTrace[i]);
        }
        // Isolate the previously observed endpoint-search substitutions too:
        // rerun the full search on this same frozen representative library.
        auto endpointOptions=o;endpointOptions.endpoint_search=true;endpointOptions.preserve_evidence=false;
        Work endpointWork;SearchTrace endpointTrace;
        auto endpointMatches=searchWithRescue(sequence,reps,index,exact,cached,sketches,
            sketcher,endpointOptions,endpointWork,scratch,before,mode,&endpointTrace);
        for (const auto &r : found->second) {
            check(r.target<reps.size() && r.target<before && r.qb<r.qe && r.qe<=sequence.size() && r.rb<r.re &&
                  r.re<=reps[r.target].seq.size(), "snapshot request interval/visibility mismatch");
            ++done;trace(r,"normal",normalTrace);
            if (normal.empty())emit(r,"normal","empty");
            for (const auto &m : normal)emit(r,"normal","selected",&m);
            const char *capacityLabels[]={"postings_shared","postings_target","postings_expanded"};
            for (size_t i=0;i<3;++i) {
                trace(r,capacityLabels[i],capacityTrace[i]);
                if (capacityMatches[i].empty())emit(r,capacityLabels[i],"empty");
                for (const auto &m:capacityMatches[i])emit(r,capacityLabels[i],"selected",&m);
                split(r,capacityLabels[i],sequence,reps,capacityMatches[i]);
            }
            trace(r,"endpoints_on",endpointTrace);
            if (endpointMatches.empty())emit(r,"endpoints_on","empty");
            for (const auto &m:endpointMatches)emit(r,"endpoints_on","selected",&m);
            split(r,"endpoints_on",sequence,reps,endpointMatches);
            SearchTrace forcedTrace;Work forcedWork;
            auto forced=searchWithRescue(sequence,reps,index,exact,cached,sketches,sketcher,o,
                                        forcedWork,scratch,before,mode,&forcedTrace,r.target);
            trace(r,"forced",forcedTrace);
            if (forced.empty())emit(r,"forced","empty");
            for (const auto &m : forced)emit(r,"forced","selected",&m);
            split(r,"forced_split",sequence,reps,forced);
            // Diagnostic isolation, not another production fallback: search
            // the supplied target over the whole query, even if another
            // primary match would make normal gap-only rescue skip it.
            for (bool dense : {false,true}) {
                if (dense && !o.rescue_anchor_scale) continue;
                auto options=o;Index isolated;
                if (dense) {
                    check(o.rescue_anchor_scale && r.target<cached.seeds.size(),
                          "dense shadow requires existing rescue seed cache");
                    options.anchor_scale=o.rescue_anchor_scale;
                    for (const auto &seed : cached.seeds[r.target])
                        Index::put(isolated.shards[Index::shardFor(seed.key)],
                                   {seed.key,r.target,(seed.pos<<1)|uint32_t(seed.reverse),0},options);
                }
                Work isolatedWork;SearchTrace isolatedTrace;
                auto matches=search(sequence,reps,dense ? isolated : index,exact,options,
                    isolatedWork,scratch,before,SearchMode::Path,&isolatedTrace,nullptr,nullptr,r.target,true);
                const char *mode=dense ? "isolated_dense" : "isolated_sparse";
                trace(r,mode,isolatedTrace);
                if (matches.empty())emit(r,mode,"empty");
                for(const auto &m : matches)emit(r,mode,"selected",&m);
            }
            if (std::min(r.qe-r.qb,r.re-r.rb)<o.min_match) { emit(r,"direct","interval_short");continue; }
            auto q=r.reverse ? reverseComplement(sequence) : sequence;
            uint32_t qb=r.reverse ? uint32_t(q.size())-r.qe : r.qb;
            uint32_t qe=r.reverse ? uint32_t(q.size())-r.qb : r.qe, rb=r.rb,re=r.re;
            const auto &ref=reps[r.target].matching();Work directWork;
            auto alignment=measuredAlign(ref.substr(rb,re-rb),q.substr(qb,qe-qb),o,directWork);
            if (!alignment.ok) { emit(r,"direct","alignment_rejected");continue; }
            if (!guardTerminal(q,ref,qb,qe,rb,re,alignment,o,directWork)) {
                emit(r,"direct","terminal_rejected");continue;
            }
            encodeStoredReference(reps[r.target],q,qb,rb,alignment);
            Match m{r.target,r.reverse ? uint32_t(q.size())-qe : qb,
                     r.reverse ? uint32_t(q.size())-qb : qe,rb,re,r.reverse,std::move(alignment)};
            auto rebuilt=reconstruct(reps[r.target].seq.substr(rb,re-rb),m.alignment.cigar,m.alignment.edits);
            if (m.reverse)rebuilt=reverseComplement(rebuilt);
            check(rebuilt==sequence.substr(m.qb,m.qe-m.qb),"shadow direct reconstruction failed");
            emit(r,"direct","aligned",&m);
            bool overlap=false;
            for (const auto &selected : normal) if (m.qb<selected.qe && selected.qb<m.qe)overlap=true;
            emit(r,"direct_append",overlap ? "overlap_rejected" : "selected",&m);
            if (!overlap)split(r,"direct_split",sequence,reps,{m});
        }
        pending.erase(found);
    }
    void finish() {
        check(done==expected && pending.empty(),"some snapshot probe requests were never executed");
        if (!expected)return;
        output.flush();events.flush();check(output && events,"snapshot diagnostic write failed");
    }
};
