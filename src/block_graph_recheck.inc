// One optional post-local-commit phase. No historical path is rewritten and
// no query root can be a target. The main batch owns all subsequent index,
// consensus, cut and spool updates, so accepted observations are counted once.
struct PostcommitStats {
    uint64_t eligible = 0, shared_skipped = 0, query_bases = 0, failed_targets = 0;
    uint64_t recovered = 0, recovered_bases = 0, retired = 0, tails = 0;
    uint64_t alignments = 0, aligned_bases = 0, new_targets = 0;
    double seconds = 0, index_seconds = 0;
};

std::vector<uint32_t> recheckPrivateRoots(
        BatchMappings &maps, const std::vector<std::vector<Match>> &proposals,
        const std::vector<uint32_t> &multiplicity, const FailedProjections &failed,
        std::vector<Rep> &reps, Exact &exact, uint32_t oldReps,
        const Index &oldIndex, const SketchIndex &oldSketch, const RescueSeeds &oldRescue,
        const detail::CandidateSketcher &sketcher, const Options &o,
        std::vector<Work> &work, std::vector<SearchScratch> &scratch,
        std::vector<SearchTrace> *traces, PostcommitStats &stats) {
    const auto started = Clock::now();
    const uint32_t initialSize = reps.size();
    std::vector<uint64_t> uses(initialSize - oldReps, 0);
    for (size_t i=0;i<maps.size();++i)
        for (const auto &p:maps[i]) if (p.match.block>=oldReps)
            uses[p.match.block-oldReps]+=multiplicity[i];
    struct Query {uint32_t local, piece, block; std::vector<uint32_t> failed;};
    std::vector<Query> queries;
    std::vector<uint8_t> excluded(initialSize,0);
    for (uint32_t i=0;i<maps.size();++i) for (uint32_t j=0;j<maps[i].size();++j) {
        const auto &p=maps[i][j];const auto &m=p.match;
        if (!p.created || m.block<oldReps || m.qe-m.qb<o.min_match ||
            !knownSequence(reps[m.block].seq)) continue;
        // The experiment specifically tests a provisional-cover/commit gap,
        // not a second unrestricted search of every unmatched sequence.
        bool covered=false;
        for (const auto &candidate:proposals[i])
            if (candidate.qb<m.qe && candidate.qe>m.qb) {covered=true;break;}
        if (!covered) continue;
        if (uses[m.block-oldReps]!=1) {++stats.shared_skipped;continue;}
        check(!excluded[m.block] && m.rb==0 && m.re==reps[m.block].seq.size() &&
              m.alignment.distance==0,"recheck requires a unique exact private root");
        Query query{i,j,m.block,{}};
        // Conservative retry suppression: if a directly tested overlapping
        // query interval failed against this unchanged target, do not retry any
        // region of that target in this round. Changed consensus is new evidence.
        for (const auto &f:failed[i])
            if (f.qb<m.qe && f.qe>m.qb && f.revision==reps[f.block].profile.revision)
                query.failed.push_back(f.block);
        std::sort(query.failed.begin(),query.failed.end());
        query.failed.erase(std::unique(query.failed.begin(),query.failed.end()),query.failed.end());
        stats.failed_targets+=query.failed.size();
        stats.query_bases+=reps[m.block].seq.size();
        excluded[m.block]=1;
        queries.push_back(std::move(query));
    }
    stats.eligible+=queries.size();
    if (queries.empty()) {stats.seconds+=elapsed(started);return {};}

    // Reuse the complete old immutable indexes (including member seeds). Only
    // this batch's stable new targets need temporary indexes. New profiles are
    // frozen provisional distinct-residual consensus, as in local commit; the
    // normal following phase rebuilds actual occurrence votes exactly once.
    Index newIndex;SketchIndex newSketch;RescueSeeds newRescue;
    auto indexing=Clock::now();
    for (size_t i=oldReps;i<reps.size();++i)
        stats.new_targets+=!excluded[i] && reps[i].seq.size()>=o.min_match;
    Index::Pending pending;
    newIndex.prepare(pending,reps,oldReps,o,&excluded);newIndex.apply(pending,o);
    newSketch.add(reps,oldReps,o,sketcher,&excluded);
    newRescue.add(reps,oldReps,o,&excluded);
    stats.index_seconds+=elapsed(indexing);
    std::vector<std::vector<Match>> found(queries.size());
    std::vector<Work> attempts(queries.size());
    std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic,32)
    for (size_t i=0;i<queries.size();++i) try {
        const auto &query=queries[i];const auto &seq=reps[query.block].seq;
        TargetFilter oldFilter{0,&excluded,&query.failed},newFilter{oldReps,&excluded,&query.failed};
        auto &w=attempts[i];auto &s=scratch[omp_get_thread_num()];
        SearchEvidence oldEvidence,newEvidence;
        auto matches=search(seq,reps,oldIndex,exact,o,w,s,oldReps,SearchMode::Path,
                            nullptr,o.sketch=="none" ? nullptr : &oldSketch,&sketcher,NONE,false,&oldFilter,
                            o.preserve_evidence ? &oldEvidence : nullptr);
        auto fresh=search(seq,reps,newIndex,exact,o,w,s,NONE,SearchMode::Path,
                          nullptr,o.sketch=="none" ? nullptr : &newSketch,&sketcher,NONE,false,&newFilter,
                          o.preserve_evidence ? &newEvidence : nullptr);
        for (auto &m:fresh)matches.push_back(std::move(m));
        for (auto &m:newEvidence.stable)oldEvidence.stable.push_back(std::move(m));
        if (o.preserve_evidence)
            oldEvidence.stable=selectMatches(std::move(oldEvidence.stable),nullptr,"stable_overlap_rejected");
        else matches=selectMatches(std::move(matches),nullptr,"recheck_overlap_rejected");
        if (o.rescue_anchor_scale) {
            matches=rescueGaps(seq,std::move(matches),reps,exact,oldRescue,oldSketch,sketcher,
                               o,w,s,oldReps,nullptr,NONE,&oldFilter,
                               o.preserve_evidence ? &oldEvidence.stable : nullptr,o.preserve_evidence);
            matches=rescueGaps(seq,std::move(matches),reps,exact,newRescue,newSketch,sketcher,
                               o,w,s,NONE,nullptr,NONE,&newFilter,
                               o.preserve_evidence ? &oldEvidence.stable : nullptr,o.preserve_evidence);
        }
        if (o.preserve_evidence) {
            auto count=matches.size();matches=deduplicateMatches(std::move(matches));
            w.evidence_duplicate_candidates+=count-matches.size();w.evidence_joint_candidates+=matches.size();
            matches=selectMatches(std::move(matches),nullptr,"recheck_overlap_rejected");
        }
        for (const auto &m:matches)check(!excluded[m.block],"recheck query/target dependency");
        found[i]=std::move(matches);
    } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
    for (const auto &e:errors)check(e.empty(),e);
    newIndex.release();newSketch.release();newRescue=RescueSeeds{};

    std::vector<std::vector<BatchPlacement>> replacements(queries.size());
    std::vector<uint8_t> retired(initialSize,0);
    for (size_t i=0;i<queries.size();++i) {
        const auto &query=queries[i];work[query.local]+=attempts[i];
        stats.alignments+=attempts[i].alignments;stats.aligned_bases+=attempts[i].aligned_bases;
        if (found[i].empty())continue;
        const auto source=maps[query.local][query.piece].match;
        const uint32_t length=source.qe-source.qb;
        auto lift=[&](Match m,bool created) {
            auto lo=source.reverse ? length-m.qe : m.qb;
            auto hi=source.reverse ? length-m.qb : m.qe;
            m.qb=source.qb+lo;m.qe=source.qb+hi;m.reverse^=source.reverse;
            if (traces && !created) (*traces)[query.local].event("postcommit_recovered",
                m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar);
            replacements[i].push_back({std::move(m),created});
        };
        auto privateTail=[&](uint32_t lo,uint32_t hi) {
            if (lo==hi)return;
            auto seq=reps[query.block].seq.substr(lo,hi-lo),rc=reverseComplement(seq);
            bool reverse=rc<seq;if (reverse)seq=std::move(rc);
            check(reps.size()<NONE,"too many recheck tails");
            uint32_t id=reps.size();reps.push_back({std::move(seq),{0,hi-lo},NONE});
            // No second matching/merging round: preserve each unvalidated tail.
            lift({id,lo,hi,0,hi-lo,reverse,{true,0,std::to_string(hi-lo)+"=",""}},true);
            ++stats.tails;
        };
        uint32_t end=0;
        for (auto &m:found[i]) {
            check(m.qb>=end,"overlapping recheck matches");privateTail(end,m.qb);end=m.qe;
            stats.recovered_bases+=m.qe-m.qb;lift(std::move(m),false);
        }
        privateTail(end,length);
        std::sort(replacements[i].begin(),replacements[i].end(),[](const auto &a,const auto &b) {
            return a.match.qb<b.match.qb;
        });
        retired[query.block]=1;++stats.recovered;
    }
    if (std::none_of(retired.begin(),retired.end(),[](uint8_t b){return b;})) {
        stats.seconds+=elapsed(started);return {};
    }
    std::vector<std::vector<int64_t>> replacementAt(maps.size());
    for (size_t i=0;i<maps.size();++i)replacementAt[i].assign(maps[i].size(),-1);
    for (size_t i=0;i<queries.size();++i)if (!replacements[i].empty())
        replacementAt[queries[i].local][queries[i].piece]=i;
    for (size_t i=0;i<maps.size();++i) {
        std::vector<BatchPlacement> updated;
        for (size_t j=0;j<maps[i].size();++j) {
            auto r=replacementAt[i][j];
            if (r<0)updated.push_back(std::move(maps[i][j]));
            else for (auto &p:replacements[r])updated.push_back(std::move(p));
        }
        maps[i]=std::move(updated);
    }

    // Undo ONLY this batch's Exact prepends, before IDs change. Historical
    // collision chains never point into newer entries. This avoids rescanning
    // historical DNA or rebuilding historical indexes after every batch.
    for (uint32_t id=oldReps;id<initialSize;++id) {
        auto it=exact.head.find(digest(reps[id].seq));
        if (it==exact.head.end())continue;
        while (it->second!=NONE && it->second>=oldReps)it->second=reps[it->second].collision;
        if (it->second==NONE)exact.head.erase(it);
    }
    std::vector<uint32_t> remap(reps.size(),NONE);
    for (uint32_t i=0;i<oldReps;++i)remap[i]=i;
    uint32_t next=oldReps;
    for (uint32_t i=oldReps;i<reps.size();++i) {
        if (i<retired.size() && retired[i]) {++stats.retired;continue;}
        remap[i]=next;
        if (next!=i)reps[next]=std::move(reps[i]);
        reps[next].collision=NONE;++next;
    }
    reps.resize(next);
    for (auto &map:maps)for (auto &p:map) {
        check(remap[p.match.block]!=NONE,"retired root still has a path reference");
        p.match.block=remap[p.match.block];
    }
    for (uint32_t id=oldReps;id<reps.size();++id)
        if (reps[id].seq.size()>=o.min_match && knownSequence(reps[id].seq))exact.insert(reps,id);
    stats.seconds+=elapsed(started);
    return remap;
}
