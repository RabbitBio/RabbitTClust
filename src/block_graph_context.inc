// Optional historical member-context rescue. A context is actual contiguous
// input DNA with an immutable path projection, never concatenated consensus.
bool cropContextMatch(const Match &parent, uint32_t begin, uint32_t end, Match &child) {
    begin=std::max(begin,parent.qb);end=std::min(end,parent.qe);
    if (begin>=end) return false;
    const auto lo=parent.reverse ? parent.qe-end : begin-parent.qb;
    const auto hi=parent.reverse ? parent.qe-begin : end-parent.qb;
    auto slice=detail::sliceAlignment(parse(parent.alignment.cigar),parent.alignment.edits,lo,hi);
    if (!slice.ok) return false; // An insertion-only child has no representative column.
    child=parent;child.qb=begin;child.qe=end;
    child.rb=parent.rb+slice.rb;child.re=parent.rb+slice.re;
    child.alignment={true,slice.distance,cigarOf(slice.runs),std::move(slice.edits)};
    return true;
}

std::vector<detail::LinearSpan> contextCoreSpans(const std::vector<detail::LinearSpan> &spans,
                                               uint32_t begin,uint32_t end) {
    std::vector<detail::LinearSpan> result;
    for (auto s:spans) {
        auto last=s.at(s.end-1);
        uint32_t lo=std::max(begin,std::min(s.mapped,last));
        uint32_t hi=std::min(end,std::max(s.mapped,last)+1);
        if (lo>=hi) continue;
        uint32_t a=s.step==1 ? s.begin+lo-s.mapped : s.begin+s.mapped-(hi-1);
        uint32_t b=a+hi-lo;
        result.push_back({a,b,s.at(a),s.step});
    }
    return result;
}

struct ContextWindow { uint32_t start=0;std::string seq; };
struct TaskNeighborhood {
    const std::vector<Task> &tasks;
    std::vector<size_t> first,last;
    explicit TaskNeighborhood(const std::vector<Task> &input):tasks(input),first(input.size()),last(input.size()) {
        for (size_t i=0;i<tasks.size();) {
            size_t end=i+1;
            while (end<tasks.size() && tasks[end].contig==tasks[i].contig) {
                check(uint64_t(tasks[end-1].start)+tasks[end-1].seq.size()==tasks[end].start,
                      "noncontiguous input tasks in context window");
                ++end;
            }
            for (size_t j=i;j<end;++j) {first[j]=i;last[j]=end;}
            i=end;
        }
    }
    size_t at(size_t task,uint32_t position) const {
        return std::lower_bound(tasks.begin()+first[task],tasks.begin()+last[task],position,
            [](const Task &t,uint32_t p) {return uint64_t(t.start)+t.seq.size()<=p;})-tasks.begin();
    }
    ContextWindow window(size_t task,uint32_t coreBegin,uint32_t coreEnd,uint32_t flank) const {
        const auto &tail=tasks[last[task]-1];
        uint64_t contigEnd=uint64_t(tail.start)+tail.seq.size();
        check(contigEnd<=UINT32_MAX && coreBegin<=coreEnd && coreEnd<=contigEnd,
              "invalid context coordinates");
        uint32_t lo=std::max(tasks[first[task]].start,coreBegin>flank ? coreBegin-flank : 0u);
        uint32_t hi=uint32_t(std::min(contigEnd,uint64_t(coreEnd)+flank));
        ContextWindow result{lo,{}};result.seq.reserve(hi-lo);
        for (size_t i=at(task,lo);i<last[task] && tasks[i].start<hi;++i) {
            auto a=std::max(lo,tasks[i].start),b=uint32_t(std::min(uint64_t(hi),uint64_t(tasks[i].start)+tasks[i].seq.size()));
            result.seq.append(tasks[i].seq,a-tasks[i].start,b-a);
        }
        check(result.seq.size()==hi-lo,"incomplete member context");
        uint32_t a=coreBegin-lo,b=coreEnd-lo;
        for (uint32_t i=a;i<b;++i) if (!knownBase(result.seq[i])) return {};
        while (a && knownBase(result.seq[a-1])) --a;
        while (b<result.seq.size() && knownBase(result.seq[b])) ++b;
        result.start+=a;result.seq=result.seq.substr(a,b-a);
        return result;
    }
};

struct ContextStats {
    uint64_t stored_bases=0,duplicates=0,queries=0,query_bases=0,parents=0;
    uint64_t projected=0,rejected=0,recovered_bases=0,short_children=0,alignments=0,aligned_bases=0,exact_query_bases=0;
    double query_seconds=0,capture_seconds=0;
};
struct ContextJunction {
    uint32_t left,right,left_end,right_begin;
    bool left_reverse,right_reverse;
    bool operator==(const ContextJunction &b) const {
        return std::tie(left,right,left_end,right_begin,left_reverse,right_reverse)==
               std::tie(b.left,b.right,b.left_end,b.right_begin,b.left_reverse,b.right_reverse);
    }
};
struct ContextJunctionHash {
    size_t operator()(const ContextJunction &key) const {
        return mix((uint64_t(key.left)<<32)|key.right)^mix((uint64_t(key.left_end)<<32)|key.right_begin)^
               mix(uint64_t(key.left_reverse)*2+key.right_reverse);
    }
};
struct ObservedContexts {
    struct Entry {uint64_t contig;uint32_t start;std::vector<Match> pieces;};
    std::vector<Rep> dna;
    std::vector<Entry> entries;
    phmap::flat_hash_map<ContextJunction,uint32_t,ContextJunctionHash> junctions;
    Index position;
    SketchIndex sketch;
    RescueSeeds dense;
    Exact noExact; // Context DNA is not canonicalized or merged by sequence alone.
    ContextStats stats;

    static uint32_t flank(const Options &o) {
        return uint32_t(std::min<uint64_t>(2ULL*o.min_match,o.max_tile/3));
    }

    void capture(const std::vector<Task> &tasks,const detail::CandidateSketcher &sketcher,const Options &o) {
        const auto started=Clock::now();const auto begin=dna.size();
        TaskNeighborhood neighborhood(tasks);
        const Match *previous=nullptr;uint64_t contig=UINT64_MAX;uint32_t previousEnd=0;
        for (size_t ti=0;ti<tasks.size();++ti) {
            const auto &task=tasks[ti];
            if (task.contig!=contig) {previous=nullptr;contig=task.contig;}
            for (const auto &m:task.matches) {
                uint32_t center=task.start+m.qb;
                if (previous && previousEnd==center) {
                    ContextJunction key{previous->block,m.block,
                        previous->reverse ? previous->rb : previous->re,
                        m.reverse ? m.re : m.rb,previous->reverse,m.reverse};
                    bool continuous=key.left==key.right && key.left_reverse==key.right_reverse && key.left_end==key.right_begin;
                    if (!continuous) {
                        if (junctions.find(key)!=junctions.end()) ++stats.duplicates;
                        else {
                            auto view=neighborhood.window(ti,center,center,flank(o));
                            // Both observed flanks must exist. Never bridge an N/run or record end.
                            if (view.seq.size()>=o.min_match && view.start<center && uint64_t(view.start)+view.seq.size()>center) {
                                Entry entry{task.contig,view.start,{}};
                                const auto end=view.start+uint32_t(view.seq.size());
                                for (size_t j=neighborhood.at(ti,view.start);j<neighborhood.last[ti] && tasks[j].start<end;++j)
                                    for (auto p:tasks[j].matches) {
                                        p.qb+=tasks[j].start;p.qe+=tasks[j].start;
                                        Match child;
                                        if (cropContextMatch(p,view.start,end,child)) {
                                            child.qb-=view.start;child.qe-=view.start;
                                            entry.pieces.push_back(std::move(child));
                                        }
                                    }
                                if (!entry.pieces.empty()) {
                                    check(dna.size()<NONE,"too many observed contexts");
                                    junctions.emplace(key,uint32_t(dna.size()));
                                    stats.stored_bases+=view.seq.size();
                                    dna.push_back({std::move(view.seq),{},NONE});entries.push_back(std::move(entry));
                                }
                            }
                        }
                    }
                }
                previous=&m;previousEnd=task.start+m.qe;
            }
        }
        Index::Pending pending;position.prepare(pending,dna,begin,o);position.apply(pending,o);
        sketch.add(dna,begin,o,sketcher);dense.add(dna,begin,o);
        stats.capture_seconds+=elapsed(started);
    }

    void recover(std::vector<Task> &tasks,const std::vector<Rep> &reps,const Index &index,
                 const Exact &exact,const RescueSeeds &seeds,const SketchIndex &sketchIndex,
                 const detail::CandidateSketcher &sketcher,const Options &o,std::vector<SearchScratch> &scratch) {
        if (reps.empty()) return; // Only completed batches supply trusted historical targets.
        const auto started=Clock::now();TaskNeighborhood neighborhood(tasks);
        std::vector<ContextStats> counts(tasks.size());std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic,16)
        for (size_t ti=0;ti<tasks.size();++ti) try {
            auto &task=tasks[ti];auto &s=scratch[omp_get_thread_num()];auto &count=counts[ti];
            Work work;std::vector<Match> extra;
            auto core=[&](uint32_t lo,uint32_t hi) {
                auto view=neighborhood.window(ti,task.start+lo,task.start+hi,flank(o));
                if (view.seq.size()<o.min_match) return;
                const uint32_t begin=task.start+lo-view.start,end=task.start+hi-view.start;
                ++count.queries;count.query_bases+=view.seq.size();
                auto primary=searchWithRescue(view.seq,reps,index,exact,seeds,sketchIndex,sketcher,
                                             o,work,s,NONE,SearchMode::Path);
                for (const auto &parent:primary) {
                    ++count.parents;Match child;
                    if (cropContextMatch(parent,begin,end,child)) {
                        child.qb=view.start+child.qb-task.start;child.qe=view.start+child.qe-task.start;
                        extra.push_back(std::move(child));
                    }
                }
                if (dna.empty()) return;
                auto parents=searchWithRescue(view.seq,dna,position,noExact,dense,sketch,sketcher,
                                             o,work,s,NONE,SearchMode::Path);
                for (const auto &parent:parents) {
                    ++count.parents;
                    auto querySpans=contextCoreSpans(detail::alignmentSpans(parent.qb,parent.qe,parent.rb,parent.re,
                        parent.reverse,parse(parent.alignment.cigar),true),begin,end);
                    for (const auto &piece:entries[parent.block].pieces) {
                        auto repSpans=detail::alignmentSpans(piece.qb,piece.qe,piece.rb,piece.re,piece.reverse,
                                                            parse(piece.alignment.cigar),false);
                        auto p=detail::projectSpanOverlap(querySpans,repSpans);
                        if (!p.ok) continue;
                        ++count.projected;bool reverse=parent.reverse!=piece.reverse;
                        auto query=view.seq.substr(p.qb,p.qe-p.qb);
                        if (reverse) query=reverseComplement(query);
                        const auto &rep=reps[piece.block];
                        auto a=measuredAlign(rep.matching().substr(p.rb,p.re-p.rb),query,o,work);
                        if (!a.ok) {++count.rejected;continue;}
                        uint32_t gqb=0,gqe=query.size(),grb=p.rb,gre=p.re;
                        if (!guardTerminal(query,rep.matching(),gqb,gqe,grb,gre,a,o,work,true)) {++count.rejected;continue;}
                        uint32_t qb=reverse ? p.qe-gqe : p.qb+gqb,qe=reverse ? p.qe-gqb : p.qb+gqe;
                        auto direct=detail::alignmentSpans(qb,qe,grb,gre,reverse,parse(a.cigar),false);
                        if (!detail::agreesWithProjection(contextCoreSpans(querySpans,qb,qe),repSpans,direct)) {
                            ++count.rejected;continue;
                        }
                        encodeStoredReference(rep,query,gqb,grb,a);
                        extra.push_back({piece.block,qb+view.start-task.start,qe+view.start-task.start,
                                         grb,gre,reverse,std::move(a)});
                    }
                }
            };
            auto gap=[&](uint32_t lo,uint32_t hi) {
                if (lo==hi || (hi-lo>=o.min_match && lo!=0 && hi!=task.seq.size())) return;
                if (hi-lo<=flank(o)) core(lo,hi);
                else {
                    if (lo==0) core(lo,lo+flank(o));
                    if (hi==task.seq.size()) core(hi-flank(o),hi);
                }
            };
            uint32_t end=0;
            for (const auto &m:task.matches) {gap(end,m.qb);end=m.qe;}
            gap(end,uint32_t(task.seq.size()));
            extra=selectMatches(std::move(extra),nullptr,"context_overlap_rejected");
            for (auto &m:extra) {
                count.recovered_bases+=m.qe-m.qb;
                count.short_children+=std::min(m.qe-m.qb,m.re-m.rb)<o.min_match;
                task.matches.push_back(std::move(m));
            }
            std::sort(task.matches.begin(),task.matches.end(),[](const auto &a,const auto &b) {return a.qb<b.qb;});
            count.alignments=work.alignments;count.aligned_bases=work.aligned_bases;
            count.exact_query_bases=work.exact;
            work.exact=0; // Halo equality is search evidence, not original tile coverage.
            task.work+=work;
        } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
        for (const auto &error:errors) check(error.empty(),error);
        for (const auto &c:counts) {
            stats.queries+=c.queries;stats.query_bases+=c.query_bases;stats.parents+=c.parents;
            stats.projected+=c.projected;stats.rejected+=c.rejected;stats.recovered_bases+=c.recovered_bases;
            stats.short_children+=c.short_children;stats.alignments+=c.alignments;stats.aligned_bases+=c.aligned_bases;
            stats.exact_query_bases+=c.exact_query_bases;
        }
        stats.query_seconds+=elapsed(started);
    }
};
