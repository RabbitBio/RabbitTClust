// Dense gap searches only. All modes use the same shortlist and one combined
// search (including its existing chain/alignment budget). P=0 is unlimited.
// expanded has the same maximum envelope as target, not the same actual work.
void buildDenseIndex(Index &index, const std::vector<Seed> &qseeds,
                     const RescueSeeds &cached, const std::vector<uint32_t> &targets,
                     const Options &o, Work &work, SearchTrace *trace = nullptr,
                     uint32_t lo = 0, uint32_t hi = 0) {
    check(targets.size() <= NONE, "too many dense targets");
    check(o.rescue_postings == "shared" || o.rescue_postings == "target" ||
          o.rescue_postings == "expanded", "invalid dense posting mode");
    const uint64_t cap = o.max_postings, expandedCap = cap * uint64_t(targets.size());
    const size_t selected = o.rescue_postings == "shared" ? 0 : o.rescue_postings == "target" ? 1 : 2;
    // Only the first entry of each query-key run is used. Counting all offered
    // positions gives exact counterfactual capacities without extra indexes.
    std::vector<uint64_t> offered(qseeds.size(), 0);
    auto uncapped = o; uncapped.max_postings = 0;
    for (auto id : targets) {
        check(id < cached.seeds.size(), "missing dense seed cache");
        const auto &rs = cached.seeds[id];
        uint64_t raw = 0, rawAnchors = 0, kept[3] = {}, anchors[3] = {}, keys = 0;
        size_t i = 0, j = 0;
        while (i < qseeds.size() && j < rs.size()) {
            if (qseeds[i].key < rs[j].key) { ++i; continue; }
            if (rs[j].key < qseeds[i].key) { ++j; continue; }
            auto key = rs[j].key;
            size_t qi = i, rj = j;
            while (i < qseeds.size() && qseeds[i].key == key) ++i;
            while (j < rs.size() && rs[j].key == key) ++j;
            uint64_t nq = i - qi, nr = j - rj;
            auto available = [&](uint64_t limit) {
                return cap ? std::min(nr, limit - std::min(limit, offered[qi])) : nr;
            };
            uint64_t n[3] = {available(cap), cap ? std::min(nr, cap) : nr,
                             available(expandedCap)};
            raw += nr; rawAnchors += nq * nr;
            for (size_t m = 0; m < 3; ++m) { kept[m] += n[m]; anchors[m] += nq * n[m]; }
            if (n[selected]) ++keys;
            for (uint64_t k = 0; k < n[selected]; ++k) {
                const auto &s = rs[rj + k];
                Index::put(index.shards[Index::shardFor(key)],
                           {key, id, (s.pos << 1) | uint32_t(s.reverse), 0}, uncapped);
            }
            offered[qi] += nr;
        }
        work.dense_postings_offered += raw;
        work.dense_postings_kept += kept[selected];
        work.dense_postings_shared += kept[0];
        work.dense_postings_target += kept[1];
        work.dense_postings_expanded += kept[2];
        work.dense_anchors_offered += rawAnchors;
        work.dense_anchors_kept += anchors[selected];
        work.dense_targets_competed += kept[1] > kept[0];
        work.dense_targets_hidden += kept[1] && !kept[0];
        if (trace) {
            // For these capacity events support=postings, rank=potential
            // query-position x target-position anchors (not chain support).
            trace->event("rescue_capacity_raw", lo, hi, id, 0, 0, false, ".", raw, rawAnchors);
            const char *names[] = {"rescue_capacity_shared", "rescue_capacity_target", "rescue_capacity_expanded"};
            for (size_t m = 0; m < 3; ++m)
                trace->event(names[m], lo, hi, id, 0, 0, false, ".", kept[m], anchors[m]);
            trace->event("rescue_capacity_kept", lo, hi, id, 0, 0, false, ".", kept[selected], anchors[selected]);
            trace->event("rescue_capacity_keys", lo, hi, id, 0, 0, false, ".", keys);
        }
    }
}
