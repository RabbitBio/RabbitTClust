// Included inside rabbitgraph, sharing the checked native CIGAR reader/exporter.
// A block has two oriented exit ports. An edge is eligible only when *every*
// occurrence of both endpoints uses that edge (including reverse occurrences).
// Ends, alternatives, self-loops and deletion-only visits conservatively block
// a port. Closed components are left untouched. No sequence alignment is run.
void coalesce(const std::string &graph, const std::string &output, uint32_t threads) {
    namespace fs = std::filesystem;
    check(threads > 0 && threads <= 1024, "threads must be in 1..1024");
    check(fs::is_regular_file(fs::path(graph) / "metrics.tsv"), "source graph is incomplete");
    check(!fs::exists(output), "output already exists: " + output);
    auto started = Clock::now();
    omp_set_dynamic(0);
    omp_set_num_threads(int(threads));
    std::vector<Rep> old;
    struct Block { uint32_t parent, lo, hi; };
    std::vector<Block> blocks;
    std::vector<uint64_t> offsets;
    GzIn input((fs::path(graph) / "blocks.fa.gz").string());
    std::string line, sequence;
    while (input.line(line)) {
        check(input.line(sequence), "missing block sequence");
        size_t p = line.find(" parent="), r = line.find(" range="), c = line.find(':', r);
        check(line.rfind(">b", 0) == 0 && p != std::string::npos &&
              r != std::string::npos && c != std::string::npos && p < r, "invalid block header");
        std::string_view h(line);
        check(parseNumber<uint64_t>(h.substr(2, p-2)) == blocks.size(), "nonconsecutive block ID");
        auto parent = parseNumber<uint32_t>(h.substr(p+8, r-p-8));
        auto lo = parseNumber<uint32_t>(h.substr(r+7, c-r-7));
        auto hi = parseNumber<uint32_t>(h.substr(c+1));
        if (parent == old.size()) {
            offsets.push_back(blocks.size());
            old.push_back({"", {0}, NONE});
        }
        check(!old.empty() && parent+uint64_t(1) == old.size(), "nonconsecutive parent ID");
        check(lo == old.back().seq.size() && hi > lo && hi-lo == sequence.size(), "invalid block range");
        for (char b : sequence) complement(b);
        old.back().seq += sequence;
        old.back().cuts.push_back(hi);
        blocks.push_back({parent, lo, hi});
    }
    check(!blocks.empty() && blocks.size() < UINT32_MAX/2, "invalid block count");
    std::vector<ContigInfo> contigs;
    std::ifstream metadata(fs::path(graph) / "contigs.tsv");
    std::getline(metadata, line);
    check(line == "contig\tgenome\tname\tlength\tfnv1a64", "invalid contig header");
    uint64_t inputBases = 0, genomes = 0;
    while (std::getline(metadata, line)) {
        auto row = tabFields<5>(line);
        check(parseNumber<uint64_t>(row[0]) == contigs.size(), "nonconsecutive contig ID");
        auto length = parseNumber<uint64_t>(row[3]);
        check(length > 0, "empty contig");
        contigs.push_back({length, parseNumber<uint64_t>(row[4])});
        inputBases += length;
        genomes = std::max(genomes, parseNumber<uint64_t>(row[1])+1);
    }
    check(metadata.eof() && !contigs.empty(), "invalid contig metadata");
    // Stream actual occurrences, not just graph edges or sets of sample IDs.
    // These checks retain multiplicity and prevent pairing different copies.
    auto scan = [&](auto visit, auto deleted) {
        GzIn intervals((fs::path(graph) / "intervals.tsv.gz").string());
        uint64_t current = UINT64_MAX, position = 0;
        while (intervals.line(line)) {
            auto row = tabFields<9>(line);
            auto contig = parseNumber<uint64_t>(row[0]);
            auto start = parseNumber<uint32_t>(row[1]), end = parseNumber<uint32_t>(row[2]);
            auto parent = parseNumber<uint32_t>(row[3]);
            auto rb = parseNumber<uint32_t>(row[4]), re = parseNumber<uint32_t>(row[5]);
            check(contig < contigs.size() && parent < old.size() && start < end &&
                  end <= contigs[contig].length && rb < re && re <= old[parent].seq.size(), "invalid interval");
            check(row[6] == "+" || row[6] == "-", "invalid strand");
            if (contig != current) {
                check(current == UINT64_MAX ? contig == 0 :
                      contig == current+1 && position == contigs[current].length, "invalid path order");
                current = contig; position = 0;
            }
            check(start == position, "noncontiguous path");
            bool reverse = row[6] == "-";
            auto slices = splitOccurrence(old[parent], rb, re, parse(row[7]),
                                          row[8] == "." ? std::string_view{} : row[8]);
            if (reverse) std::reverse(slices.begin(), slices.end());
            for (auto &slice : slices) {
                uint32_t block = uint32_t(offsets[parent] + slice.child);
                if (!slice.qsize) { deleted(block); continue; }
                visit(contig, uint32_t(position), block, reverse, slice);
                position += slice.qsize;
            }
            check(position == end, "split query consumption mismatch");
        }
        check(current+1 == contigs.size() && position == contigs.back().length, "incomplete paths");
    };
    constexpr uint32_t UNKNOWN = UINT32_MAX, STOP = UINT32_MAX-1;
    std::vector<uint32_t> next(2*blocks.size(), UNKNOWN);
    std::vector<bool> blocked(blocks.size(), false);
    std::vector<uint64_t> visits(blocks.size(), 0);
    uint32_t previous = STOP;
    uint64_t current = UINT64_MAX, originalOccurrences = 0;
    auto observe = [&](uint32_t a, uint32_t b) {
        if (next[a] == UNKNOWN) next[a] = b;
        else if (next[a] != b) next[a] = STOP;
    };
    scan([&](uint64_t contig, uint32_t, uint32_t block, bool reverse, const Slice &) {
        uint32_t port = 2*block + reverse;
        if (contig != current) {
            if (previous != STOP) observe(previous, STOP);
            observe(port^1, STOP);
            current = contig;
        } else {
            observe(previous, port);
            observe(port^1, previous^1);
        }
        previous = port;
        ++visits[block]; ++originalOccurrences;
    }, [&](uint32_t block) { blocked[block] = true; });
    if (previous != STOP) observe(previous, STOP);
    auto neighbor = [&](uint32_t port) -> uint32_t {
        uint32_t to = next[port];
        if (to >= STOP || to/2 == port/2 || blocked[port/2] || blocked[to/2] ||
            next[to^1] != (port^1) || visits[port/2] != visits[to/2]) return STOP;
        return to;
    };
    struct Placement { uint32_t block = NONE, lo = 0, hi = 0; bool reverse = false; };
    std::vector<Placement> placements(blocks.size());
    std::vector<Rep> merged;
    uint64_t cyclicBlocks = 0;
    auto chain = [&](uint32_t port) {
        uint32_t id = uint32_t(merged.size());
        merged.push_back({"", {0}, NONE});
        while (port != STOP) {
            uint32_t b = port/2;
            check(placements[b].block == NONE, "coalescing cycle");
            const auto &source = blocks[b];
            auto fragment = old[source.parent].seq.substr(source.lo, source.hi-source.lo);
            if (port & 1) fragment = reverseComplement(fragment);
            auto &rep = merged.back();
            check(rep.seq.size()+fragment.size() < UINT32_MAX, "merged block exceeds coordinate limit");
            uint32_t lo = uint32_t(rep.seq.size());
            rep.seq += fragment;
            placements[b] = {id, lo, uint32_t(rep.seq.size()), bool(port & 1)};
            port = neighbor(port);
        }
        merged.back().cuts.push_back(uint32_t(merged.back().seq.size()));
    };
    for (uint32_t b = 0; b < blocks.size(); ++b) {
        if (placements[b].block != NONE) continue;
        if (neighbor(2*b+1) == STOP) chain(2*b);
        else if (neighbor(2*b) == STOP) chain(2*b+1);
    }
    // Remaining components have no endpoint. Leave every cyclic block alone.
    for (uint32_t b = 0; b < blocks.size(); ++b) if (placements[b].block == NONE) {
        ++cyclicBlocks;
        auto source = blocks[b];
        auto s = old[source.parent].seq.substr(source.lo, source.hi-source.lo);
        placements[b] = {uint32_t(merged.size()), 0, uint32_t(s.size()), false};
        merged.push_back({std::move(s), {0, source.hi-source.lo}, NONE});
    }
    // Storage parents are NOT homology blocks. Pack physical blocks along
    // former parent boundaries to retain compact interval encoding. Cuts remain
    // explicit, even at branching joins. This relabels columns, never merges
    // blocks or pairs positions. Prefer joins used by many occurrences.
    struct PackingEdge { uint64_t weight; uint32_t a, b; };
    std::vector<PackingEdge> packingEdges;
    for (uint32_t b = 1; b < blocks.size(); ++b) {
        if (blocks[b-1].parent != blocks[b].parent) continue;
        const auto &a = placements[b-1], &c = placements[b];
        if (a.block == c.block) continue;
        if ((a.reverse ? a.lo == 0 : a.hi == merged[a.block].seq.size()) &&
            (c.reverse ? c.hi == merged[c.block].seq.size() : c.lo == 0))
            packingEdges.push_back({std::min(visits[b-1], visits[b]), 2*a.block+a.reverse, 2*c.block+c.reverse});
    }
    std::sort(packingEdges.begin(), packingEdges.end(), [](const PackingEdge &a, const PackingEdge &b) {
        if (a.weight != b.weight) return a.weight > b.weight;
        return std::tie(a.a, a.b) < std::tie(b.a, b.b);
    });
    std::vector<uint32_t> packNext(2*merged.size(), STOP), roots(merged.size());
    std::iota(roots.begin(), roots.end(), uint32_t(0));
    auto rootOf = [&](uint32_t b) { while (roots[b] != b) { roots[b] = roots[roots[b]]; b = roots[b]; } return b; };
    for (const auto &edge : packingEdges) {
        uint32_t ra = rootOf(edge.a/2), rb = rootOf(edge.b/2);
        if (ra == rb || packNext[edge.a] != STOP || packNext[edge.b^1] != STOP) continue;
        packNext[edge.a] = edge.b; packNext[edge.b^1] = edge.a^1; roots[ra] = rb;
    }
    struct Packed { uint32_t parent = NONE, physical = NONE, lo = 0, hi = 0; bool reverse = false; };
    std::vector<Packed> packed(merged.size());
    std::vector<Rep> storage;
    uint32_t physicalCount = 0;
    auto packChain = [&](uint32_t port) {
        uint32_t parent = uint32_t(storage.size());
        storage.push_back({"", {0}, NONE});
        while (port != STOP) {
            uint32_t b = port/2; check(packed[b].parent == NONE, "packing cycle");
            auto &rep = storage.back(); auto s = merged[b].seq;
            if (port & 1) s = reverseComplement(s);
            check(rep.seq.size()+s.size() < UINT32_MAX, "packed parent exceeds coordinate limit");
            uint32_t lo = uint32_t(rep.seq.size()); rep.seq += s;
            uint32_t hi = uint32_t(rep.seq.size()); rep.cuts.push_back(hi);
            packed[b] = {parent, physicalCount++, lo, hi, bool(port & 1)};
            port = packNext[port];
        }
    };
    for (uint32_t b = 0; b < merged.size(); ++b) if (packed[b].parent == NONE) {
        if (packNext[2*b+1] == STOP) packChain(2*b);
        else if (packNext[2*b] == STOP) packChain(2*b+1);
    }
    check(physicalCount == merged.size(), "unpacked blocks");
    std::vector<uint32_t> physicalOfOld(blocks.size());
    for (uint32_t b = 0; b < blocks.size(); ++b) {
        auto &m = placements[b]; const auto &p = packed[m.block];
        physicalOfOld[b] = p.physical;
        auto lo = p.reverse ? p.hi-m.hi : p.lo+m.lo;
        auto hi = p.reverse ? p.hi-m.lo : p.lo+m.hi;
        m = {p.parent, lo, hi, m.reverse != p.reverse};
    }
    merged = std::move(storage);
    double topologySeconds = elapsed(started);
    fs::create_directories(output);
    auto destination = [&](const char *name) { return (fs::path(output)/name).string(); };
    for (auto name : {"contigs.tsv", "manifest.tsv", "sequence_sources.tsv", "input_files.tsv", "sketch.tsv"})
        if (fs::is_regular_file(fs::path(graph)/name)) fs::copy_file(fs::path(graph)/name, destination(name));
    fs::copy_file(fs::path(graph)/"metrics.tsv", destination("source_metrics.tsv"));
    GzOut certificate(destination("coalescing_map.tsv.gz"));
    certificate.put("old_block\told_parent\told_start\told_end\tnew_block\tnew_parent\tnew_start\tnew_end\tstrand\n");
    for (uint32_t b = 0; b < blocks.size(); ++b) {
        const auto &a = blocks[b]; const auto &m = placements[b];
        std::string row;
        for (uint64_t n : {uint64_t(b), uint64_t(a.parent), uint64_t(a.lo), uint64_t(a.hi),
                           uint64_t(physicalOfOld[b]), uint64_t(m.block), uint64_t(m.lo), uint64_t(m.hi)}) appendField(row, n);
        row += m.reverse ? "-\n" : "+\n";
        certificate.put(row);
    }
    certificate.close();
    GzOut fasta(destination("blocks.fa.gz"));
    uint64_t representativeBases = 0;
    uint32_t outputBlock = 0;
    for (uint32_t b = 0; b < merged.size(); ++b) {
        const auto &r = merged[b];
        for (size_t j = 1; j < r.cuts.size(); ++j) {
            uint32_t lo = r.cuts[j-1], hi = r.cuts[j];
            fasta.put(">b"+std::to_string(outputBlock++)+" parent="+std::to_string(b)+" range="+
                      std::to_string(lo)+":"+std::to_string(hi)+"\n"+r.seq.substr(lo, hi-lo)+"\n");
        }
        representativeBases += r.seq.size();
    }
    fasta.close();
    GzOut out(destination("intervals.tsv.gz"));
    struct Pending {
        uint64_t contig = UINT64_MAX;
        uint32_t block = NONE, start = 0, end = 0, lo = 0, hi = 0;
        bool reverse = false;
        std::vector<Slice> pieces;
    } pending;
    uint64_t written = 0;
    auto flush = [&]() {
        if (pending.block == NONE) return;
        const auto &cuts = merged[pending.block].cuts;
        check(std::binary_search(cuts.begin(), cuts.end(), pending.lo) &&
              std::binary_search(cuts.begin(), cuts.end(), pending.hi), "incomplete physical block occurrence");
        if (pending.reverse) std::reverse(pending.pieces.begin(), pending.pieces.end());
        SliceRuns runs; std::string edits;
        for (const auto &piece : pending.pieces) {
            for (auto run : piece.runs) addRun(runs, run.op, run.n);
            edits += piece.edits;
        }
        std::string row;
        appendField(row, pending.contig); appendField(row, pending.start); appendField(row, pending.end);
        appendField(row, pending.block); appendField(row, pending.lo); appendField(row, pending.hi);
        row += pending.reverse ? "-\t" : "+\t";
        row += cigarOf(runs); row += '\t'; row += edits.empty() ? "." : edits; row += '\n';
        out.put(row); ++written;
        pending = Pending{};
    };
    scan([&](uint64_t contig, uint32_t start, uint32_t block, bool reverse, Slice &slice) {
        const auto &m = placements[block];
        bool strand = reverse != m.reverse;
        if (m.reverse) {
            std::reverse(slice.runs.begin(), slice.runs.begin()+slice.runs.count);
            slice.edits = reverseComplement(slice.edits);
        }
        bool adjacent = pending.block == m.block && pending.contig == contig &&
                        pending.reverse == strand && pending.end == start &&
                        (strand ? m.hi == pending.lo : m.lo == pending.hi);
        if (!adjacent) {
            flush();
            pending.contig = contig; pending.block = m.block;
            pending.start = start; pending.lo = m.lo; pending.hi = m.hi; pending.reverse = strand;
        } else { pending.lo = std::min(pending.lo, m.lo); pending.hi = std::max(pending.hi, m.hi); }
        pending.end = start+slice.qsize;
        pending.pieces.push_back(std::move(slice));
    }, [](uint32_t) {});
    flush(); out.close();
    double rewriteSeconds = elapsed(started)-topologySeconds;
    Options o; o.output = output; o.threads = threads; o.compact_paths = true;
    o.input_unit = "file";
    o.representative_consensus = false; // Read source semantics, not current build defaults.
    std::ifstream format(fs::path(graph)/"format.tsv");
    while (std::getline(format, line)) {
        if (line.rfind("input_unit\t", 0) == 0) o.input_unit = line.substr(11);
        if (line=="matching_reference\tsubstitution-consensus")o.representative_consensus=true;
    }
    std::vector<uint64_t> newOffsets(merged.size()+1);
    for (size_t i = 0; i < merged.size(); ++i) newOffsets[i+1] = newOffsets[i]+merged[i].cuts.size()-1;
    auto verifyStart = Clock::now();
    auto count = exportPaths(merged, newOffsets, contigs, o);
    check(count >= written && count <= originalOccurrences, "coalesced occurrence count mismatch");
    double verificationSeconds = elapsed(verifyStart);
    writeFormat(o);
    struct rusage usage{}; getrusage(RUSAGE_SELF, &usage);
    std::ofstream metrics(destination("metrics.tsv"));
    metrics << std::setprecision(12) << "metric\tvalue\ngenomes\t" << genomes
            << "\ncontigs\t" << contigs.size() << "\ninput_bases\t" << inputBases
            << "\nblocks\t" << physicalCount << "\nrepresentatives\t" << merged.size()
            << "\nrepresentative_bases\t" << representativeBases << "\noccurrences\t" << count
            << "\ninterval_occurrences\t" << written << "\nmaterialized_occurrences\t0\ncompact_paths\t1"
            << "\ncoalescing_only\t1\nverified\t1\nsource_blocks\t" << blocks.size()
            << "\nsource_occurrences\t" << originalOccurrences << "\ncyclic_blocks_retained\t" << cyclicBlocks
            << "\nthreads\t" << threads << "\ntopology_seconds\t" << topologySeconds
            << "\nrewrite_seconds\t" << rewriteSeconds << "\nverification_seconds\t" << verificationSeconds
            << "\nwall_seconds\t" << elapsed(started) << "\nmax_rss_kib\t" << usage.ru_maxrss
            << "\ninput_unit_records\t" << (o.input_unit == "record") << '\n';
    metrics.flush(); check(bool(metrics), "coalescing metrics write failed");
    std::cerr << "[block-graph] coalesced blocks=" << blocks.size() << "->" << physicalCount
              << " occurrences=" << originalOccurrences << "->" << count << " seconds=" << elapsed(started) << '\n';
}
