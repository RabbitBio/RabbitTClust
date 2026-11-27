// Offline diagnostic API. It deliberately shares measuredAlign, guardTerminal,
// alignmentSpans and projectSpanOverlap with the builder, but has no graph output.
void probeBridges(const std::string &panelPath, const std::string &requestPath,
                  const std::string &outputPath, const Options &o) {
    check(!std::filesystem::exists(outputPath), "bridge output exists");
    check(o.min_match > 0 && o.k > 0 && o.k <= 31 && o.max_edits <= 8192 &&
          std::isfinite(o.identity) && o.identity > 0 && o.identity <= 1 &&
          std::isfinite(o.terminal_identity) && o.terminal_identity > 0 &&
          o.terminal_identity <= 1 && !o.diagnose_search, "invalid bridge options");
    auto panel = readFasta(panelPath, 0);
    phmap::flat_hash_map<std::string, size_t> names;
    size_t bases = 0;
    for (size_t i = 0; i < panel.size(); ++i) {
        check(panel[i].seq.size() <= 8192, "bridge panel fragment exceeds 8192 bp");
        check(names.emplace(panel[i].name, i).second, "duplicate bridge panel name");
        bases += panel[i].seq.size();
    }
    check(bases <= 32000000, "bridge panel exceeds 32 Mb");
    auto sequence = [&](std::string_view name) -> const std::string & {
        auto found = names.find(std::string(name));
        check(found != names.end(), "bridge sequence missing");
        return panel[found->second].seq;
    };
    std::ifstream input(requestPath);
    check(bool(input), "cannot read bridge requests");
    std::string line;
    std::getline(input, line);
    check(line == "id\tquery\ta\taqb\taqe\tarb\tare\tastrand\tacigar\tb\tbqb\tbqe\tbrb\tbre\tbstrand\tbcigar", "invalid bridge header");
    std::ofstream out(outputPath);
    check(bool(out), "cannot create bridge output");
    out << "id\tstatus\ta\tb\treverse\tquery_overlap\tshared_query_columns\tprojected_ab\tprojected_ae\tprojected_bb\tprojected_be"
        << "\tbudget\tinitial_distance\tab\tae\tbb\tbe\tdistance\tidentity\tcigar\tedits\tterminal_trimmed\talignment_calls\tverified\n";
    uint64_t requests = 0;
    while (std::getline(input, line)) {
        check(++requests <= 1000000, "too many bridge requests");
        auto f = tabFields<16>(line);
        const auto &q = sequence(f[1]);
        const auto &a = sequence(f[2]);
        const auto &b = sequence(f[9]);
        struct Mapping { uint32_t qb, qe, rb, re; bool reverse; SliceRuns runs; };
        auto readMapping = [&](size_t start, const std::string &r) {
            Mapping m{parseNumber<uint32_t>(f[start]), parseNumber<uint32_t>(f[start+1]),
                      parseNumber<uint32_t>(f[start+2]), parseNumber<uint32_t>(f[start+3]),
                      f[start+4] == "-", parse(f[start+5])};
            check(f[start+4] == "+" || f[start+4] == "-", "invalid bridge strand");
            check(m.qb < m.qe && m.qe <= q.size() && m.rb < m.re && m.re <= r.size(),
                  "invalid source mapping interval");
            auto oriented = q.substr(m.qb, m.qe-m.qb);
            if (m.reverse) oriented = reverseComplement(oriented);
            uint32_t x = 0, y = m.rb, distance = 0;
            for (auto run : m.runs) {
                check((run.op == 'D' || run.n <= oriented.size()-x) &&
                      (run.op == 'I' || run.n <= m.re-y), "invalid source CIGAR consumption");
                if (run.op == '=' || run.op == 'X')
                    for (uint32_t j = 0; j < run.n; ++j)
                        check((oriented[x+j] == r[y+j]) == (run.op == '='), "source CIGAR disagrees with original bases");
                if (run.op != '=') distance += run.n;
                if (run.op != 'D') x += run.n;
                if (run.op != 'I') y += run.n;
            }
            check(x == oriented.size() && y == m.re, "source CIGAR incomplete");
            uint32_t budget = std::min(o.max_edits, uint32_t(std::floor((1-o.identity)*
                std::max(m.qe-m.qb, m.re-m.rb)+1e-9)));
            check(distance <= budget && std::min(m.qe-m.qb,m.re-m.rb) >= o.min_match,
                  "source mapping fails frozen length/edit acceptance");
            check(!detail::terminalBounds(m.runs,o.terminal_window,o.terminal_identity,o.k).changed,
                  "source mapping fails frozen terminal acceptance");
            return m;
        };
        auto am = readMapping(3, a), bm = readMapping(10, b);
        check(am.qb < bm.qe && bm.qb < am.qe, "nonoverlapping bridge mappings");
        auto as = detail::alignmentSpans(am.qb, am.qe, am.rb, am.re, am.reverse, am.runs, false);
        auto bs = detail::alignmentSpans(bm.qb, bm.qe, bm.rb, bm.re, bm.reverse, bm.runs, false);
        uint32_t shared = 0;
        for (size_t i = 0,j = 0; i < as.size() && j < bs.size();) {
            auto lo = std::max(as[i].begin,bs[j].begin), hi = std::min(as[i].end,bs[j].end);
            if (lo < hi) shared += hi-lo;
            if (as[i].end <= bs[j].end) ++i; else ++j;
        }
        auto p = detail::projectSpanOverlap(as, bs);
        bool reverse = am.reverse != bm.reverse;
        uint32_t budget = 0, ab = p.qb, ae = p.qe, bb = p.rb, be = p.re;
        Alignment result;
        Work work;
        std::string status, initialDistance = ".";
        if (!p.ok) status = "no_shared_aligned_columns";
        else if (std::min(p.qe-p.qb,p.re-p.rb) < o.min_match) status = "projected_too_short";
        else {
            auto query = a.substr(p.qb,p.qe-p.qb);
            if (reverse) query = reverseComplement(query);
            budget = std::min(o.max_edits, uint32_t(std::floor((1-o.identity)*
                std::max(p.qe-p.qb,p.re-p.rb)+1e-9)));
            result = measuredAlign(b.substr(p.rb,p.re-p.rb),query,o,work);
            if (!result.ok) status = "alignment_rejected";
            else {
                initialDistance = std::to_string(result.distance);
                uint32_t qb = 0, qe = uint32_t(query.size());
                if (!guardTerminal(query,b,qb,qe,bb,be,result,o,work,true))
                    status = "terminal_rejected";
                else {
                    ab = reverse ? p.qe-qe : p.qb+qb;
                    ae = reverse ? p.qe-qb : p.qb+qe;
                    status = f[2] == f[9] && !reverse && ab == bb && ae == be ? "reflexive" : "accepted";
                    auto reconstructed = reconstruct(b.substr(bb,be-bb),result.cigar,result.edits);
                    if (reverse) reconstructed = reverseComplement(reconstructed);
                    check(reconstructed == a.substr(ab,ae-ab), "direct bridge reconstruction failed");
                }
            }
        }
        bool ok = status == "accepted" || status == "reflexive";
        out << f[0] << '\t' << status << '\t' << f[2] << '\t' << f[9] << '\t' << reverse << '\t'
            << std::min(am.qe,bm.qe)-std::max(am.qb,bm.qb) << '\t' << shared << '\t'
            << p.qb << '\t' << p.qe << '\t' << p.rb << '\t' << p.re << '\t' << budget << '\t'
            << initialDistance << '\t' << ab << '\t' << ae << '\t' << bb << '\t' << be << '\t';
        if (ok) out << result.distance << '\t' << std::setprecision(12)
                    << 1-double(result.distance)/std::max(ae-ab,be-bb) << '\t' << result.cigar
                    << '\t' << (result.edits.empty() ? "." : result.edits);
        else out << ".\t.\t.\t.";
        out << '\t' << work.terminal_trimmed << '\t' << work.alignments << '\t' << ok << '\n';
    }
    check(input.eof(), "bridge request read failed");
    out.flush(); check(bool(out), "bridge result write failed");
    std::cerr << "[bridge-probe] requests=" << requests << " graph_updates=0\n";
}
