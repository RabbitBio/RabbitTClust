void probeIntervals(const std::string &panelPath,const std::string &requestPath,
                    const std::string &outputPath,const Options &o) {
    check(!std::filesystem::exists(outputPath),"interval probe output exists");
    check(o.min_match>0 && o.k>0 && o.k<=31 && o.max_edits<=8192 &&
          std::isfinite(o.identity) && o.identity>0 && o.identity<=1 &&
          std::isfinite(o.terminal_identity) && o.terminal_identity>0 && o.terminal_identity<=1 &&
          !o.diagnose_search,"invalid interval probe options");
    auto panel=readFasta(panelPath,0);size_t bases=0;
    phmap::flat_hash_map<std::string,size_t> names;
    for(size_t i=0;i<panel.size();++i) {
        check(panel[i].seq.size()<=8192,"interval panel record too long");
        check(names.emplace(panel[i].name,i).second,"duplicate interval panel name");
        bases+=panel[i].seq.size();
    }
    check(bases<=64000000,"interval panel exceeds 64 Mb");
    auto sequence=[&](std::string_view name)->const std::string & {
        auto found=names.find(std::string(name));check(found!=names.end(),"missing interval sequence");
        return panel[found->second].seq;
    };
    std::ifstream input(requestPath);check(bool(input),"cannot read interval requests");
    std::string line;std::getline(input,line);
    check(line=="id\tquery\treference\tqb\tqe\trb\tre\treverse","invalid interval header");
    std::ofstream output(outputPath);check(bool(output),"cannot create interval output");
    output<<"id\tstatus\tqb\tqe\trb\tre\tstrand\tcigar\tedits\tdistance\tbudget\n";
    uint32_t requests=0;
    while(std::getline(input,line)) {
        check(++requests<=20000,"too many interval requests");auto f=tabFields<8>(line);
        const auto &original=sequence(f[1]), &r=sequence(f[2]);
        auto number=[&](size_t i){return parseNumber<uint32_t>(f[i]);};
        uint32_t qb=number(3),qe=number(4),rb=number(5),re=number(6);
        check(number(7)<=1 && qb<qe && qe<=original.size() && rb<re && re<=r.size(),"invalid interval bounds");
        bool reverse=number(7);auto q=reverse ? reverseComplement(original) : original;
        if(reverse){auto old=qb;qb=uint32_t(q.size())-qe;qe=uint32_t(q.size())-old;}
        auto budget=std::min(o.max_edits,uint32_t(std::floor((1-o.identity)*std::max(qe-qb,re-rb)+1e-9)));
        Work work;Alignment alignment;std::string status;
        if(std::min(qe-qb,re-rb)<o.min_match)status="interval_short";
        else {
            alignment=measuredAlign(r.substr(rb,re-rb),q.substr(qb,qe-qb),o,work);
            if(!alignment.ok)status="alignment_rejected";
            else if(!guardTerminal(q,r,qb,qe,rb,re,alignment,o,work))status="terminal_rejected";
            else status="aligned";
        }
        uint32_t fqb=reverse ? uint32_t(q.size())-qe : qb, fqe=reverse ? uint32_t(q.size())-qb : qe;
        output<<f[0]<<'\t'<<status<<'\t'<<fqb<<'\t'<<fqe<<'\t'<<rb<<'\t'<<re<<'\t'<<(reverse?'-':'+')<<'\t';
        if(status=="aligned") {
            auto rebuilt=reconstruct(r.substr(rb,re-rb),alignment.cigar,alignment.edits);
            if(reverse)rebuilt=reverseComplement(rebuilt);
            check(rebuilt==original.substr(fqb,fqe-fqb),"interval probe reconstruction failed");
            output<<alignment.cigar<<'\t'<<(alignment.edits.empty()?".":alignment.edits)<<'\t'<<alignment.distance;
        } else output<<".\t.\t.";
        output<<'\t'<<budget<<'\n';
    }
    check(input.eof(),"interval input read error");output.flush();check(bool(output),"interval output error");
}
