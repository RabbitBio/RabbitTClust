// Graph-independent original-coordinate agreement on identical ACGT pairs.
// Each input base belongs to at most one column in each graph. Repeated copies
// remain separate occurrences. No homology is inferred outside encoded columns.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>

using I = int64_t;
struct Run { I lo, hi, sign, offset; };
struct Record { std::vector<Run> runs; std::vector<I> prefix_hi; };
struct Graph { std::string name; std::vector<Record> records; };
void require(bool yes, const std::string& text) { if (!yes) throw std::runtime_error(text); }
uint64_t number(std::istream& f) { uint64_t n; f.read(reinterpret_cast<char*>(&n), 8); require(bool(f), "truncated binary"); return n; }
std::string bytes(std::istream& f, size_t n) { std::string s(n, '\0'); f.read(&s[0], n); require(bool(f), "truncated string"); return s; }

Graph load(const std::string& name, const std::string& file,
           const std::vector<std::string>& names, const std::vector<std::string>& seqs) {
    std::ifstream f(file, std::ios::binary);
    require(bool(f), "cannot read "+file);
    require(bytes(f, 8) == "BGCRUN01", "invalid binary magic");
    require(number(f) == names.size(), "record count differs");
    Graph g{name, std::vector<Record>(names.size())};
    std::map<std::string, size_t> ids;
    for (size_t i=0; i<names.size(); ++i) ids[names[i]]=i;
    std::vector<bool> seen(names.size());
    for (size_t i=0; i<names.size(); ++i) {
        auto len=number(f); require(len < 100000, "invalid name length");
        auto nm=bytes(f,len); require(ids.count(nm), "unexpected record"); auto id=ids.at(nm);
        require(!seen[id], "duplicate record"); seen[id]=true;
        require(number(f) == seqs[id].size(), "length differs");
        auto n=number(f); require(n <= seqs[id].size(), "too many runs");
        auto& r=g.records[id]; r.runs.resize(n);
        f.read(reinterpret_cast<char*>(r.runs.data()), n*sizeof(Run)); require(bool(f), "truncated runs");
        std::vector<std::pair<I,I>> spans;
        for (auto v:r.runs) {
            require(v.lo >= 0 && v.lo < v.hi && (v.sign==1 || v.sign==-1), "invalid run");
            I a=v.sign==1?v.lo+v.offset:v.offset-v.hi+1;
            I b=v.sign==1?v.hi+v.offset:v.offset-v.lo+1;
            require(a>=0 && a<b && b<=I(seqs[id].size()), "run outside sequence"); spans.emplace_back(a,b);
        }
        std::sort(spans.begin(),spans.end());
        for(size_t j=1;j<spans.size();++j) require(spans[j-1].second<=spans[j].first, "one base assigned multiple columns");
        std::sort(r.runs.begin(),r.runs.end(),[](Run a,Run b){ return std::tie(a.lo,a.hi,a.sign,a.offset)<std::tie(b.lo,b.hi,b.sign,b.offset); });
        I high=0; for(auto v:r.runs) { high=std::max(high,v.hi); r.prefix_hi.push_back(high); }
    }
    require(f.peek()==std::char_traits<char>::eof(), "trailing binary bytes");
    return g;
}

std::vector<Run> relations(const Record& a, const Record& b) {
    std::vector<Run> out;
    for (auto x:a.runs) {
        auto j=std::upper_bound(b.prefix_hi.begin(),b.prefix_hi.end(),x.lo)-b.prefix_hi.begin();
        for (;j<I(b.runs.size()) && b.runs[j].lo<x.hi;++j) {
            auto y=b.runs[j]; auto lo=std::max(x.lo,y.lo), hi=std::min(x.hi,y.hi);
            if(lo>=hi)continue;
            I s=x.sign*y.sign, off=y.offset-s*x.offset;
            out.push_back({x.sign==1?lo+x.offset:x.offset-hi+1,
                           x.sign==1?hi+x.offset:x.offset-lo+1,s,off});
        }
    }
    std::sort(out.begin(),out.end(),[](Run a,Run b){return std::tie(a.sign,a.offset,a.lo,a.hi)<std::tie(b.sign,b.offset,b.lo,b.hi);});
    size_t used=0;
    for(auto x:out) {
        if(used && out[used-1].sign==x.sign && out[used-1].offset==x.offset && x.lo<=out[used-1].hi)
            out[used-1].hi=std::max(out[used-1].hi,x.hi);
        else out[used++]=x;
    }
    out.resize(used); return out;
}

I matches(Run r, const std::string& a, const std::string& b) {
    I count=0;
    if(r.sign==1) {
        for(I i=r.lo;i<r.hi;++i) {
            auto c=a[i]; count += (c=='A'||c=='C'||c=='G'||c=='T') && c==b[i+r.offset];
        }
    } else {
        for(I i=r.lo;i<r.hi;++i) {
            auto c=a[i], d=b[r.offset-i];
            count += (c=='A'&&d=='T')||(c=='C'&&d=='G')||(c=='G'&&d=='C')||(c=='T'&&d=='A');
        }
    }
    return count;
}

I intersection(const std::vector<Run>& aa, const std::vector<Run>& bb,
               const std::string& a, const std::string& b) {
    size_t i=0,j=0; I count=0;
    while(i<aa.size() && j<bb.size()) {
        auto x=aa[i],y=bb[j];
        if(std::tie(x.sign,x.offset)<std::tie(y.sign,y.offset)) { ++i; continue; }
        if(std::tie(y.sign,y.offset)<std::tie(x.sign,x.offset)) { ++j; continue; }
        I lo=std::max(x.lo,y.lo),hi=std::min(x.hi,y.hi);
        if(lo<hi) count+=matches({lo,hi,x.sign,x.offset},a,b);
        if(x.hi<=y.hi)++i;
        if(y.hi<=x.hi)++j;
    }
    // Opposite-slope diagonals can geometrically intersect at one coordinate
    // pair, but cannot BOTH encode identical strand-normalized ACGT there:
    // no ACGT letter equals its complement. Thus those points contribute zero.
    return count;
}

int main(int argc,char**argv) {
    try {
        require(argc>=6,"usage: coordinate_compare input.fa output.tsv threads name=coordinates.bin name2=coordinates2.bin ...");
        const uint16_t endian=1; require(*reinterpret_cast<const char*>(&endian)==1,"binary format requires little endian");
        static_assert(sizeof(Run)==32,"run layout");
        std::ifstream fasta(argv[1]); require(bool(fasta),"cannot read FASTA");
        std::vector<std::string> names,seqs; std::string line;
        while(std::getline(fasta,line)) {
            if(!line.empty() && line.back()=='\r')line.pop_back();
            if(line.empty())continue;
            if(line[0]=='>') { names.push_back(line.substr(1));seqs.emplace_back(); }
            else {require(!seqs.empty(),"sequence without name");seqs.back()+=line;}
        }
        require(names.size()>1,"need at least two records");
        std::vector<Graph> graphs;
        for(int k=4;k<argc;++k) {
            std::string arg=argv[k]; auto eq=arg.find('=');require(eq!=std::string::npos,"missing graph name");
            graphs.push_back(load(arg.substr(0,eq),arg.substr(eq+1),names,seqs));
            std::cerr<<"loaded "<<graphs.back().name<<"\n";
        }
        const size_t ng=graphs.size();
        std::vector<std::pair<size_t,size_t>> pairs;
        for(size_t a=0;a<names.size();++a)for(size_t b=a+1;b<names.size();++b)pairs.emplace_back(a,b);
        std::vector<std::vector<I>> rows(pairs.size());
        int completed=0; omp_set_num_threads(std::stoi(argv[3]));
        #pragma omp parallel for schedule(dynamic,1)
        for(size_t p=0;p<pairs.size();++p) {
            auto a=pairs[p].first,b=pairs[p].second;
            std::vector<std::vector<Run>> rels; auto& row=rows[p];
            for(auto& g:graphs) {
                rels.push_back(relations(g.records[a],g.records[b]));
                I count=0;for(auto r:rels.back())count+=matches(r,seqs[a],seqs[b]);row.push_back(count);
            }
            for(size_t i=0;i<ng;++i)for(size_t j=i+1;j<ng;++j)
                row.push_back(intersection(rels[i],rels[j],seqs[a],seqs[b]));
            #pragma omp critical
            { ++completed;if(completed%500==0)std::cerr<<"evaluated "<<completed<<" / "<<pairs.size()<<" pairs\n"; }
        }
        std::ofstream out(argv[2]); require(bool(out),"cannot write TSV");
        out<<"first\tsecond";
        for(auto&g:graphs)out<<"\t"<<g.name;
        for(size_t i=0;i<ng;++i)for(size_t j=i+1;j<ng;++j)out<<"\t"<<graphs[i].name<<"&"<<graphs[j].name;
        out<<"\n";
        for(size_t p=0;p<pairs.size();++p){out<<names[pairs[p].first]<<'\t'<<names[pairs[p].second];for(auto n:rows[p])out<<'\t'<<n;out<<'\n';}
    } catch(const std::exception&e) {std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}
}
