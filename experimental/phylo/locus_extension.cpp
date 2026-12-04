// Experimental paired-flank DNA loci. No taxonomy/reference-tree input.
// Exact seeds only locate intervals; the interior still needs direct alignment.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <omp.h>
#include <zlib.h>
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)
namespace py = pybind11;
namespace {
int base(char c) {
    switch(c) { case 'A':case 'a':return 0;case 'C':case 'c':return 1;
        case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1; }
}
uint64_t mix(uint64_t v) {
    v^=v>>30;v*=0xbf58476d1ce4e5b9ULL;v^=v>>27;v*=0x94d049bb133111ebULL;return v^(v>>31);
}
std::string rc(const std::string& s) {
    std::string out(s.size(),'N');
    for(size_t j=0;j<s.size();++j) { int b=base(s[j]);if(b>=0)out[s.size()-1-j]="TGCA"[b]; }
    return out;
}
struct Record { std::string name,seq; };
std::vector<Record> read(const std::string& path) {
    gzFile f=gzopen(path.c_str(),"rb");if(!f)throw std::runtime_error("Cannot open FASTA: "+path);
    kseq_t* s=kseq_init(f);std::vector<Record> out;std::unordered_set<std::string> seen;
    int status;
    try {
        while((status=kseq_read(s))>=0) {
            std::string name(s->name.s,s->name.l);
            if(!seen.insert(name).second)throw std::runtime_error("Duplicate contig: "+name);
            std::string seq(s->seq.s,s->seq.l);
            for(char& c:seq)c=std::toupper(static_cast<unsigned char>(c));
            out.push_back({name,std::move(seq)});
        }
        if(status < -1 || out.empty())throw std::runtime_error("Malformed/empty FASTA: "+path);
    } catch(...) { kseq_destroy(s);gzclose(f);throw; }
    kseq_destroy(s);gzclose(f);return out;
}
// Exclusions use original forward, zero-based, half-open coordinates.
using Exclusion=std::tuple<std::string,uint32_t,uint32_t>;
using Blocks=std::unordered_map<std::string,std::vector<std::pair<uint32_t,uint32_t>>>;
Blocks blocks(const std::vector<Exclusion>& rows) {
    Blocks b;
    for(auto& r:rows) {
        if(std::get<1>(r)>=std::get<2>(r))throw std::invalid_argument("Invalid exclusion interval");
        b[std::get<0>(r)].emplace_back(std::get<1>(r),std::get<2>(r));
    }
    for(auto& item:b) {
        auto& v=item.second;std::sort(v.begin(),v.end());
        std::vector<std::pair<uint32_t,uint32_t>> merged;
        for(auto x:v) {
            if(!merged.empty()&&x.first<=merged.back().second)merged.back().second=std::max(x.second,merged.back().second);
            else merged.push_back(x);
        }
        v.swap(merged);
    }
    return b;
}
bool overlaps(const Blocks& b,const std::string& c,uint32_t a,uint32_t z) {
    auto it=b.find(c);if(it==b.end())return false;
    const auto& v=it->second;
    auto p=std::lower_bound(v.begin(),v.end(),a,[](const auto& x,uint32_t a){return x.second<=a;});
    return p!=v.end() && p->first<z;
}
std::pair<uint32_t,bool> encode(const std::string& s) {
    uint32_t f=0,r=0;int k=s.size();
    for(int j=0;j<k;++j) {
        int b=base(s[j]);if(b<0)throw std::invalid_argument("Invalid flank DNA");
        f=(f<<2)|b;r|=uint32_t(3-b)<<(2*j);
    }
    return {std::min(f,r),f>r};
}
bool complex(const std::string& s) {
    std::array<int,4> n{};int previous=-1,run=0;
    for(char c:s) {
        int b=base(c);if(b<0)return false;
        ++n[b];run=b==previous?run+1:1;previous=b;if(run>=6)return false;
    }
    return std::count_if(n.begin(),n.end(),[](int v){return v>0;})>=3 &&
        *std::max_element(n.begin(),n.end())*10<=int(s.size())*7;
}
struct Candidate {
    int sample;std::string contig,sequence;uint32_t start,length,left,right;bool lr,rr;uint64_t rank;
};
// candidate, contig, full span start/end, contig length, reverse relative to source
using Hit=std::tuple<int,std::string,uint32_t,uint32_t,uint32_t,bool>;
struct Position { uint32_t contig=0,pos=0;uint8_t count=0;bool reverse=false; };

py::dict discover(const std::vector<std::string>& paths,const std::vector<std::vector<Exclusion>>& excluded,
        const std::vector<int>& sources,int k,int interior,int stride,int per_source,int threads) {
    if(paths.empty()||paths.size()!=excluded.size()||sources.empty()||k<7||k>15||k%2==0||
        interior<32||interior>4096||stride<interior+2*k||per_source<1||threads<1)
        throw std::invalid_argument("Invalid paired-flank discovery arguments (odd k required)");
    std::unordered_set<int> source_set;
    for(int s:sources)if(s<0||s>=int(paths.size())||!source_set.insert(s).second)
        throw std::invalid_argument("Invalid/duplicate source sample");
    std::vector<Blocks> masks;for(auto& e:excluded)masks.push_back(blocks(e));
    std::vector<std::vector<Candidate>> pools(sources.size());std::vector<std::string> errors(paths.size());
    uint64_t generated=0,bases=0,ambiguous=0,masked=0,discordant=0;
    std::vector<Candidate> candidates;
    std::vector<std::vector<Hit>> hits(paths.size());
    size_t anchor_count=0;
    {
        py::gil_scoped_release release;
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for(size_t si=0;si<sources.size();++si) {
            int sample=sources[si];
            try {
                auto records=read(paths[sample]);auto& pool=pools[si];
                for(auto& rec:records) for(size_t a=0;a+interior+2*k<=rec.seq.size();a+=stride) {
                    uint32_t z=a+interior+2*k;
                    if(overlaps(masks[sample],rec.name,a,z))continue;
                    auto l=rec.seq.substr(a,k),r=rec.seq.substr(a+k+interior,k);
                    if(!complex(l)||!complex(r))continue;
                    auto le=encode(l),re=encode(r);if(le.first==re.first)continue;
                    auto mid=rec.seq.substr(a+k,interior);
                    if(std::count_if(mid.begin(),mid.end(),[](char c){return base(c)<0;})>interior/20)continue;
                    std::string key=std::min(l+r,rc(r)+rc(l));uint64_t rank=0;
                    for(char c:key)rank=rank*5+base(c)+1;
                    pool.push_back({sample,rec.name,rec.seq.substr(a,interior+2*k),uint32_t(a),uint32_t(rec.seq.size()),
                        le.first,re.first,le.second,re.second,mix(rank)});
                }
                std::sort(pool.begin(),pool.end(),[](const Candidate& a,const Candidate& b){
                    return std::tie(a.rank,a.contig,a.start)<std::tie(b.rank,b.contig,b.start);});
                if(pool.size()>size_t(per_source))pool.resize(per_source);
            } catch(const std::exception& e) { errors[sample]=e.what(); }
        }
        for(auto& e:errors)if(!e.empty())throw std::runtime_error(e);
        std::unordered_set<std::string> keys;
        for(auto& pool:pools)for(auto& c:pool) {
            ++generated;auto l=c.sequence.substr(0,k),r=c.sequence.substr(k+interior,k);
            auto key=std::min(l+r,rc(r)+rc(l));
            if(keys.insert(key).second)candidates.push_back(std::move(c));
        }
        std::unordered_map<uint32_t,uint32_t> index;index.reserve(candidates.size()*3);
        std::vector<uint64_t> present((size_t(1)<<(2*k))/64,0);
        std::vector<std::pair<uint32_t,uint32_t>> ids;
        for(auto& c:candidates) {
            std::array<uint32_t,2> pair{};size_t j=0;
            for(uint32_t code:{c.left,c.right}) {
                auto inserted=index.emplace(code,index.size());pair[j++]=inserted.first->second;
                present[code/64]|=1ULL<<(code%64);
            }
            ids.emplace_back(pair[0],pair[1]);
        }
        anchor_count=index.size();const auto& lookup=index;
        #pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:bases,ambiguous,masked,discordant)
        for(size_t i=0;i<paths.size();++i) {
            try {
                auto records=read(paths[i]);std::vector<Position> positions(index.size());
                for(size_t ci=0;ci<records.size();++ci) {
                    auto& seq=records[ci].seq;bases+=seq.size();uint32_t f=0,r=0,mask=(1U<<(2*k))-1;int valid=0;
                    if(seq.size()>UINT32_MAX)throw std::runtime_error("Contig exceeds 32-bit coordinate range");
                    for(size_t p=0;p<seq.size();++p) {
                        int b=base(seq[p]);if(b<0){f=r=0;valid=0;continue;}
                        f=((f<<2)|b)&mask;r=(r>>2)|(uint32_t(3-b)<<(2*(k-1)));
                        if(++valid<k)continue;uint32_t code=std::min(f,r);
                        if(!(present[code/64]&(1ULL<<(code%64))))continue;
                        auto it=lookup.find(code);if(it==lookup.end())continue;
                        auto& pos=positions[it->second];
                        if(pos.count==0)pos={uint32_t(ci),uint32_t(p+1-k),1,f>r};
                        else pos.count=2; // Ambiguity across ALL contigs, not just the candidate interval.
                    }
                }
                for(size_t j=0;j<candidates.size();++j) {
                    const auto& c=candidates[j];auto a=positions[ids[j].first],b=positions[ids[j].second];
                    if(!a.count||!b.count)continue;
                    if(a.count!=1||b.count!=1){++ambiguous;continue;}
                    bool reverse=a.reverse!=c.lr;
                    if(a.contig!=b.contig||reverse!=(b.reverse!=c.rr)||(a.pos>b.pos)!=reverse){++discordant;continue;}
                    auto start=std::min(a.pos,b.pos),end=std::max(a.pos,b.pos)+k;
                    int gap=int(end-start)-2*k;
                    if(gap<interior*3/4||gap>interior*5/4){++discordant;continue;}
                    auto& rec=records[a.contig];
                    if(overlaps(masks[i],rec.name,start,end)){++masked;continue;}
                    hits[i].emplace_back(j,rec.name,start,end,uint32_t(rec.seq.size()),reverse);
                }
            } catch(const std::exception& e) { errors[i]=e.what(); }
        }
        for(auto& e:errors)if(!e.empty())throw std::runtime_error(e);
    }
    py::list sources_out;
    for(auto& c:candidates) {
        py::dict d;d["sample"]=c.sample;d["contig"]=c.contig;d["start"]=c.start;d["end"]=c.start+c.sequence.size();
        d["contig_length"]=c.length;d["sequence"]=c.sequence;d["rank"]=c.rank;sources_out.append(d);
    }
    py::dict out;out["candidates"]=sources_out;out["hits"]=hits;out["generated"]=generated;
    out["anchors"]=anchor_count;out["scanned_bases"]=bases;out["ambiguous_pairs"]=ambiguous;
    out["excluded_marker_pairs"]=masked;out["discordant_pairs"]=discordant;return out;
}

// Anchored global edit path in the bounded interior. Keep ALL aligned ACGT
// columns, including constant columns. Insertions and a two-column indel
// neighbourhood are missing; exact ascertainment flanks never enter distances.
py::dict align_interiors(const std::vector<std::string>& references,const std::vector<std::string>& queries,
        int k,int threads,double maximum_edit_fraction) {
    if(references.size()!=queries.size()||threads<1||k<1||!(maximum_edit_fraction>0&&maximum_edit_fraction<.5))
        throw std::invalid_argument("Invalid interior alignment arguments");
    std::vector<std::string> rows(references.size()),reason(references.size());
    std::vector<int> edits(references.size(),-1),observed(references.size(),0);
    {
        py::gil_scoped_release release;
        #pragma omp parallel for num_threads(threads) schedule(dynamic,8)
        for(size_t job=0;job<references.size();++job) {
            const auto& ref=references[job];const auto& query=queries[job];
            if(ref.size()<=size_t(2*k)||query.size()<=size_t(2*k)) { reason[job]="short";continue; }
            if(ref.substr(0,k)!=query.substr(0,k)||ref.substr(ref.size()-k)!=query.substr(query.size()-k)) {
                reason[job]="flank_mismatch";continue;
            }
            std::string a=ref.substr(k,ref.size()-2*k),b=query.substr(k,query.size()-2*k);
            int n=a.size(),m=b.size(),budget=int(maximum_edit_fraction*std::max(n,m));
            if(n>4096||m>5120||std::abs(n-m)>budget){reason[job]="length";continue;}
            constexpr int inf=1000000;
            std::vector<int> prev(m+1,inf),curr(m+1,inf);std::vector<uint8_t> trace(size_t(n+1)*(m+1),3);
            for(int j=0;j<=std::min(m,budget);++j){prev[j]=j;trace[j]=2;}
            for(int i=1;i<=n;++i) {
                std::fill(curr.begin(),curr.end(),inf);
                if(i<=budget){curr[0]=i;trace[size_t(i)*(m+1)]=1;}
                for(int j=std::max(1,i-budget);j<=std::min(m,i+budget);++j) {
                    int d=prev[j-1]+(base(a[i-1])<0||base(b[j-1])<0||a[i-1]!=b[j-1]);uint8_t t=0;
                    if(prev[j]+1<d){d=prev[j]+1;t=1;}
                    if(curr[j-1]+1<d){d=curr[j-1]+1;t=2;}
                    curr[j]=d;trace[size_t(i)*(m+1)+j]=t;
                }
                curr.swap(prev);
            }
            edits[job]=prev[m];if(prev[m]>budget){reason[job]="edit_fraction";continue;}
            std::string row(n,'-');std::vector<bool> mask(n,false);int i=n,j=m;
            while(i||j) {
                uint8_t t=trace[size_t(i)*(m+1)+j];
                if(t==0&&i&&j) { --i;--j;if(base(a[i])>=0&&base(b[j])>=0)row[i]=b[j]; }
                else if(t==1&&i) {
                    --i;for(int x=std::max(0,i-2);x<std::min(n,i+3);++x)mask[x]=true;
                } else if(t==2&&j) {
                    --j;for(int x=std::max(0,i-2);x<std::min(n,i+2);++x)mask[x]=true;
                } else { reason[job]="invalid_path";break; }
            }
            if(!reason[job].empty())continue;
            for(int x=0;x<n;++x)if(mask[x])row[x]='-';
            observed[job]=std::count_if(row.begin(),row.end(),[](char c){return base(c)>=0;});
            if(observed[job]<.8*n){reason[job]="aligned_fraction";continue;}
            rows[job]=std::move(row);reason[job]="accepted";
        }
    }
    py::dict out;out["rows"]=rows;out["reason"]=reason;out["edits"]=edits;out["observed"]=observed;return out;
}
} // namespace
PYBIND11_MODULE(_locus_extension,m) {
    m.def("discover",&discover,py::arg("paths"),py::arg("excluded"),py::arg("sources"),
        py::arg("k")=13,py::arg("interior")=256,py::arg("stride")=1024,py::arg("per_source")=1024,py::arg("threads")=1);
    m.def("align_interiors",&align_interiors,py::arg("references"),py::arg("queries"),py::arg("k")=13,
        py::arg("threads")=1,py::arg("maximum_edit_fraction")=.25);
}
