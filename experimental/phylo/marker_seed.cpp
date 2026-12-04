// DNA-only positional prefilter. Seeds create SEARCH WINDOWS, not homology calls.
// Every emitted window still requires the original nucleotide profile search.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <unordered_map>
#include <vector>
#include <omp.h>
#include <zlib.h>
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)
namespace py = pybind11;

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
int base(unsigned char c) {
    switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1;
        case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return -1; }
}
template<class F> void kmers(const std::string& s, int k, F use) {
    uint32_t f=0,r=0,mask=(1U<<(2*k))-1; int valid=0;
    for (size_t i=0;i<s.size();++i) {
        int b=base(s[i]);
        if (b<0) { f=r=0; valid=0; continue; }
        f=((f<<2)|b)&mask; r=(r>>2)|(uint32_t(3-b)<<(2*(k-1)));
        if (++valid>=k) use(std::min(f,r), uint32_t(i+1-k), f>r, f==r);
    }
}
struct Reference { std::string gene, sequence; };
struct Occurrence { uint32_t ref,pos_orientation; };
struct Anchor { uint32_t ref; bool reverse; int64_t diagonal; uint32_t qpos; };
struct Interval { std::string gene; int64_t start,end; };
struct Window { std::string gene,contig,sequence; uint64_t start,end,length; };
struct Result { std::vector<Window> windows; uint64_t bases=0,anchors=0; double seconds=0; std::string error; };
using Region = std::tuple<std::string,uint64_t,uint64_t,uint64_t,bool>;

std::string project_columns(const std::string& aligned,const std::string& posterior,
        const std::string& rf,const std::string& original,size_t width,size_t start,size_t end,bool high_confidence) {
    if (aligned.size()!=posterior.size() || aligned.size()!=rf.size() || start>end || end>width)
        throw std::invalid_argument("Invalid profile coordinate/path dimensions");
    std::string answer(width,'-'); size_t residue=0,column=0;
    for (size_t j=0;j<aligned.size();++j) {
        bool match=rf[j]!='.'&&rf[j]!='-';
        bool present=aligned[j]!='.'&&aligned[j]!='-';
        if (match && column>=width) throw std::invalid_argument("Profile width mismatch");
        if (present) {
            auto c=char(std::toupper(static_cast<unsigned char>(aligned[j])));
            if (residue>=original.size() || c!=std::toupper(static_cast<unsigned char>(original[residue])))
                throw std::invalid_argument("Alignment does not reconstruct original DNA");
            if (match && (!high_confidence || (column>=start && column<end &&
                    (posterior[j]=='9'||posterior[j]=='*') && base(c)>=0))) answer[column]=c;
            ++residue;
        }
        column+=match;
    }
    if (residue!=original.size() || column!=width) throw std::invalid_argument("Incomplete profile path");
    return answer;
}

py::tuple pairwise_counts(const std::vector<std::string>& sequences,int threads) {
    if (sequences.empty() || sequences[0].empty() || sequences[0].size()>UINT32_MAX || threads<1)
        throw std::invalid_argument("Nonempty equal-length DNA and positive threads required");
    const size_t n=sequences.size(),width=sequences[0].size(),words=(width+63)/64;
    std::vector<uint64_t> planes(n*words*3,0);
    const std::string allowed="ACGTRYSWKMBDHVN-?.";
    for (size_t i=0;i<n;++i) {
        if (sequences[i].size()!=width) throw std::invalid_argument("Unequal DNA row lengths");
        for (size_t j=0;j<width;++j) {
            unsigned char c=std::toupper(static_cast<unsigned char>(sequences[i][j]));
            if (allowed.find(char(c))==std::string::npos) throw std::invalid_argument("Invalid DNA base");
            int b=base(c); if (b<0) continue;
            size_t at=i*words*3+j/64; uint64_t bit=1ULL<<(j%64);
            planes[at]|=bit;
            if (b&1) planes[at+words]|=bit;
            if (b&2) planes[at+2*words]|=bit;
        }
    }
    py::array_t<uint32_t> mismatch({n,n}),observed({n,n});
    auto* m=mismatch.mutable_data(); auto* v=observed.mutable_data();
    std::vector<std::pair<size_t,size_t>> tiles;
    constexpr size_t block=32;
    for (size_t i=0;i<n;i+=block) for (size_t j=0;j<=i;j+=block) tiles.emplace_back(i,j);
    {
        py::gil_scoped_release release;
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for (size_t t=0;t<tiles.size();++t) {
            auto [bi,bj]=tiles[t];
            for (size_t i=bi;i<std::min(n,bi+block);++i) {
                const auto* a=planes.data()+i*words*3;
                for (size_t j=bj;j<std::min({n,bj+block,i+1});++j) {
                    const auto* b=planes.data()+j*words*3;
                    uint32_t matches=0,valid=0;
                    for (size_t k=0;k<words;++k) {
                        uint64_t shared=a[k]&b[k];
                        valid+=__builtin_popcountll(shared);
                        matches+=__builtin_popcountll(((a[k+words]^b[k+words])|(a[k+2*words]^b[k+2*words]))&shared);
                    }
                    m[i*n+j]=m[j*n+i]=matches; v[i*n+j]=v[j*n+i]=valid;
                }
            }
        }
    }
    return py::make_tuple(mismatch,observed);
}

std::vector<std::vector<std::string>> extract_regions(const std::vector<std::string>& paths,
        const std::vector<std::vector<Region>>& regions,int threads) {
    if (paths.size()!=regions.size() || threads<1) throw std::invalid_argument("Invalid extraction batch");
    std::vector<std::vector<std::string>> result(paths.size());
    std::vector<std::string> errors(paths.size());
    {
        py::gil_scoped_release release;
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for (size_t i=0;i<paths.size();++i) {
            if (regions[i].empty()) continue;
            gzFile file=gzopen(paths[i].c_str(),"rb");
            if (!file) { errors[i]="Cannot open input"; continue; }
            kseq_t* record=kseq_init(file); result[i].resize(regions[i].size());
            try {
                int status;
                while ((status=kseq_read(record))>=0) {
                    std::string name(record->name.s,record->name.l);
                    for (size_t j=0;j<regions[i].size();++j) {
                        const auto& r=regions[i][j];
                        if (std::get<0>(r)!=name) continue;
                        uint64_t a=std::get<1>(r),b=std::get<2>(r);
                        if (a>=b || b>record->seq.l || std::get<3>(r)!=record->seq.l || !result[i][j].empty())
                            throw std::runtime_error("Original coordinate/length/contig mismatch");
                        std::string s(record->seq.s+a,b-a);
                        const std::string from="ACGTRYMKSWBDHVN",to="TGCAYRKMSWVHDBN";
                        for (auto& c:s) {
                            c=char(std::toupper(static_cast<unsigned char>(c)));
                            auto at=from.find(c);
                            if (at==std::string::npos) throw std::runtime_error("Non-DNA input base");
                            if (std::get<4>(r)) c=to[at];
                        }
                        if (std::get<4>(r)) std::reverse(s.begin(),s.end());
                        result[i][j]=std::move(s);
                    }
                }
                if (status<-1) throw std::runtime_error("Malformed FASTA");
                for (const auto& s:result[i]) if (s.empty()) throw std::runtime_error("Requested contig not found");
            } catch (const std::exception& e) { errors[i]=e.what(); }
            kseq_destroy(record); gzclose(file);
        }
    }
    for (size_t i=0;i<paths.size();++i) if (!errors[i].empty()) throw std::runtime_error(paths[i]+": "+errors[i]);
    return result;
}

class Index {
    int k_,band_,min_seeds_,padding_;
    std::vector<Reference> refs_;
    std::vector<uint32_t> offsets_;
    std::vector<uint64_t> present_;
    std::vector<Occurrence> occurrences_;
    std::unordered_map<std::string,int> gene_padding_;
    void contig(const std::string& name, const std::string& sequence, Result& out,
                const std::vector<uint8_t>& allowed) const {
        if (sequence.size()>uint64_t(std::numeric_limits<int32_t>::max()))
            throw std::runtime_error("Contig exceeds supported 2^31-1 bases");
        std::vector<Anchor> hits;
        kmers(sequence,k_,[&](uint32_t code,uint32_t pos,bool orientation,bool palindrome) {
            if (!(present_[code>>6] & (1ULL<<(code&63)))) return;
            for (uint32_t at=offsets_[code];at<offsets_[code+1];++at) {
                const auto& o=occurrences_[at];
                if (!allowed.empty() && !allowed[o.ref]) continue;
                // An even-length reverse-complement palindrome has no
                // orientation bit. Keep both hypotheses until chaining and
                // profile verification; never silently force it forward.
                for (int strand=0;strand<(palindrome?2:1);++strand) {
                    bool reverse=orientation!=bool(o.pos_orientation&1);
                    reverse=reverse!=bool(strand);
                    uint32_t rpos=o.pos_orientation>>1;
                    if (reverse) rpos=uint32_t(refs_[o.ref].sequence.size())-k_-rpos;
                    hits.push_back({o.ref,reverse,int64_t(pos)-rpos,pos});
                }
            }
        });
        out.anchors+=hits.size(); out.bases+=sequence.size();
        std::sort(hits.begin(),hits.end(),[](const Anchor& a,const Anchor& b) {
            return std::tie(a.ref,a.reverse,a.diagonal,a.qpos)<std::tie(b.ref,b.reverse,b.diagonal,b.qpos);
        });
        std::vector<Interval> candidates;
        for (size_t first=0;first<hits.size();) {
            size_t last=first+1;
            while (last<hits.size() && hits[last].ref==hits[first].ref &&
                hits[last].reverse==hits[first].reverse && hits[last].diagonal-hits[first].diagonal<=band_) ++last;
            if (last-first>=size_t(min_seeds_)) {
                // Nonoverlapping seed evidence: a long run of shifted copies
                // of one exact k-mer cannot count as several independent seeds.
                std::vector<std::pair<int64_t,int64_t>> positions;
                positions.reserve(last-first);
                for (size_t t=first;t<last;++t) positions.emplace_back(hits[t].qpos,hits[t].qpos-hits[t].diagonal);
                std::sort(positions.begin(),positions.end());
                // Thresholded sparse DP. Seeds must be monotone and disjoint
                // in BOTH sequences, not three copies of one reference seed.
                // Keep only the minimum reference endpoint for each chain
                // length, activating it after the query seed is nonoverlapping.
                std::vector<int> dp(positions.size(),1);
                std::vector<int64_t> best(min_seeds_,INT64_MAX/2);
                size_t active=0; int count=1;
                for (size_t t=0;t<positions.size() && count<min_seeds_;++t) {
                    while (active<t && positions[active].first+k_<=positions[t].first) {
                        best[dp[active]]=std::min(best[dp[active]],positions[active].second);
                        ++active;
                    }
                    for (int length=min_seeds_-1;length>=1;--length)
                        if (best[length]+k_<=positions[t].second) { dp[t]=length+1; break; }
                    count=std::max(count,dp[t]);
                }
                if (count>=min_seeds_) {
                    const auto& ref=refs_[hits[first].ref];
                    int64_t pad=std::max<int64_t>(padding_,ref.sequence.size()/4);
                    auto extra=gene_padding_.find(ref.gene);
                    if (extra!=gene_padding_.end()) pad=std::max<int64_t>(pad,extra->second);
                    int64_t a=std::max<int64_t>(0,hits[first].diagonal-pad);
                    int64_t b=std::min<int64_t>(sequence.size(),hits[last-1].diagonal+ref.sequence.size()+pad);
                    if (a<b) candidates.push_back({ref.gene,a,b});
                }
            }
            // Overlapping diagonal bands avoid a hard bin-boundary blind spot.
            size_t next=first+1;
            while (next<last && hits[next].diagonal==hits[first].diagonal) ++next;
            first=next;
        }
        std::sort(candidates.begin(),candidates.end(),[](const Interval& a,const Interval& b) {
            return std::tie(a.gene,a.start,a.end)<std::tie(b.gene,b.start,b.end);
        });
        for (size_t i=0;i<candidates.size();) {
            auto interval=candidates[i++];
            while (i<candidates.size() && candidates[i].gene==interval.gene && candidates[i].start<=interval.end) {
                interval.end=std::max(interval.end,candidates[i++].end);
            }
            out.windows.push_back({interval.gene,name,sequence.substr(interval.start,interval.end-interval.start),
                uint64_t(interval.start),uint64_t(interval.end),uint64_t(sequence.size())});
        }
    }
public:
    Index(const std::vector<std::pair<std::string,std::string>>& references,int k,int band,int seeds,int padding)
        : k_(k),band_(band),min_seeds_(seeds),padding_(padding) {
        if (k<8||k>13||band<0||seeds<2||padding<0||references.empty())
            throw std::invalid_argument("Require 8<=k<=13, band>=0, seeds>=2, padding>=0, nonempty reference DNA");
        const size_t codes=size_t(1)<<(2*k);
        offsets_.assign(codes+1,0); present_.assign((codes+63)/64,0);
        std::unordered_set<std::string> seen;
        for (const auto& pair:references) {
            if (pair.first.empty() || pair.second.size()<size_t(k) || pair.second.size()>uint64_t(INT32_MAX)/2)
                throw std::invalid_argument("Invalid marker reference");
            std::string seq=pair.second;
            for (auto& c:seq) { int b=base(c); if (b<0) throw std::invalid_argument("Reference must be ACGT DNA"); c="ACGT"[b]; }
            if (!seen.insert(pair.first+"\n"+seq).second) continue;
            refs_.push_back({pair.first,std::move(seq)});
            kmers(refs_.back().sequence,k_,[&](uint32_t code,uint32_t,bool,bool) { ++offsets_[code+1]; });
        }
        uint64_t total=0;
        for (size_t i=0;i<codes;++i) {
            uint32_t n=offsets_[i+1]; total+=n;
            if (total>UINT32_MAX) throw std::overflow_error("Too many reference seeds");
            offsets_[i+1]=uint32_t(total);
            if (n) present_[i>>6]|=1ULL<<(i&63);
        }
        occurrences_.resize(total); auto cursor=offsets_;
        for (uint32_t r=0;r<refs_.size();++r)
            kmers(refs_[r].sequence,k_,[&](uint32_t code,uint32_t pos,bool reverse,bool) {
                occurrences_[cursor[code]++]={r,(pos<<1)|uint32_t(reverse)};
            });
    }
    void set_padding(const std::unordered_map<std::string,int>& padding) {
        for (const auto& p:padding) if (p.second<0) throw std::invalid_argument("Negative marker padding");
        gene_padding_=padding;
    }
    py::list scan(const std::vector<std::string>& paths,int threads,
                 const std::vector<std::vector<std::string>>& genes) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        if (!genes.empty() && genes.size()!=paths.size()) throw std::invalid_argument("Per-input gene filter size mismatch");
        std::vector<Result> results(paths.size());
        {
            py::gil_scoped_release release;
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
            for (size_t i=0;i<paths.size();++i) {
                auto begin=Clock::now(); auto& out=results[i];
                if (!genes.empty() && genes[i].empty()) continue;
                std::vector<uint8_t> allowed;
                if (!genes.empty()) {
                    std::unordered_set<std::string> selected(genes[i].begin(),genes[i].end());
                    allowed.resize(refs_.size());
                    for (size_t r=0;r<refs_.size();++r) allowed[r]=selected.count(refs_[r].gene);
                }
                gzFile file=gzopen(paths[i].c_str(),"rb");
                if (!file) { out.error="Cannot open "+paths[i]; continue; }
                kseq_t* record=kseq_init(file);
                try {
                    std::unordered_set<std::string> names; int status;
                    while ((status=kseq_read(record))>=0) {
                        std::string name(record->name.s,record->name.l);
                        if (!names.insert(name).second) throw std::runtime_error("Duplicate contig identifier: "+name);
                        contig(name,std::string(record->seq.s,record->seq.l),out,allowed);
                    }
                    if (status<-1 || names.empty()) throw std::runtime_error("Malformed or empty FASTA");
                    int err=0; gzerror(file,&err);
                    if (err!=Z_OK && err!=Z_STREAM_END) throw std::runtime_error("Compressed input read error");
                } catch (const std::exception& e) { out.error=e.what(); }
                kseq_destroy(record); gzclose(file); out.seconds=elapsed(begin);
            }
        }
        py::list response;
        for (size_t i=0;i<results.size();++i) {
            auto& r=results[i];
            if (!r.error.empty()) throw std::runtime_error(paths[i]+": "+r.error);
            py::list windows;
            for (auto& w:r.windows) windows.append(py::make_tuple(w.gene,w.contig,w.start,w.end,w.length,w.sequence));
            py::dict d; d["windows"]=windows; d["bases"]=r.bases; d["anchors"]=r.anchors; d["seconds"]=r.seconds;
            response.append(d);
        }
        return response;
    }
    py::dict stats() const {
        py::dict d; d["reference_sequences"]=refs_.size(); d["reference_occurrences"]=occurrences_.size();
        d["index_bytes"]=offsets_.size()*4+present_.size()*8+occurrences_.size()*sizeof(Occurrence);
        d["k"]=k_; d["band"]=band_; d["minimum_nonoverlapping_seeds"]=min_seeds_; return d;
    }
};
}
PYBIND11_MODULE(_marker_seed,m) {
    m.def("project_columns",&project_columns,py::arg("aligned"),py::arg("posterior"),py::arg("rf"),
        py::arg("original"),py::arg("width"),py::arg("start"),py::arg("end"),py::arg("high_confidence")=true);
    m.def("pairwise_counts",&pairwise_counts,py::arg("sequences"),py::arg("threads")=1);
    m.def("extract_regions",&extract_regions,py::arg("paths"),py::arg("regions"),py::arg("threads")=1);
    py::class_<Index>(m,"Index")
        .def(py::init<const std::vector<std::pair<std::string,std::string>>&,int,int,int,int>(),
            py::arg("references"),py::arg("k")=12,py::arg("band")=64,py::arg("min_seeds")=3,py::arg("padding")=128)
        .def("scan",&Index::scan,py::arg("paths"),py::arg("threads")=1,
             py::arg("genes")=std::vector<std::vector<std::string>>{}).def("stats",&Index::stats)
        .def("set_padding",&Index::set_padding);
}
