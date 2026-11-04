#include "indexed_clustering.h"
#include "phmap.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <omp.h>
#if defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace rabbittclust {
namespace {
constexpr uint32_t NONE = std::numeric_limits<uint32_t>::max();
constexpr double GUARD = 1e-13;
struct Work {
    std::vector<uint32_t> count, mark, touched;
    uint32_t epoch = 0;
    uint32_t last_candidate = NONE, last_round = NONE;
    uint64_t visits = 0, size_skips = 0, queries = 0, pairs = 0;
    uint64_t size_checks = 0;
    uint64_t size_filtered_targets = 0, vectorized_visits = 0;
    bool counted_without_marks = false;
    explicit Work(size_t n) : count(n, 0), mark(n, 0) {}
    void begin() {
        touched.clear(); ++queries;
        if (++epoch == 0) { std::fill(mark.begin(), mark.end(), 0); epoch = 1; }
    }
    void touch(uint32_t i) {
        if (mark[i] != epoch) { mark[i] = epoch; count[i] = 1; touched.push_back(i); }
        else ++count[i];
    }
    uint32_t common(uint32_t i) const { return counted_without_marks ? count[i] : (mark[i] == epoch ? count[i] : 0); }
};

// CSR postings, like MST's shared memory index. IDs are local to `ids`.
// The only query scratch is O(number of indexed objects), never N x N.
class InvertedIndex {
    phmap::flat_hash_map<uint64_t, uint32_t> slots_;
    std::vector<uint64_t> offsets_;
    std::vector<uint32_t> postings_;
public:
    std::vector<uint32_t> ids, sizes;
    InvertedIndex(const SketchDataset& data, std::vector<uint32_t> members)
        : ids(std::move(members)) {
        uint64_t total = 0;
        for (uint32_t id : ids) {
            if (data.nodes[id].hashes.size() > UINT32_MAX)
                throw std::runtime_error("sketch exceeds 32-bit intersection counts");
            sizes.push_back(static_cast<uint32_t>(data.nodes[id].hashes.size()));
            total += sizes.back();
        }
        slots_.reserve(static_cast<size_t>(std::min<uint64_t>(total / 8 + 16, 12000000)));
        std::vector<uint32_t> frequencies;
        for (uint32_t id : ids) for (uint64_t h : data.nodes[id].hashes) {
            if (frequencies.size() >= UINT32_MAX) throw std::runtime_error("too many distinct hashes");
            auto entry = slots_.try_emplace(h, static_cast<uint32_t>(frequencies.size()));
            if (entry.second) frequencies.push_back(0);
            ++frequencies[entry.first->second];
        }
        offsets_.resize(frequencies.size() + 1, 0);
        for (size_t i = 0; i < frequencies.size(); ++i) offsets_[i+1] = offsets_[i] + frequencies[i];
        postings_.resize(static_cast<size_t>(total));
        std::vector<uint64_t> cursor(offsets_.begin(), offsets_.end()-1);
        for (uint32_t i = 0; i < ids.size(); ++i)
            for (uint64_t h : data.nodes[ids[i]].hashes)
                postings_[cursor[slots_.find(h)->second]++] = i;
    }
    void query(const FracNode& query, Work& work,
               const std::vector<double>* current = nullptr, bool prune = true,
               bool vectorized = false) const {
        const double nq = query.hashes.size();
#if defined(__AVX512F__)
        if(vectorized && ids.size()<=size_t(std::numeric_limits<int32_t>::max())) {
            const __m512i zero=_mm512_setzero_si512();
            const __m512i one=_mm512_set1_epi32(1);
            // Clear only the previous query's nonzero counters. A zero counter
            // now also identifies first touches, avoiding a second gather and
            // timestamp scatter on every posting block.
            if(work.counted_without_marks) {
                size_t p=0;
                for(;work.touched.size()-p>=16;p+=16) {
                    const __m512i positions=_mm512_loadu_si512(work.touched.data()+p);
                    _mm512_i32scatter_epi32(work.count.data(),positions,zero,4);
                }
                for(;p<work.touched.size();++p)work.count[work.touched[p]]=0;
            } else std::fill(work.count.begin(),work.count.end(),0);
            work.begin();work.counted_without_marks=true;
            for(uint64_t h:query.hashes) {
                const auto found=slots_.find(h);if(found==slots_.end())continue;
                uint64_t p=offsets_[found->second];const uint64_t end=offsets_[found->second+1];
                work.visits+=end-p;
                for(;end-p>=16;p+=16) {
                    // Every posting list has distinct IDs. Gather/scatter
                    // therefore has no lane conflicts; compress preserves the
                    // scalar first-touch order used for floating-point sums.
                    const __m512i positions=_mm512_loadu_si512(postings_.data()+p);
                    const __m512i counts=_mm512_i32gather_epi32(positions,work.count.data(),4);
                    const __mmask16 fresh=_mm512_cmpeq_epi32_mask(counts,zero);
                    const __m512i next=_mm512_add_epi32(counts,one);
                    _mm512_i32scatter_epi32(work.count.data(),positions,next,4);
                    if(fresh) {
                        const size_t before=work.touched.size();
                        work.touched.resize(before+__builtin_popcount(unsigned(fresh)));
                        _mm512_mask_compressstoreu_epi32(work.touched.data()+before,fresh,positions);
                    }
                    work.vectorized_visits+=16;
                }
                for(;p<end;++p) {
                    const uint32_t i=postings_[p];
                    if(work.count[i]++==0)work.touched.push_back(i);
                }
            }
            // Keep the vector counting loop branch-free with respect to sizes.
            // These are post-count filters, not skipped posting updates.
            if(prune && current) {
                size_t keep=0;
                for(uint32_t i:work.touched) {
                    ++work.size_checks;
                    if(std::min(nq,double(sizes[i]))<=((*current)[i]-GUARD)*std::max(nq,double(sizes[i]))) {
                        ++work.size_filtered_targets;work.count[i]=0;
                    } else work.touched[keep++]=i;
                }
                work.touched.resize(keep);
            }
            work.pairs+=work.touched.size();return;
        }
#endif
        work.begin();work.counted_without_marks=false;
        for (uint64_t h : query.hashes) {
            const auto found = slots_.find(h);
            if (found == slots_.end()) continue;
            const uint32_t slot = found->second;
            for (uint64_t p = offsets_[slot]; p < offsets_[slot+1]; ++p) {
                const uint32_t i = postings_[p]; ++work.visits;
                if (!prune || !current) {
                    work.touch(i);
                } else if (work.mark[i] != work.epoch) {
                    // Evaluate a target's size bound once per query, rather
                    // than once for every shared hash. Zero records rejection.
                    work.mark[i]=work.epoch; ++work.size_checks;
                    if (std::min(nq, double(sizes[i])) <=
                        ((*current)[i] - GUARD) * std::max(nq, double(sizes[i]))) {
                        work.count[i]=0; ++work.size_skips;
                    } else {
                        work.count[i]=1; work.touched.push_back(i);
                    }
                } else if (work.count[i]) {
                    ++work.count[i];
                } else {
                    ++work.size_skips;
                }
            }
        }
        work.pairs += work.touched.size();
    }
    uint64_t postings() const { return postings_.size(); }
    size_t distinctHashes() const { return slots_.size(); }

    // J(A,B) <= |A intersect B|/|A| and <= |A intersect B|/|B|.
    // Hash-wise weight sums therefore bound initial facility gains in O(H),
    // without expanding the sum of squared posting-list frequencies.
    std::vector<double> initialGainBounds(const SketchDataset& data,
            const std::vector<double>& weights, const std::vector<uint32_t>& candidates,
            std::vector<uint8_t>& isolated, int threads) const {
        std::vector<double> normalized(ids.size());
        long double total_weight=0;
        for(size_t i=0;i<ids.size();++i) {
            normalized[i]=weights[ids[i]]/sizes[i];
            total_weight+=weights[ids[i]];
        }
        std::vector<double> mass(slots_.size()), normalized_mass(slots_.size());
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 32)
        for(size_t h=0;h<mass.size();++h) {
            double a=0,b=0;
            for(uint64_t p=offsets_[h];p<offsets_[h+1];++p) {
                const uint32_t i=postings_[p];a+=weights[ids[i]];b+=normalized[i];
            }
            mass[h]=a;normalized_mass[h]=b;
        }
        std::vector<double> bounds(candidates.size());
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 32)
        for(size_t c=0;c<candidates.size();++c) {
            const uint32_t id=candidates[c];const auto& hashes=data.nodes[id].hashes;
            long double a=0,b=0;bool alone=true;
            for(uint64_t hash:hashes) {
                const uint32_t h=slots_.at(hash);a+=mass[h];b+=normalized_mass[h];
                if(offsets_[h+1]-offsets_[h]!=1 || ids[postings_[offsets_[h]]]!=id)alone=false;
            }
            isolated[id]=alone;
            if(alone) {
                bounds[c]=weights[id]; // No other selection can change this gain.
            } else {
                const long double bound=std::min(total_weight,std::min(a/hashes.size(),b));
                // Conservative allowance for the nonnegative floating-point
                // sums here and in the existing double-precision gain oracle.
                const long double eps=std::numeric_limits<double>::epsilon();
                const long double padding=8*eps*(data.nodes.size()+hashes.size()+4);
                bounds[c]=std::nextafter(double(bound*(1+padding)+8*eps),
                                         std::numeric_limits<double>::infinity());
            }
        }
        return bounds;
    }
};

// Dynamic representative-only index from Greedy; immutable during batch queries.
class RepresentativeIndex {
    phmap::flat_hash_map<uint64_t, std::vector<uint32_t>> postings_;
public:
    void add(uint32_t id, const FracNode& node) {
        for (uint64_t h : node.hashes) postings_[h].push_back(id);
    }
    void query(const FracNode& node, const std::vector<uint32_t>& sizes,
               double jmin, Work& work, bool prune) const {
        work.begin();
        for (uint64_t h : node.hashes) {
            const auto it = postings_.find(h);
            if (it == postings_.end()) continue;
            for (uint32_t id : it->second) {
                ++work.visits;
                if (prune && std::min(double(node.hashes.size()), double(sizes[id])) + GUARD <
                    jmin * std::max(double(node.hashes.size()), double(sizes[id]))) {
                    ++work.size_skips; continue;
                }
                work.touch(id);
            }
        }
        work.pairs += work.touched.size();
    }
};

double similarity(uint32_t common, uint32_t a, uint32_t b) {
    const uint64_t denominator = uint64_t(a) + b - common;
    return denominator ? double(common) / denominator : 1.;
}
std::vector<uint32_t> allIds(size_t n) {
    std::vector<uint32_t> result(n); std::iota(result.begin(), result.end(), 0); return result;
}
void addWork(IndexedMetrics& metrics, const Work& work) {
    metrics["posting_visits"] += work.visits;
    metrics["size_pruned_postings"] += work.size_skips;
    metrics["size_bound_checks"] += work.size_checks;
    metrics["size_filtered_targets"] += work.size_filtered_targets;
    metrics["vectorized_posting_visits"] += work.vectorized_visits;
    metrics["inverted_queries"] += work.queries;
    metrics["touched_pairs"] += work.pairs;
}
void checkDataset(const SketchDataset& data) {
    if (data.nodes.empty() || data.nodes.size() >= NONE) throw std::invalid_argument("invalid dataset size");
    for (const auto& node : data.nodes)
        if (node.hashes.empty()) throw std::invalid_argument("empty retained sketch");
}
void labelPartition(IndexedPartition& partition, size_t n) {
    partition.labels.assign(n, NONE);
    for (uint32_t c = 0; c < partition.groups.size(); ++c) {
        if (partition.groups[c].empty()) throw std::runtime_error("empty partition group");
        for (uint32_t id : partition.groups[c]) {
            if (id >= n || partition.labels[id] != NONE) throw std::runtime_error("duplicate/invalid partition member");
            partition.labels[id] = c;
        }
    }
    if (std::find(partition.labels.begin(), partition.labels.end(), NONE) != partition.labels.end())
        throw std::runtime_error("incomplete partition");
}
}

double retainedJaccard(const FracNode& a, const FracNode& b) {
    size_t i = 0, j = 0; uint32_t common = 0;
    while (i < a.hashes.size() && j < b.hashes.size()) {
        if (a.hashes[i] < b.hashes[j]) ++i;
        else if (b.hashes[j] < a.hashes[i]) ++j;
        else { ++common; ++i; ++j; }
    }
    return similarity(common, a.hashes.size(), b.hashes.size());
}
double mashFromJaccard(double j, int k) {
    if (j <= 0) return 1.;
    return std::min(1., std::max(0., -std::log(2*j/(1+j))/k));
}
double jaccardForMash(double distance, int k) {
    if (!std::isfinite(distance) || distance < 0 || distance >= 1 || k < 1)
        throw std::invalid_argument("distance must be finite and in [0,1)");
    const double x = std::exp(-distance * k); return x/(2-x);
}

IndexedPartition indexedGreedy(const SketchDataset& data, double distance,
                              int threads, uint32_t batch, bool size_pruning) {
    checkDataset(data);
    if (threads < 1 || batch < 1) throw std::invalid_argument("threads and batch must be positive");
    const double started = omp_get_wtime(), jmin = jaccardForMash(distance, data.kmer_size);
    const size_t n = data.nodes.size();
    auto order = allIds(n); std::vector<uint32_t> sizes(n), rep_group(n, NONE);
    for (size_t i = 0; i < n; ++i) sizes[i] = data.nodes[i].hashes.size();
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return sizes[a] != sizes[b] ? sizes[a] > sizes[b] : a < b;
    });
    IndexedPartition result; result.representative_similarity.resize(n, 1.);
    RepresentativeIndex index;
    std::vector<Work> scratch; for (int t = 0; t < threads; ++t) scratch.emplace_back(n);
    struct Match { uint32_t representative = NONE; double value = -1.; };
    auto best = [&](uint32_t id, Work& work, Match old) {
        for (uint32_t r : work.touched) {
            const uint32_t c = work.count[r];
            // Required common-hash bound; avoid log and most divisions.
            if (double(c)*(1+jmin) + GUARD < jmin*(uint64_t(sizes[id])+sizes[r])) continue;
            const double value = similarity(c, sizes[id], sizes[r]);
            if (value >= jmin && (value > old.value || (value == old.value && r < old.representative)))
                old = {r, value};
        }
        return old;
    };
    for (size_t begin = 0; begin < n; begin += batch) {
        const size_t end = std::min(n, begin + batch);
        std::vector<Match> matches(end-begin);
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
        for (size_t p = begin; p < end; ++p) {
            auto& work = scratch[omp_get_thread_num()]; const uint32_t id = order[p];
            index.query(data.nodes[id], sizes, jmin, work, size_pruning);
            matches[p-begin] = best(id, work, Match{});
        }
        // Commit in serial order, checking new representatives from this batch.
        // Thus batching is exactly equivalent to the specified serial Greedy.
        RepresentativeIndex delta;
        for (size_t p = begin; p < end; ++p) {
            const uint32_t id = order[p]; auto& work = scratch[0];
            delta.query(data.nodes[id], sizes, jmin, work, size_pruning);
            const Match match = best(id, work, matches[p-begin]);
            if (match.representative == NONE) {
                rep_group[id] = result.groups.size(); result.groups.push_back({id});
                index.add(id, data.nodes[id]); delta.add(id, data.nodes[id]);
            } else {
                result.groups[rep_group[match.representative]].push_back(id);
                result.representative_similarity[id] = match.value;
            }
        }
    }
    labelPartition(result, n);
    for (const auto& work : scratch) addWork(result.metrics, work);
    result.metrics["greedy_seconds"] = omp_get_wtime() - started;
    result.metrics["greedy_groups"] = result.groups.size();
    return result;
}

BudgetResult indexedBudget(const SketchDataset& data, const BudgetOptions& options) {
    checkDataset(data);
    const size_t n = data.nodes.size();
    if (!options.budget || options.budget > n || options.threads < 1 || options.lazy_batch < 1 ||
        !std::isfinite(options.balance) || options.balance < 0 || options.balance > 1)
        throw std::invalid_argument("invalid budget, threads, batch, or balance");
    if (options.method != "facility" && options.method != "farthest" && options.method != "random")
        throw std::invalid_argument("method must be facility, farthest, or random");
    if (options.candidate_policy != "auto" && options.candidate_policy != "uniform" &&
        options.candidate_policy != "mixed" && options.candidate_policy != "stratified" &&
        options.candidate_policy != "representatives")
        throw std::invalid_argument("candidate policy must be auto, uniform, mixed, stratified, or representatives");
    if (!std::isfinite(options.candidate_mix) || options.candidate_mix < 0 || options.candidate_mix > 1)
        throw std::invalid_argument("candidate mix must be in [0,1]");
    if (options.method != "facility" && (!options.candidate_ids.empty() || options.pool_coverage))
        throw std::invalid_argument("fixed candidates and pool coverage require facility");
    const size_t generated_pool_size = options.candidates ? std::min<size_t>(n, options.candidates) : n;
    if (options.method == "facility" && options.candidate_ids.empty() && generated_pool_size < options.budget)
        throw std::invalid_argument("candidate count must be at least the representative budget");
    if (!options.candidate_ids.empty()) {
        auto ids=options.candidate_ids;std::sort(ids.begin(),ids.end());
        if (ids.size()<options.budget || ids.back()>=n || std::adjacent_find(ids.begin(),ids.end())!=ids.end())
            throw std::invalid_argument("fixed candidates must be unique, valid, and at least the budget");
    }
    const double started = omp_get_wtime();
    BudgetResult result; result.assignment.assign(n, 0); result.similarity.assign(n, 0.);
    std::vector<double> weights(n, 1.);
    IndexedPartition parents;
    const std::string policy=options.candidate_policy=="auto" ?
        (options.balance>0 ? "mixed" : "uniform") : options.candidate_policy;
    const double mix=options.candidate_policy=="auto" ? options.balance : options.candidate_mix;
    const bool grouped_candidates=options.method=="facility" && options.candidate_ids.empty() &&
        policy!="uniform" && generated_pool_size<n;
    if (options.balance > 0 || grouped_candidates) {
        parents = indexedGreedy(data, options.parent_distance, options.threads,
                                options.greedy_batch, options.size_pruning);
        for (size_t i = 0; i < n; ++i)
            weights[i] = 1-options.balance + options.balance * n /
                         (double(parents.groups.size()) * parents.groups[parents.labels[i]].size());
        result.metrics["parent_seconds"] = parents.metrics.at("greedy_seconds");
        result.metrics["parent_groups"] = parents.groups.size();
    }
    const double index_begin = omp_get_wtime();
    InvertedIndex index(data, allIds(n));
    result.metrics["index_seconds"] = omp_get_wtime() - index_begin;
    result.metrics["index_postings"] = index.postings();
    result.metrics["index_distinct_hashes"] = index.distinctHashes();
    std::vector<Work> scratch;
    for (int t = 0; t < options.threads; ++t) scratch.emplace_back(n);
    std::mt19937_64 rng(options.selection_seed);
    std::vector<uint8_t> selected(n, 0);
    std::vector<uint8_t> isolated(n, 0);
    auto candidate_alias=allIds(n);
    uint64_t reused_queries=0, constant_accepts=0, duplicate_accepts=0;
    auto gain = [&](uint32_t candidate, Work& work, std::vector<double>* pool=nullptr) {
        index.query(data.nodes[candidate], work,
                    result.representatives.empty() ? nullptr : &result.similarity,
                    options.size_pruning,options.vectorized_counting);
        work.last_candidate=candidate;work.last_round=result.representatives.size();
        const uint32_t size = index.sizes[candidate];
        double value = 0;
        for (uint32_t i : work.touched) {
            const double old = result.similarity[i]; const uint32_t common = work.count[i];
            // The required-common comparison avoids division for no improvement.
            if (common*(1+old) <= old*(uint64_t(size)+index.sizes[i])) continue;
            const double j = similarity(common, size, index.sizes[i]);
            if (pool) (*pool)[i]=std::max((*pool)[i],j);
            if (j > old) value += weights[i]*(j-old);
        }
        return value;
    };
    auto accept = [&](uint32_t candidate) {
        const uint32_t slot = result.representatives.size();
        double value = 0.;
        if(candidate_alias[candidate]!=candidate && selected[candidate_alias[candidate]]) {
            // An identical selected Sketch already supplies every similarity
            // this duplicate could contribute. Preserve the requested real ID.
            result.similarity[candidate]=1.;result.assignment[candidate]=slot;++duplicate_accepts;
        } else if(isolated[candidate]) {
            value=weights[candidate]*(1-result.similarity[candidate]);
            result.similarity[candidate]=1.;result.assignment[candidate]=slot;++constant_accepts;
        } else {
            Work* cached=nullptr;
            if(options.reuse_queries) for(auto& work:scratch)
                if(work.last_candidate==candidate && work.last_round==slot) {cached=&work;break;}
            if(cached) ++reused_queries;
            else {
                cached=&scratch[0];
                index.query(data.nodes[candidate], *cached, &result.similarity,
                            options.size_pruning,options.vectorized_counting);
            }
            for (uint32_t i : cached->touched) {
                const double j = similarity(cached->count[i], index.sizes[candidate], index.sizes[i]);
                if (j > result.similarity[i]) {
                    value += weights[i]*(j-result.similarity[i]);
                    result.similarity[i] = j; result.assignment[i] = slot;
                }
            }
        }
        selected[candidate] = 1; result.representatives.push_back(candidate); result.gains.push_back(value);
    };
    const double selection_begin = omp_get_wtime();
    if (options.method == "facility") {
        const double candidate_begin=omp_get_wtime();
        const size_t pool_size = options.candidate_ids.empty() ? generated_pool_size : options.candidate_ids.size();
        if (!options.candidate_ids.empty()) {
            result.candidates=options.candidate_ids;
        } else if (pool_size==n) {
            result.candidates=allIds(n);
        } else {
            std::vector<uint8_t> in_pool(n, 0);
            auto uniform = allIds(n); std::shuffle(uniform.begin(), uniform.end(), rng);
            // Optional subsampling only limits eligible representatives;
            // the objective is still evaluated on ALL input genomes.
            if (grouped_candidates) {
                auto group_order = allIds(parents.groups.size());
                std::shuffle(group_order.begin(), group_order.end(), rng);
                const size_t target = std::min<size_t>(group_order.size(),
                    policy=="mixed" ? std::ceil(mix*pool_size) : pool_size);
                for (size_t g = 0; g < target; ++g) {
                    const auto& group = parents.groups[group_order[g]];
                    const uint32_t id = policy=="representatives" ? group.front() :
                        group[std::uniform_int_distribution<size_t>(0, group.size()-1)(rng)];
                    result.candidates.push_back(id); in_pool[id] = 1;
                }
            }
            for (uint32_t id : uniform) {
                if (result.candidates.size() == pool_size) break;
                if (!in_pool[id]) { result.candidates.push_back(id); in_pool[id] = 1; }
            }
        }
        std::sort(result.candidates.begin(), result.candidates.end());
        std::vector<uint32_t> unique_candidates;
        if(options.deduplicate_candidates) {
            // Hashes only find possible duplicates; compare complete retained
            // sets before sharing a candidate score. Input IDs remain eligible.
            phmap::flat_hash_map<uint64_t,uint32_t> heads;heads.reserve(pool_size);
            std::vector<uint32_t> next(n,NONE);
            for(uint32_t id:result.candidates) {
                uint64_t fingerprint=1469598103934665603ULL;
                for(uint64_t h:data.nodes[id].hashes)fingerprint=(fingerprint^h)*1099511628211ULL;
                auto entry=heads.find(fingerprint);uint32_t duplicate=NONE;
                if(entry!=heads.end()) for(uint32_t other=entry->second;other!=NONE;other=next[other])
                    if(data.nodes[other].hashes==data.nodes[id].hashes) {duplicate=other;break;}
                if(duplicate!=NONE)candidate_alias[id]=duplicate;
                else {
                    if(entry==heads.end())heads.emplace(fingerprint,id);
                    else {next[id]=entry->second;entry->second=id;}
                    unique_candidates.push_back(id);
                }
            }
        } else unique_candidates=result.candidates;
        result.metrics["candidate_seconds"]=omp_get_wtime()-candidate_begin;
        result.metrics["fixed_candidates"]=!options.candidate_ids.empty();
        result.metrics["unique_candidate_sketches"]=unique_candidates.size();
        result.metrics["duplicate_candidate_sketches"]=pool_size-unique_candidates.size();
        struct Entry { double value; uint32_t id, stamp; };
        struct LowerPriority {
            bool operator()(const Entry& a, const Entry& b) const {
                return a.value != b.value ? a.value < b.value : a.id > b.id;
            }
        };
        std::vector<Entry> initial(unique_candidates.size());
        const double initialization_begin=omp_get_wtime();
        // With every input eligible, the pool ceiling is exactly one via self
        // matches. Restricted-pool diagnostics still require all exact queries.
        const bool full_pool=pool_size==n;
        const bool bounded=options.lazy_initialization && (!options.pool_coverage || full_pool);
        uint64_t initial_evaluations=0;
        if(bounded) {
            const auto bounds=index.initialGainBounds(data,weights,unique_candidates,isolated,options.threads);
            for(size_t c=0;c<unique_candidates.size();++c) initial[c]={bounds[c],unique_candidates[c],NONE};
            result.metrics["bound_posting_visits"]=index.postings();
            result.metrics["constant_candidates"]=std::count(isolated.begin(),isolated.end(),1);
            if(options.pool_coverage) result.pool_similarity.assign(n,1.);
        } else {
            // Exact initialization remains available for paired verification.
            std::vector<std::vector<double>> pool_max;
            if(options.pool_coverage && !full_pool)pool_max.assign(options.threads,std::vector<double>(n,0.));
            #pragma omp parallel for num_threads(options.threads) schedule(dynamic, 4)
            for (size_t c = 0; c < unique_candidates.size(); ++c) {
                const uint32_t id = unique_candidates[c];
                const int tid=omp_get_thread_num();
                initial[c] = {gain(id, scratch[tid], pool_max.empty() ? nullptr : &pool_max[tid]), id, 0};
            }
            initial_evaluations=unique_candidates.size();
            if(options.pool_coverage && full_pool)result.pool_similarity.assign(n,1.);
            else if(options.pool_coverage) {
                result.pool_similarity.assign(n,0.);
                #pragma omp parallel for num_threads(options.threads) schedule(static)
                for(size_t i=0;i<n;++i) for(const auto& values:pool_max)
                    result.pool_similarity[i]=std::max(result.pool_similarity[i],values[i]);
            }
        }
        result.metrics["gain_initialization_seconds"]=omp_get_wtime()-initialization_begin;
        result.metrics["bounded_initialization"]=bounded;
        result.metrics["initial_exact_gain_evaluations"]=initial_evaluations;
        std::priority_queue<Entry, std::vector<Entry>, LowerPriority> heap(LowerPriority{}, std::move(initial));
        uint64_t refreshes = 0, batches=0, single_batches=0;
        auto fresh=[&](const Entry& entry,uint32_t round) {return isolated[entry.id] || entry.stamp==round;};
        auto checkpoint=[&](uint32_t count) {
            if(count==1)result.metrics["first_choice_seconds"]=omp_get_wtime()-selection_begin;
            if(count==1 || count==10 || count==50 || count==100 || count==200 || count==500 ||
               count==1000 || count==2000 || count==5000 || count==10000 || count%20000==0 || count==options.budget) {
                uint64_t visits=0;for(const auto& work:scratch)visits+=work.visits;
                const double elapsed=omp_get_wtime()-selection_begin;
                result.checkpoints.push_back({count,elapsed,initial_evaluations+refreshes,visits});
                if(options.progress)std::cerr<<"facility: "<<count<<'/'<<options.budget<<" representatives, "
                    <<elapsed<<" seconds, "<<initial_evaluations+refreshes<<" exact gain evaluations\n";
            }
        };
        for (uint32_t round = 0; round < options.budget && !heap.empty(); ++round) {
            size_t batch_limit=options.adaptive_lazy_batch ? 1 : options.lazy_batch;
            while (!fresh(heap.top(),round)) {
                std::vector<Entry> batch;
                const size_t amount = std::min(batch_limit, heap.size());
                batch.reserve(amount);
                for (size_t i = 0; i < amount; ++i) { batch.push_back(heap.top()); heap.pop(); }
                // Keep the OpenMP team size stable across small/large batches;
                // changing it repeatedly can dominate short refinement rounds.
                const int workers=amount==1 ? 1 : options.threads;
                auto evaluate=[&](size_t i,int tid) {
                    if(!fresh(batch[i],round)) {
                        batch[i].value=gain(batch[i].id,scratch[tid]);batch[i].stamp=round;return 1u;
                    }
                    return 0u;
                };
                if(workers==1) {
                    for(size_t i=0;i<batch.size();++i)refreshes+=evaluate(i,0);
                } else {
                    #pragma omp parallel for num_threads(workers) schedule(dynamic, 1) reduction(+:refreshes)
                    for (size_t i = 0; i < batch.size(); ++i) {
                        refreshes+=evaluate(i,omp_get_thread_num());
                    }
                }
                ++batches;if(amount==1)++single_batches;
                for (const auto& entry : batch) heap.push(entry);
                if(options.adaptive_lazy_batch)batch_limit=std::min<size_t>(options.lazy_batch,batch_limit*4);
            }
            const auto choice = heap.top(); heap.pop(); accept(choice.id);
            checkpoint(round+1);
        }
        // Once all distinct candidate Sketches are selected, every remaining
        // candidate has exactly zero gain. Match the original ID tie-breaking.
        for(uint32_t id:result.candidates) {
            if(result.representatives.size()==options.budget)break;
            if(!selected[id]) {accept(id);checkpoint(result.representatives.size());}
        }
        result.metrics["lazy_gain_refreshes"] = refreshes;
        result.metrics["naive_gain_evaluations"] = double(pool_size)*options.budget;
        result.metrics["actual_gain_evaluations"] = initial_evaluations + refreshes;
        result.metrics["lazy_refresh_batches"]=batches;
        result.metrics["single_candidate_batches"]=single_batches;
    } else if (options.method == "random") {
        auto order = allIds(n); std::shuffle(order.begin(), order.end(), rng);
        for (uint32_t i = 0; i < options.budget; ++i) accept(order[i]);
    } else {
        // Exact farthest-first in retained-set Jaccard space; zeros are implicit.
        std::vector<uint64_t> tie(n); for (auto& key : tie) key = rng();
        uint32_t next = std::uniform_int_distribution<uint32_t>(0, n-1)(rng);
        for (uint32_t round = 0; round < options.budget; ++round) {
            accept(next);
            double smallest = 2.; uint64_t key = 0;
            for (uint32_t i = 0; i < n; ++i) if (!selected[i]) {
                if (result.similarity[i] < smallest || (result.similarity[i] == smallest && tie[i] > key)) {
                    smallest = result.similarity[i]; key = tie[i]; next = i;
                }
            }
        }
    }
    result.metrics["selection_seconds"] = omp_get_wtime() - selection_begin;
    // Deterministic zero-distance ties still give each requested real medoid its own group.
    for (uint32_t c = 0; c < result.representatives.size(); ++c) {
        result.assignment[result.representatives[c]] = c;
        result.similarity[result.representatives[c]] = 1.;
    }
    double weighted_loss = 0, population_loss = 0, weight_sum = 0;
    for (size_t i = 0; i < n; ++i) {
        weighted_loss += weights[i]*(1-result.similarity[i]); weight_sum += weights[i];
        population_loss += 1-result.similarity[i];
    }
    result.metrics["weighted_mean_jaccard_distance"] = weighted_loss/weight_sum;
    result.metrics["mean_jaccard_distance"] = population_loss/n;
    if(options.pool_coverage) {
        double pool_value=0,population_value=0;
        for(size_t i=0;i<n;++i) {
            pool_value+=weights[i]*result.pool_similarity[i];population_value+=result.pool_similarity[i];
        }
        result.metrics["candidate_pool_weighted_similarity_ceiling"]=pool_value/weight_sum;
        result.metrics["candidate_pool_mean_similarity_ceiling"]=population_value/n;
    }
    for (const auto& work : scratch) addWork(result.metrics, work);
    result.metrics["algorithm_seconds"] = omp_get_wtime()-started;
    result.metrics["representatives"] = result.representatives.size();
    result.metrics["candidate_count"] = result.candidates.size();
    result.metrics["accepted_query_reuses"]=reused_queries;
    result.metrics["constant_candidate_accepts"]=constant_accepts;
    result.metrics["duplicate_zero_gain_accepts"]=duplicate_accepts;
    result.metrics["distance_matrix_entries"] = 0;
    return result;
}

StrictResult indexedStrict(const SketchDataset& data, const StrictOptions& options,
                           const IndexedPartition* supplied_parents) {
    checkDataset(data);
    if (options.threads < 1 || options.anchor_candidates < 1)
        throw std::invalid_argument("threads and anchor candidates must be positive");
    if(options.order!="anchor" && options.order!="input" && options.order!="size" && options.order!="random")
        throw std::invalid_argument("order must be anchor, input, size, or random");
    const double started = omp_get_wtime();
    const double jmin = jaccardForMash(options.distance, data.kmer_size), limit = 1-jmin;
    StrictResult result;
    result.parents = supplied_parents ? *supplied_parents :
        indexedGreedy(data, options.parent_distance, options.threads, options.greedy_batch, options.size_pruning);
    if (supplied_parents) result.parents.representative_similarity.clear();
    labelPartition(result.parents, data.nodes.size());
    result.metrics["parent_seconds"] = omp_get_wtime()-started;
    struct Local {
        std::vector<std::vector<uint32_t>> groups;
        std::vector<std::pair<uint32_t, double>> similarities;
        std::vector<StrictWitness> witnesses;
        uint64_t certificates=0, core_blocks=0, certified_pairs=0, checks=0, rejections=0, size_rejections=0;
        IndexedMetrics metrics;
    };
    std::vector<Local> outputs(result.parents.groups.size());
    auto safe = [limit](double upper) { return upper == 0 || upper <= limit-GUARD; };
    const double refine_begin = omp_get_wtime();
    #pragma omp parallel for num_threads(options.threads) schedule(dynamic, 1)
    for (size_t p = 0; p < result.parents.groups.size(); ++p) {
        const auto& parent = result.parents.groups[p]; auto& output = outputs[p];
        if (parent.size() == 1) {
            output.groups.push_back(parent); output.similarities.push_back({parent[0],1.}); continue;
        }
        // The Greedy representative radius is already known, so an entire
        // parent can sometimes be certified before constructing its local index.
        if (options.certificates && result.parents.representative_similarity.size() == data.nodes.size()) {
            double radius=0;
            for (uint32_t id : parent) radius=std::max(radius,1-result.parents.representative_similarity[id]);
            if (safe(2*radius)) {
                output.groups.push_back(parent); output.certificates=parent.size()-1;
                output.certified_pairs=uint64_t(parent.size())*(parent.size()-1)/2;
                for (uint32_t id : parent) output.similarities.push_back({id,result.parents.representative_similarity[id]});
                continue;
            }
        }
        InvertedIndex index(data, parent);
        Work member_work(parent.size()), rep_work(parent.size());
        std::vector<uint32_t> anchor_counts(parent.size(),0);
        uint32_t anchor=0; double best_score=-1;
        const uint32_t tries=std::min<uint32_t>(options.anchor_candidates,parent.size());
        for (uint32_t trial=0; trial<tries; ++trial) {
            const uint32_t candidate=uint64_t(trial)*parent.size()/tries;
            index.query(data.nodes[parent[candidate]],member_work);
            double score=0;
            for (uint32_t i : member_work.touched)
                score+=similarity(member_work.count[i],index.sizes[candidate],index.sizes[i]);
            if (score>best_score || (score==best_score && parent[candidate]<parent[anchor])) {
                best_score=score;anchor=candidate;
                for (uint32_t i=0;i<parent.size();++i) anchor_counts[i]=member_work.common(i);
            }
        }
        std::vector<double> anchor_similarity(parent.size());
        for (uint32_t i=0;i<parent.size();++i)
            anchor_similarity[i]=similarity(anchor_counts[i],index.sizes[anchor],index.sizes[i]);
        auto order=allIds(parent.size());
        std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b) {
            if (a==anchor || b==anchor) return a==anchor && a!=b;
            if (options.order=="anchor" && anchor_similarity[a]!=anchor_similarity[b]) return anchor_similarity[a]>anchor_similarity[b];
            if (options.order=="size" && index.sizes[a]!=index.sizes[b]) return index.sizes[a]>index.sizes[b];
            return parent[a]<parent[b];
        });
        if(options.order=="random") {
            std::mt19937_64 order_rng(options.order_seed ^ (uint64_t(parent[anchor])+1)*0x9e3779b97f4a7c15ULL);
            std::shuffle(order.begin()+1,order.end(),order_rng);
        }
        struct Block {
            std::vector<uint64_t> core;
            uint32_t max_size=0;
            std::vector<uint32_t> members;
            RepresentativeIndex index;
        };
        struct Group {
            uint32_t center,min_size,max_size;
            double radius;
            std::vector<uint32_t> members;
            std::vector<Block> blocks;
        };
        std::vector<Group> groups;
        RepresentativeIndex representatives;
        std::vector<uint32_t> center_group(parent.size(),NONE);
        auto add_block_member=[&](Group& g,uint32_t x) {
            // Bounded local postings avoid re-scanning the entire large parent.
            // The core is a set intersection, not pairwise distance storage.
            if(g.blocks.empty() || g.blocks.back().members.size()==64) g.blocks.emplace_back();
            auto& block=g.blocks.back();
            const auto& hashes=data.nodes[parent[x]].hashes;
            if(options.certificates) {
                if(block.members.empty()) block.core=hashes;
                else {
                    std::vector<uint64_t> next;
                    std::set_intersection(block.core.begin(),block.core.end(),hashes.begin(),hashes.end(),std::back_inserter(next));
                    block.core=std::move(next);
                }
            }
            block.max_size=std::max(block.max_size,index.sizes[x]);
            block.members.push_back(x);block.index.add(x,data.nodes[parent[x]]);
        };
        auto create=[&](uint32_t x) {
            center_group[x]=groups.size();
            groups.push_back({x,index.sizes[x],index.sizes[x],0.,{x},{}});
            add_block_member(groups.back(),x);
            representatives.add(x,data.nodes[parent[x]]);
            output.similarities.push_back({parent[x],1.});
        };
        create(anchor);
        for (size_t position=1;position<order.size();++position) {
            const uint32_t x=order[position];
            auto append=[&](uint32_t group,double j,bool certificate) {
                auto& g=groups[group];
                if (certificate) { ++output.certificates;output.certified_pairs+=g.members.size(); }
                g.members.push_back(x);g.radius=std::max(g.radius,1-j);
                g.min_size=std::min(g.min_size,index.sizes[x]);g.max_size=std::max(g.max_size,index.sizes[x]);
                add_block_member(g,x);
                output.similarities.push_back({parent[x],j});
            };
            // First-fit order is fixed. This shortcut therefore preserves the
            // result of exact first-fit checking, including with certificates off.
            if (options.certificates && safe(1-anchor_similarity[x]+groups[0].radius)) {
                append(0,anchor_similarity[x],true);continue;
            }
            representatives.query(data.nodes[parent[x]],index.sizes,jmin,rep_work,options.size_pruning);
            std::vector<uint32_t> candidates;
            for (uint32_t center:rep_work.touched) {
                const double j=similarity(rep_work.count[center],index.sizes[x],index.sizes[center]);
                if (j>=jmin) candidates.push_back(center_group[center]);
            }
            std::sort(candidates.begin(),candidates.end());
            bool assigned=false;
            for (uint32_t group:candidates) {
                auto& g=groups[group];const double nx=index.sizes[x];
                if (options.size_pruning && (nx+GUARD<jmin*g.max_size || g.min_size+GUARD<jmin*nx)) {
                    ++output.size_rejections;continue;
                }
                const double j=similarity(rep_work.common(g.center),index.sizes[x],index.sizes[g.center]);
                if (options.certificates && safe(1-j+g.radius)) {
                    append(group,j,true);assigned=true;break;
                }
                bool valid=true;
                for (const auto& block:g.blocks) {
                    if(options.certificates && !block.core.empty()) {
                        const auto& hashes=data.nodes[parent[x]].hashes;
                        size_t a=0,b=0;uint32_t common=0;
                        while(a<hashes.size() && b<block.core.size()) {
                            if(hashes[a]<block.core[b])++a;
                            else if(block.core[b]<hashes[a])++b;
                            else{++common;++a;++b;}
                        }
                        // core is contained in EVERY block member; max_size
                        // upper-bounds its size. This lower-bounds every J(x,y).
                        if(similarity(common,index.sizes[x],block.max_size)>=jmin) {
                            ++output.core_blocks;output.certified_pairs+=block.members.size();continue;
                        }
                    }
                    block.index.query(data.nodes[parent[x]],index.sizes,jmin,member_work,false);
                    for (uint32_t y:block.members) {
                        ++output.checks;const uint32_t common=member_work.common(y);
                        const double value=similarity(common,index.sizes[x],index.sizes[y]);
                        if (value<jmin) {
                            valid=false;++output.rejections;
                            if (output.witnesses.size()<16)
                                output.witnesses.push_back({parent[x],parent[y],uint32_t(p),value});
                            break;
                        }
                    }
                    if(!valid)break;
                }
                if (valid) { append(group,j,false);assigned=true;break; }
            }
            if (!assigned) create(x);
        }
        for (const auto& group:groups) {
            output.groups.emplace_back();
            for (uint32_t local:group.members) output.groups.back().push_back(parent[local]);
        }
        addWork(output.metrics,member_work);addWork(output.metrics,rep_work);
    }
    result.partition.representative_similarity.resize(data.nodes.size());
    for (auto& output:outputs) {
        for (auto& group:output.groups) result.partition.groups.push_back(std::move(group));
        for (const auto& item:output.similarities) result.partition.representative_similarity[item.first]=item.second;
        result.witnesses.insert(result.witnesses.end(),output.witnesses.begin(),output.witnesses.end());
        result.metrics["certificate_accepts"]+=output.certificates;
        result.metrics["core_certificate_blocks"]+=output.core_blocks;
        result.metrics["certified_member_pairs"]+=output.certified_pairs;
        result.metrics["exact_member_checks"]+=output.checks;
        result.metrics["rejected_insertions"]+=output.rejections;
        result.metrics["size_rejected_groups"]+=output.size_rejections;
        for (const auto& stat:output.metrics) result.metrics[stat.first]+=stat.second;
    }
    labelPartition(result.partition,data.nodes.size());
    result.metrics["refinement_seconds"]=omp_get_wtime()-refine_begin;
    result.metrics["algorithm_seconds"]=omp_get_wtime()-started;
    result.metrics["parent_groups"]=result.parents.groups.size();
    result.metrics["strict_groups"]=result.partition.groups.size();
    result.metrics["distance_matrix_entries"]=0;
    uint64_t pairs=0;
    for (const auto& group:result.parents.groups) pairs+=uint64_t(group.size())*(group.size()-1)/2;
    result.metrics["parent_pairs"]=pairs;
    return result;
}

IndexedPartition loadParentClusters(const SketchDataset& data,const std::string& path) {
    std::ifstream stream(path);if (!stream) throw std::runtime_error("cannot open parents: "+path);
    auto key=[&](const std::string& value) {
        return data.by_file ? std::filesystem::absolute(value).lexically_normal().string() : value;
    };
    std::unordered_map<std::string,uint32_t> lookup;
    for (uint32_t i=0;i<data.nodes.size();++i) {
        const auto& node=data.nodes[i];
        if (!lookup.emplace(key(data.by_file?node.file_name:node.sequence_name),i).second)
            throw std::runtime_error("duplicate input identifier in parent mapping");
    }
    IndexedPartition result;std::string line;bool header=false;
    while (std::getline(stream,line)) {
        if (line.rfind("the cluster ",0)==0) { result.groups.emplace_back();header=true;continue; }
        if (line.empty() || line[0]=='#') continue;
        if (line[0]!='\t') throw std::runtime_error("expected RabbitTClust cluster format for --parents");
        std::stringstream fields(line);std::string field;std::vector<std::string> parts;
        while (std::getline(fields,field,'\t')) parts.push_back(field);
        if (!header || parts.size()<5) throw std::runtime_error("malformed parent member row");
        const auto found=lookup.find(key(parts[4]));
        if (found==lookup.end()) throw std::runtime_error("parent path/name missing from input: "+parts[4]);
        result.groups.back().push_back(found->second);
    }
    for (const auto& group:result.groups) if (group.empty()) throw std::runtime_error("empty parent cluster");
    labelPartition(result,data.nodes.size());return result;
}

void writeIndexedPartition(const SketchDataset& data,const IndexedPartition& partition,
                           const std::string& path,double distance) {
    std::ofstream output(path);if (!output) throw std::runtime_error("cannot create output: "+path);
    auto clean=[](std::string s) { for (char& c:s) if (c=='\t'||c=='\n'||c=='\r') c=' ';return s; };
    if (distance>=0) output<<"# Clustering threshold: "<<std::setprecision(17)<<distance<<'\n';
    else output<<"# Partition; no threshold or diameter guarantee asserted by this header\n";
    output<<"# Total clusters: "<<partition.groups.size()<<"\n";
    for (uint32_t c=0;c<partition.groups.size();++c) {
        output<<"the cluster "<<c<<" is: \n";
        for (size_t position=0;position<partition.groups[c].size();++position) {
            const auto& node=data.nodes[partition.groups[c][position]];
            output<<'\t'<<position<<'\t'<<node.id<<'\t'<<node.length<<"nt\t"
                  <<clean(data.by_file?node.file_name:node.sequence_name)<<'\t'
                  <<clean(node.sequence_name)<<'\t'<<clean(node.comment)<<'\n';
        }
        output<<'\n';
    }
    if (!output) throw std::runtime_error("failed writing output: "+path);
}

} // namespace rabbittclust
