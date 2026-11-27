#include "block_graph.h"
#include "block_graph_consensus.h"
#include "block_graph_index.h"
#include "block_graph_projection.h"
#include "block_graph_selection.h"
#include "block_graph_terminal.h"
#include "block_graph_tiling.h"
#include "block_graph_sketch.h"
#include "kseq.h"
#include "phmap.h"
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>
#include <tuple>
#include <zlib.h>

KSEQ_INIT(gzFile, gzread)

namespace rabbitgraph {
namespace {
constexpr uint32_t NONE = UINT32_MAX;
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}
void check(bool p, const std::string &s) {
    if (!p)
        throw std::runtime_error(s);
}
void check(bool p, const char *s) {
    if (!p)
        throw std::runtime_error(s);
}
constexpr auto COMPLEMENT = [] {
    std::array<char, 256> table{};
    constexpr char bases[] = "ACGTRYSWKMBDHVN", complements[] = "TGCAYRSWMKVHDBN";
    for (size_t i = 0; i + 1 < sizeof(bases); ++i)
        table[static_cast<unsigned char>(bases[i])] = complements[i];
    return table;
}();
constexpr auto NORMALIZE = [] {
    std::array<char, 256> table{};
    for (unsigned c = 'A'; c <= 'Z'; ++c)
        if (COMPLEMENT[c])
            table[c] = table[c + ('a' - 'A')] = char(c);
    return table;
}();
char complement(char c) {
    char result = COMPLEMENT[static_cast<unsigned char>(c)];
    check(result != 0, "non-IUPAC DNA base in input");
    return result;
}
uint64_t mix(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
uint64_t digest(const std::string &s, uint64_t h = 14695981039346656037ULL) {
    for (unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}
bool knownBase(char c) { return c == 'A' || c == 'C' || c == 'G' || c == 'T'; }
bool knownSequence(const std::string &s) {
    for (char c : s)
        if (!knownBase(c))
            return false;
    return true;
}
struct Run {
    uint32_t n;
    char op;
};
// Almost all final slices have one or two CIGAR runs. Avoid allocating a
// separate heap buffer for every tiny block occurrence.
struct SliceRuns {
    std::array<Run, 2> small{};
    std::vector<Run> large;
    size_t count = 0;
    bool empty() const { return count == 0; }
    Run *begin() { return count <= small.size() ? small.data() : large.data(); }
    const Run *begin() const { return count <= small.size() ? small.data() : large.data(); }
    const Run *end() const { return begin() + count; }
    Run &back() { return begin()[count - 1]; }
    void push_back(Run run) {
        if (count < small.size())
            small[count] = run;
        else {
            if (count == small.size()) {
                large.reserve(4);
                large.insert(large.end(), small.begin(), small.end());
            }
            large.push_back(run);
        }
        ++count;
    }
};
void appendNumber(std::string &out, uint64_t value) {
    char buffer[20];
    auto end = std::to_chars(buffer, buffer + sizeof(buffer), value);
    check(end.ec == std::errc{}, "integer formatting overflow");
    out.append(buffer, end.ptr);
}
void appendField(std::string &out, uint64_t value) {
    appendNumber(out, value);
    out += '\t';
}
template <class T> T parseNumber(std::string_view text) {
    T value{};
    auto end = std::from_chars(text.data(), text.data() + text.size(), value);
    check(end.ec == std::errc{} && end.ptr == text.data() + text.size(),
          "invalid interval integer");
    return value;
}
template <size_t N> std::array<std::string_view, N> tabFields(const std::string &line) {
    std::array<std::string_view, N> fields;
    size_t begin = 0;
    for (size_t i = 0; i < fields.size(); ++i) {
        size_t end = line.find('\t', begin);
        check((i + 1 == fields.size()) == (end == std::string::npos),
              "invalid interval field count");
        if (end == std::string::npos)
            end = line.size();
        check(end > begin, "empty interval field");
        fields[i] = std::string_view(line.data() + begin, end - begin);
        begin = end + 1;
    }
    return fields;
}
SliceRuns parse(std::string_view cigar) {
    SliceRuns r;
    uint64_t n = 0;
    for (char c : cigar) {
        if (c >= '0' && c <= '9') {
            n = n * 10 + c - '0';
            check(n <= UINT32_MAX, "CIGAR overflow");
        } else {
            check(n > 0 && (c == '=' || c == 'X' || c == 'I' || c == 'D'), "invalid CIGAR");
            r.push_back({uint32_t(n), c});
            n = 0;
        }
    }
    check(n == 0, "truncated CIGAR");
    return r;
}
template <class Runs> void addRun(Runs &r, char op, uint32_t n) {
    if (!n)
        return;
    if (!r.empty() && r.back().op == op)
        r.back().n += n;
    else
        r.push_back({n, op});
}
template <class Runs> std::string cigarOf(const Runs &r) {
    std::string s;
    for (auto a : r) {
        appendNumber(s, a.n);
        s += a.op;
    }
    return s;
}
template <class Runs>
void appendReconstructed(std::string &out, std::string_view ref, const Runs &runs,
                         std::string_view edits, bool reverse = false) {
    size_t begin = out.size(), r = 0, e = 0;
    for (auto run : runs) {
        if (run.op != 'I')
            check(run.n <= ref.size() - r, "CIGAR exceeds reference");
        if (run.op == '=')
            out.append(ref.data() + r, run.n);
        if (run.op == 'X' || run.op == 'I') {
            check(run.n <= edits.size() - e, "CIGAR exceeds edits");
            out.append(edits.data() + e, run.n);
            e += run.n;
        }
        if (run.op != 'I')
            r += run.n;
    }
    check(r == ref.size() && e == edits.size(), "CIGAR consumption mismatch");
    if (reverse) {
        std::reverse(out.begin() + begin, out.end());
        for (size_t i = begin; i < out.size(); ++i)
            out[i] = complement(out[i]);
    }
}
struct GzOut {
    gzFile f = nullptr;
    explicit GzOut(const std::string &path) {
        f = gzopen(path.c_str(), "wb1");
        check(f, "cannot create " + path);
        gzbuffer(f, 1 << 20);
    }
    ~GzOut() {
        if (f)
            gzclose(f);
    }
    void put(const std::string &s) {
        check(gzwrite(f, s.data(), unsigned(s.size())) == int(s.size()),
              "compressed output write failed");
    }
    void close() {
        if (f) {
            auto p = f;
            f = nullptr;
            check(gzclose(p) == Z_OK, "compressed output close failed");
        }
    }
};
std::string gzipMember(const std::string &data) {
    check(data.size() < UINT32_MAX, "gzip chunk exceeds 32-bit zlib input");
    z_stream stream{};
    check(deflateInit2(&stream, 1, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) == Z_OK,
          "gzip encoder initialization failed");
    std::string output;
    try {
        output.resize(deflateBound(&stream, data.size()));
        stream.next_in = reinterpret_cast<Bytef *>(const_cast<char *>(data.data()));
        stream.avail_in = unsigned(data.size());
        stream.next_out = reinterpret_cast<Bytef *>(&output[0]);
        stream.avail_out = unsigned(output.size());
        check(deflate(&stream, Z_FINISH) == Z_STREAM_END, "gzip chunk encoding failed");
        output.resize(stream.total_out);
    } catch (...) {
        deflateEnd(&stream);
        throw;
    }
    check(deflateEnd(&stream) == Z_OK, "gzip encoder finalization failed");
    return output;
}
struct GzipChunks {
    std::ofstream file;
    explicit GzipChunks(const std::string &path) : file(path, std::ios::binary) {
        check(bool(file), "cannot create " + path);
    }
    void put(const std::string &compressed) {
        file.write(compressed.data(), compressed.size());
        check(bool(file), "gzip chunk write failed");
    }
    void close() {
        file.close();
        check(bool(file), "gzip chunk close failed");
    }
};
void writeChunks(GzipChunks &output, const std::vector<std::string> &records, uint32_t threads) {
    uint32_t groups = std::min({threads, 32u, uint32_t(records.size())});
    std::vector<std::string> chunks(groups), errors(groups);
#pragma omp parallel for schedule(dynamic, 1)
    for (uint32_t group = 0; group < groups; ++group)
        try {
            size_t begin = records.size() * group / groups,
                   end = records.size() * (group + 1) / groups;
            size_t size = 0;
            for (size_t i = begin; i < end; ++i)
                size += records[i].size();
            std::string buffer;
            buffer.reserve(size);
            for (size_t i = begin; i < end; ++i)
                buffer += records[i];
            chunks[group] = gzipMember(buffer);
        } catch (const std::exception &e) {
            errors[group] = e.what();
        }
    for (const auto &e : errors)
        check(e.empty(), e);
    for (const auto &chunk : chunks)
        output.put(chunk);
}
struct GzIn {
    gzFile f = nullptr;
    std::string pending;
    char buffer[65536];
    size_t offset = 0;
    bool done = false;
    explicit GzIn(const std::string &path) {
        f = gzopen(path.c_str(), "rb");
        check(f, "cannot open " + path);
        gzbuffer(f, 1 << 20);
    }
    ~GzIn() {
        if (f)
            gzclose(f);
    }
    bool line(std::string &s) {
        for (;;) {
            auto p = pending.find('\n', offset);
            if (p != std::string::npos) {
                s.assign(pending, offset, p - offset);
                offset = p + 1;
                return true;
            }
            if (done) {
                if (offset == pending.size())
                    return false;
                s.assign(pending, offset, std::string::npos);
                offset = pending.size();
                return true;
            }
            pending.erase(0, offset);
            offset = 0;
            int n = gzread(f, buffer, sizeof(buffer));
            check(n >= 0, "compressed input read failed");
            if (n == 0) {
                int error = 0;
                gzerror(f, &error);
                check(error == Z_OK || error == Z_STREAM_END, "truncated compressed input");
                done = true;
            } else
                pending.append(buffer, n);
        }
    }
};
struct Seed {
    uint64_t key;
    uint32_t pos;
    bool reverse;
};
template <class F> void scanSeeds(const std::string &s, uint32_t k, uint32_t scale, F emit) {
    uint64_t a = 0, b = 0, mask = (1ULL << (2 * k)) - 1;
    uint32_t valid = 0;
    for (uint32_t i = 0; i < s.size(); ++i) {
        int v = s[i] == 'A' ? 0 : s[i] == 'C' ? 1 : s[i] == 'G' ? 2 : s[i] == 'T' ? 3 : -1;
        if (v < 0) {
            a = b = 0;
            valid = 0;
            continue;
        }
        a = ((a << 2) | v) & mask;
        b = (b >> 2) | (uint64_t(3 - v) << (2 * (k - 1)));
        if (++valid >= k) {
            auto key = std::min(a, b);
            if (mix(key) % scale == 0)
                emit(Seed{key, i + 1 - k, b < a});
        }
    }
}
std::vector<std::pair<uint32_t, uint32_t>> tiles(const std::string &s, const Options &o) {
    std::vector<uint32_t> cuts{0};
    scanSeeds(s, o.k, o.tile_scale, [&](Seed a) {
        uint32_t p = a.pos + (a.reverse ? o.k - o.k / 2 : o.k / 2);
        if (p > cuts.back())
            cuts.push_back(p);
    });
    if (cuts.back() != s.size())
        cuts.push_back(uint32_t(s.size()));
    // Assembly gaps and other IUPAC uncertainty are preserved as private
    // intervals. Identical unknown symbols are not homology evidence.
    for (uint32_t i = 1; i < s.size(); ++i)
        if (knownBase(s[i]) != knownBase(s[i - 1]))
            cuts.push_back(i);
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    std::vector<std::pair<uint32_t, uint32_t>> result;
    if (o.min_span_tiles) {
        uint32_t begin=0;
        while (begin<s.size()) {
            uint32_t end=begin+1;bool known=knownBase(s[begin]);
            while (end<s.size() && knownBase(s[end])==known)++end;
            std::vector<uint32_t> proposed{0};
            auto it=std::upper_bound(cuts.begin(),cuts.end(),begin);
            for (;it!=cuts.end() && *it<end;++it)proposed.push_back(*it-begin);
            proposed.push_back(end-begin);
            // Canonical orientation makes thinning independent of the input
            // strand (apart from intrinsically ambiguous palindromic ties).
            bool reverse=false;
            if (known) for (uint32_t i=0;i<end-begin;++i) {
                char a=s[begin+i],b=COMPLEMENT[static_cast<unsigned char>(s[end-1-i])];
                if (a!=b) {reverse=b<a;break;}
            }
            auto selected=detail::minSpanPartition(std::move(proposed),o.min_match,o.max_tile,reverse);
            for (size_t j=1;j<selected.size();++j)
                result.push_back({begin+selected[j-1],begin+selected[j]});
            begin=end;
        }
        return result;
    }
    for (size_t i = 1; i < cuts.size(); ++i) {
        uint32_t a = cuts[i - 1], n = cuts[i] - a, parts = (n + o.max_tile - 1) / o.max_tile;
        bool rev = false;
        if (parts > 1) {
            auto sub = s.substr(a, n);
            rev = reverseComplement(sub) < sub;
        }
        uint32_t prev = a;
        for (uint32_t j = 1; j <= parts; ++j) {
            uint32_t end =
                a + (rev ? n - uint64_t(parts - j) * n / parts : uint64_t(j) * n / parts);
            result.push_back({prev, end});
            prev = end;
        }
    }
    return result;
}
struct Rep {
    std::string seq;
    std::vector<uint32_t> cuts;
    uint32_t collision = NONE;
    detail::ColumnConsensus profile;
    const std::string &matching() const {return profile.matching(seq);}
};
struct Exact {
    phmap::flat_hash_map<uint64_t, uint32_t> head;
    uint32_t lookup(const std::vector<Rep> &reps, const std::string &s) const {
        auto it = head.find(digest(s));
        if (it == head.end())
            return NONE;
        for (uint32_t id = it->second; id != NONE; id = reps[id].collision)
            if (reps[id].seq == s)
                return id;
        return NONE;
    }
    void insert(std::vector<Rep> &reps, uint32_t id) {
        auto h = digest(reps[id].seq);
        auto it = head.find(h);
        if (it != head.end())
            reps[id].collision = it->second;
        head[h] = id;
    }
};
struct Index {
    static constexpr uint32_t SHARDS = 256;
    struct alignas(64) Shard {
        phmap::flat_hash_map<uint64_t, detail::PositionList> heads;
        uint64_t postings = 0, omitted = 0, probes = 0, variants = 0;
    };
    std::array<Shard, SHARDS> shards;
    struct Request {
        uint64_t key;
        uint32_t block, encoded, copies; // copies == 0: representative, otherwise deduplicate
    };
    using Pending = std::array<std::vector<Request>, SHARDS>;
    uint64_t postingCount = 0;
    uint64_t omitted = 0;
    uint64_t dedupProbes = 0;
    uint64_t variants = 0;
    static uint32_t shardFor(uint64_t key) {
        // Low hash bits are biased by anchor sampling (usually divisible by 64).
        return uint32_t(mix(key) >> 32) & (SHARDS - 1);
    }
    const detail::PositionList *find(uint64_t key) const {
        const auto &heads = shards[shardFor(key)].heads;
        auto it = heads.find(key);
        return it == heads.end() ? nullptr : &it->second;
    }
    size_t keys() const {
        size_t result = 0;
        for (const auto &shard : shards)
            result += shard.heads.size();
        return result;
    }
    static void put(Shard &shard, const Request &r, const Options &o) {
        auto &l = shard.heads[r.key];
        if (r.copies)
            for (uint32_t p = l.size(); p > 0;) {
                ++shard.probes;
                const auto &entry = l.data()[--p];
                if (entry.block == r.block && entry.pos_direction == r.encoded)
                    return;
            }
        if (o.max_postings && l.size() >= o.max_postings) {
            // A full list never shrinks; each suppressed replay is also omitted.
            shard.omitted += r.copies ? r.copies : 1;
            return;
        }
        check(shard.postings < NONE, "anchor shard exceeds 32-bit posting capacity");
        l.push_back({r.block, r.encoded});
        ++shard.postings;
        shard.variants += r.copies != 0;
    }
    static void queue(Pending &pending, const Request &request) {
        pending[shardFor(request.key)].push_back(request);
    }
    void prepare(Pending &pending, const std::vector<Rep> &reps, size_t begin,
                 const Options &o, const std::vector<uint8_t> *excluded = nullptr) {
        // Contiguous chunks preserve representative/seed order independent of
        // worker scheduling. Parallel scanning does not mutate any hash table.
        size_t chunks = std::min(reps.size() - begin, size_t(o.threads) * 4);
        std::vector<std::vector<Request>> generated(chunks);
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t c = 0; c < chunks; ++c)
            try {
                size_t lo = begin + (reps.size() - begin) * c / chunks;
                size_t hi = begin + (reps.size() - begin) * (c + 1) / chunks;
                for (size_t id = lo; id < hi; ++id)
                    if (reps[id].seq.size() >= o.min_match && (!excluded || !(*excluded)[id]))
                        scanSeeds(reps[id].matching(), o.k, o.anchor_scale, [&](Seed s) {
                            generated[c].push_back(
                                {s.key, uint32_t(id), (s.pos << 1) | uint32_t(s.reverse), 0});
                        });
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &error : errors)
            check(error.empty(), error);
        for (const auto &chunk : generated)
            for (const auto &r : chunk)
                queue(pending, r);
    }
    void apply(Pending &pending, const Options &o) {
        std::vector<std::string> errors(o.threads);
        // One writer per shard. All requests for the same key retain their
        // original order, including representative-before-member precedence.
#pragma omp parallel for schedule(dynamic, 1)
        for (uint32_t s = 0; s < SHARDS; ++s)
            try {
                for (const auto &request : pending[s])
                    put(shards[s], request, o);
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &error : errors)
            check(error.empty(), error);
        postingCount = omitted = dedupProbes = variants = 0;
        for (const auto &shard : shards) {
            postingCount += shard.postings;
            omitted += shard.omitted;
            dedupProbes += shard.probes;
            variants += shard.variants;
        }
        check(postingCount <= NONE, "anchor index exceeds 32-bit posting capacity");
    }
    void release() {
        // After the last snapshot, only representatives and paths are needed.
        // Release worker-owned posting allocations on workers as well; retaining
        // them during export needlessly pressures the same allocator arenas.
#pragma omp parallel for schedule(dynamic, 1)
        for (uint32_t s = 0; s < SHARDS; ++s) {
            decltype(shards[s].heads) empty;
            shards[s].heads.swap(empty);
        }
    }
};
struct Work {
    uint64_t visits = 0, hits = 0, alignments = 0, aligned_bases = 0, accepted = 0, exact = 0,
             batch_shared = 0;
    uint64_t groups = 0, pruned_groups = 0, sorted_hits = 0, count_only_hits = 0;
    uint64_t alignment_failed = 0, alignment_length_rejected = 0,
             diagnostic_alignments = 0, alignment_cap_confirmed = 0;
    uint64_t batch_projections = 0, batch_project_accepted = 0, batch_project_rejected = 0,
             batch_nonroot_skipped = 0;
    uint64_t rescue_queries = 0, rescue_targets = 0, rescue_bases = 0;
    uint64_t dense_postings_offered = 0, dense_postings_kept = 0,
             dense_postings_shared = 0, dense_postings_target = 0, dense_postings_expanded = 0,
             dense_anchors_offered = 0, dense_anchors_kept = 0,
             dense_targets_competed = 0, dense_targets_hidden = 0,
             dense_alignments = 0, dense_aligned_bases = 0,
             dense_visits = 0, dense_hits = 0, dense_groups = 0, dense_pruned_groups = 0;
    uint64_t endpoint_searches = 0, endpoint_core_calls = 0, endpoint_wavefront_states = 0,
             endpoint_wavefront_bases = 0, endpoint_proposals = 0, endpoint_truncated = 0,
             endpoint_verified = 0, endpoint_anchor_rejected = 0, endpoint_recovered = 0;
    uint64_t evidence_original_candidates = 0, evidence_gap_queries = 0, evidence_gap_bases = 0,
             evidence_joint_candidates = 0, evidence_duplicate_candidates = 0;
    uint64_t terminal_checked = 0, terminal_trimmed = 0, terminal_rejected = 0,
             terminal_removed_bases = 0, terminal_project_checked = 0, terminal_project_trimmed = 0,
             terminal_rescue_checked = 0, terminal_rescue_trimmed = 0;
    uint64_t sketch_queries = 0, sketch_features = 0, sketch_visits = 0,
             sketch_groups = 0, sketch_selected = 0, sketch_empty_features = 0,
             sketch_empty_candidates = 0, sketch_fallbacks = 0, sketch_rejected_hits = 0;
    Work &operator+=(const Work &b) {
        visits += b.visits;
        hits += b.hits;
        alignments += b.alignments;
        aligned_bases += b.aligned_bases;
        accepted += b.accepted;
        exact += b.exact;
        batch_shared += b.batch_shared;
        groups += b.groups;
        pruned_groups += b.pruned_groups;
        sorted_hits += b.sorted_hits;
        count_only_hits += b.count_only_hits;
        alignment_failed += b.alignment_failed;
        alignment_length_rejected += b.alignment_length_rejected;
        diagnostic_alignments += b.diagnostic_alignments;
        alignment_cap_confirmed += b.alignment_cap_confirmed;
        batch_projections += b.batch_projections;
        batch_project_accepted += b.batch_project_accepted;
        batch_project_rejected += b.batch_project_rejected;
        batch_nonroot_skipped += b.batch_nonroot_skipped;
        rescue_queries += b.rescue_queries; rescue_targets += b.rescue_targets;
        rescue_bases += b.rescue_bases;
        dense_postings_offered += b.dense_postings_offered;
        dense_postings_kept += b.dense_postings_kept;
        dense_postings_shared += b.dense_postings_shared;
        dense_postings_target += b.dense_postings_target;
        dense_postings_expanded += b.dense_postings_expanded;
        dense_anchors_offered += b.dense_anchors_offered;
        dense_anchors_kept += b.dense_anchors_kept;
        dense_targets_competed += b.dense_targets_competed;
        dense_targets_hidden += b.dense_targets_hidden;
        dense_alignments += b.dense_alignments;
        dense_aligned_bases += b.dense_aligned_bases;
        dense_visits += b.dense_visits; dense_hits += b.dense_hits;
        dense_groups += b.dense_groups; dense_pruned_groups += b.dense_pruned_groups;
        endpoint_searches += b.endpoint_searches; endpoint_core_calls += b.endpoint_core_calls;
        endpoint_wavefront_states += b.endpoint_wavefront_states;
        endpoint_wavefront_bases += b.endpoint_wavefront_bases;
        endpoint_proposals += b.endpoint_proposals; endpoint_truncated += b.endpoint_truncated;
        endpoint_verified += b.endpoint_verified; endpoint_anchor_rejected += b.endpoint_anchor_rejected;
        endpoint_recovered += b.endpoint_recovered;
        evidence_original_candidates += b.evidence_original_candidates;
        evidence_gap_queries += b.evidence_gap_queries; evidence_gap_bases += b.evidence_gap_bases;
        evidence_joint_candidates += b.evidence_joint_candidates;
        evidence_duplicate_candidates += b.evidence_duplicate_candidates;
        terminal_checked += b.terminal_checked; terminal_trimmed += b.terminal_trimmed;
        terminal_rejected += b.terminal_rejected; terminal_removed_bases += b.terminal_removed_bases;
        terminal_project_checked += b.terminal_project_checked;
        terminal_project_trimmed += b.terminal_project_trimmed;
        terminal_rescue_checked += b.terminal_rescue_checked;
        terminal_rescue_trimmed += b.terminal_rescue_trimmed;
        sketch_queries += b.sketch_queries;
        sketch_features += b.sketch_features;
        sketch_visits += b.sketch_visits;
        sketch_groups += b.sketch_groups;
        sketch_selected += b.sketch_selected;
        sketch_empty_features += b.sketch_empty_features;
        sketch_empty_candidates += b.sketch_empty_candidates;
        sketch_fallbacks += b.sketch_fallbacks;
        sketch_rejected_hits += b.sketch_rejected_hits;
        return *this;
    }
};
struct SketchIndex {
    struct alignas(64) Shard {
        phmap::flat_hash_map<uint64_t, detail::PositionList> postings;
        uint64_t count = 0, omitted = 0;
    };
    std::array<Shard, Index::SHARDS> shards;
    std::vector<uint32_t> featureCounts;
    std::vector<std::vector<uint64_t>> currentFeatures; // Only used by optional mutable matching profiles.
    uint64_t count = 0, omitted = 0, keys = 0, records = 0;
    void add(const std::vector<Rep> &reps, size_t begin, const Options &o,
             const detail::CandidateSketcher &sketcher, const std::vector<uint8_t> *excluded = nullptr) {
        if (o.sketch == "none") return;
        featureCounts.resize(reps.size());
        std::vector<std::vector<uint64_t>> features(reps.size() - begin);
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = begin; i < reps.size(); ++i)
            try {
                if (reps[i].seq.size() >= o.min_match && (!excluded || !(*excluded)[i]))
                    features[i - begin] = sketcher.features(reps[i].matching());
                featureCounts[i] = features[i - begin].size();
            } catch (const std::exception &e) { errors[omp_get_thread_num()] = e.what(); }
        for (const auto &error : errors) check(error.empty(), error);
        struct Entry { uint64_t key; uint32_t block; };
        std::array<std::vector<Entry>, Index::SHARDS> pending;
        for (size_t i = begin; i < reps.size(); ++i) {
            records += featureCounts[i] != 0;
            for (auto key : features[i - begin])
                pending[Index::shardFor(key)].push_back({key, uint32_t(i)});
        }
        // Stable block order determines posting caps and tie breaks regardless
        // of thread scheduling; each shard has exactly one writer.
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t s = 0; s < Index::SHARDS; ++s)
            try {
                auto &shard = shards[s];
                for (const auto &entry : pending[s]) {
                    auto &list = shard.postings[entry.key];
                    if (o.sketch_postings && list.size() >= o.sketch_postings) {
                        ++shard.omitted;
                        continue;
                    }
                    list.push_back({entry.block, 0});
                    ++shard.count;
                }
                std::vector<Entry>{}.swap(pending[s]);
            } catch (const std::exception &e) { errors[omp_get_thread_num()] = e.what(); }
        for (const auto &error : errors) check(error.empty(), error);
        count = omitted = keys = 0;
        for (const auto &shard : shards) {
            count += shard.count; omitted += shard.omitted; keys += shard.postings.size();
        }
        if (o.representative_consensus) {
            currentFeatures.resize(reps.size());
            for (size_t i=begin;i<reps.size();++i)currentFeatures[i]=std::move(features[i-begin]);
        }
    }
    void refresh(const std::vector<Rep> &reps,const std::vector<uint32_t> &changed,
                 const Options &o,const detail::CandidateSketcher &sketcher) {
        if (o.sketch=="none" || changed.empty())return;
        check(currentFeatures.size()==reps.size(),"missing mutable sketch features");
        std::vector<std::vector<uint64_t>> features(changed.size());
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic,32)
        for (size_t i=0;i<changed.size();++i)try {
            features[i]=sketcher.features(reps[changed[i]].matching());
        } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
        for (const auto &e:errors)check(e.empty(),e);
        struct Entry {uint64_t key;uint32_t block;};
        std::array<std::vector<Entry>,Index::SHARDS> removed,added;
        for (size_t i=0;i<changed.size();++i) {
            auto id=changed[i];
            for (auto key:currentFeatures[id])removed[Index::shardFor(key)].push_back({key,id});
            for (auto key:features[i])added[Index::shardFor(key)].push_back({key,id});
            if (currentFeatures[id].empty() && !features[i].empty())++records;
            if (!currentFeatures[id].empty() && features[i].empty())--records;
            featureCounts[id]=features[i].size();currentFeatures[id]=std::move(features[i]);
        }
        // Replace, don't accumulate historical signatures. Remove first, then
        // append in stable block order with the same posting cap as insertion.
#pragma omp parallel for schedule(dynamic,1)
        for (size_t s=0;s<Index::SHARDS;++s)try {
            auto &shard=shards[s];
            for (auto entry:removed[s]) {
                auto found=shard.postings.find(entry.key);
                if (found==shard.postings.end())continue;
                shard.count-=found->second.eraseBlock(entry.block);
                if (!found->second.size())shard.postings.erase(found);
            }
            for (auto entry:added[s]) {
                auto &list=shard.postings[entry.key];
                if (o.sketch_postings && list.size()>=o.sketch_postings) {++shard.omitted;continue;}
                list.push_back({entry.block,0});++shard.count;
            }
        } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
        for (const auto &e:errors)check(e.empty(),e);
        count=omitted=keys=0;
        for (const auto &shard:shards) {count+=shard.count;omitted+=shard.omitted;keys+=shard.postings.size();}
    }
    const detail::PositionList *find(uint64_t key) const {
        const auto &table = shards[Index::shardFor(key)].postings;
        auto it = table.find(key);
        return it == table.end() ? nullptr : &it->second;
    }
    void release() {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t s = 0; s < Index::SHARDS; ++s) {
            decltype(shards[s].postings) empty;
            shards[s].postings.swap(empty);
        }
        std::vector<uint32_t>{}.swap(featureCounts);
        std::vector<std::vector<uint64_t>>{}.swap(currentFeatures);
    }
};
struct Match {
    uint32_t block, qb, qe, rb, re;
    bool reverse;
    Alignment alignment;
    bool rescued = false; // Provenance only; never changes acceptance.
};
struct Hit {
    uint32_t block, q, r;
    bool reverse;
};
struct Chain {
    uint32_t block, qb, qe, rb, re, support;
    bool reverse;
};
// Opt-in, query-local diagnostics: no shared stream or locking in the search.
// Candidate/chain ranges express possible evidence, not accepted homology.
struct SearchTrace {
    bool enabled = true;
    std::string rows;
    std::string prefix;
    uint32_t offset = 0;
    void event(const char *stage, uint32_t qb, uint32_t qe, uint32_t block,
               uint32_t rb, uint32_t re, bool reverse, const std::string &cigar = ".",
               uint64_t support = 0, uint64_t rank = 0) {
        if (!enabled) return;
        rows += prefix;
        rows += stage;
        rows += '\t';
        appendField(rows, qb + offset); appendField(rows, qe + offset); appendField(rows, block);
        appendField(rows, rb); appendField(rows, re);
        rows += reverse ? '-' : '+';
        rows += '\t'; rows += cigar; rows += '\t';
        appendField(rows, support); appendNumber(rows, rank); rows += '\n';
    }
};
std::vector<Match> selectMatches(std::vector<Match> matches, SearchTrace *trace,
                                 const char *rejectedStage) {
    std::sort(matches.begin(), matches.end(), [](const Match &a,const Match &b) {
        return std::tie(a.qb,a.qe,a.block,a.reverse,a.rb,a.re,a.alignment.cigar,a.rescued) <
               std::tie(b.qb,b.qe,b.block,b.reverse,b.rb,b.re,b.alignment.cigar,b.rescued);
    });
    std::vector<detail::WeightedInterval> intervals;
    intervals.reserve(matches.size());
    for (const auto &m:matches) {
        // Unit reward for an exact aligned column, unit cost for each edit.
        // The acceptance test remains unchanged; this only ranks verified paths.
        int64_t score=0;
        for (auto run:parse(m.alignment.cigar))
            score+=run.op=='=' ? int64_t(run.n) : -int64_t(run.n);
        intervals.push_back({m.qb,m.qe,score});
    }
    auto chosen=detail::selectIntervals(intervals);
    std::vector<bool> kept(matches.size(),false);
    for (auto i:chosen) kept[i]=true;
    if (trace) {
        for (size_t i=0;i<matches.size();++i) if (!kept[i]) {
            const auto &m=matches[i];
            trace->event(rejectedStage,m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar);
        }
    }
    std::vector<Match> selected;
    selected.reserve(chosen.size());
    for (auto i:chosen) selected.push_back(matches[i]);
    // A verified alternative may have an exclusive tail even if its complete
    // interval conflicts with the selected path. Only retain columns already
    // verified against the canonical target; never project an unverified tail.
    std::vector<size_t> alternatives;
    for (size_t i=0;i<matches.size();++i)if (!kept[i])alternatives.push_back(i);
    std::sort(alternatives.begin(),alternatives.end(),[&](size_t a,size_t b) {
        int64_t left=intervals[a].score*int64_t(matches[b].qe-matches[b].qb);
        int64_t right=intervals[b].score*int64_t(matches[a].qe-matches[a].qb);
        return left!=right ? left>right : a<b;
    });
    for (auto i:alternatives) {
        const auto &m=matches[i];std::vector<std::pair<uint32_t,uint32_t>> gaps;
        uint32_t cursor=m.qb;
        for (const auto &s:selected) {
            if (s.qe<=cursor)continue;
            if (s.qb>=m.qe)break;
            if (cursor<s.qb)gaps.push_back({cursor,s.qb});
            cursor=std::max(cursor,s.qe);
            if (cursor>=m.qe)break;
        }
        if (cursor<m.qe)gaps.push_back({cursor,m.qe});
        for (auto gap:gaps) {
            auto begin=m.reverse ? m.qe-gap.second : gap.first-m.qb;
            auto end=m.reverse ? m.qe-gap.first : gap.second-m.qb;
            auto slice=detail::sliceAlignment(parse(m.alignment.cigar),m.alignment.edits,begin,end);
            if (!slice.ok)continue; // Pure query insertions have no target column.
            Match child{m.block,gap.first,gap.second,m.rb+slice.rb,m.rb+slice.re,m.reverse,
                {true,slice.distance,cigarOf(slice.runs),std::move(slice.edits)},m.rescued};
            if (trace)trace->event("exclusive_verified_slice",child.qb,child.qe,child.block,
                                  child.rb,child.re,child.reverse,child.alignment.cigar);
            selected.push_back(std::move(child));
        }
        std::sort(selected.begin(),selected.end(),[](const Match &a,const Match &b) {
            return a.qb<b.qb;
        });
    }
    return selected;
}
#include "block_graph_evidence.inc"
Alignment measuredAlign(const std::string &r, const std::string &q, const Options &o, Work &w) {
    uint32_t proportional = uint32_t(std::floor((1 - o.identity) * std::max(r.size(), q.size()) + 1e-9));
    uint32_t budget = std::min(o.max_edits, proportional);
    Alignment result;
    if (std::max(r.size(), q.size()) - std::min(r.size(), q.size()) > budget)
        ++w.alignment_length_rejected;
    else {
        ++w.alignments;
        w.aligned_bases += r.size() + q.size();
        result = align(r, q, budget);
    }
    if (!result.ok) {
        ++w.alignment_failed;
        if (o.diagnose_search && proportional > budget) {
            ++w.diagnostic_alignments;
            // Evidence only: never return the more permissive alignment.
            if (align(r, q, proportional).ok) ++w.alignment_cap_confirmed;
        }
    }
    return result;
}
bool guardTerminal(const std::string &q, const std::string &r, uint32_t &qb, uint32_t &qe,
                   uint32_t &rb, uint32_t &re, Alignment &a, const Options &o, Work &w,
                   bool projection = false) {
    if (!o.terminal_window) return true;
    ++w.terminal_checked;
    w.terminal_project_checked += projection;
    auto bounds = detail::terminalBounds(parse(a.cigar),o.terminal_window,o.terminal_identity,o.k);
    if (!bounds.changed) return true;
    if (!bounds.ok || std::min(bounds.qe-bounds.qb,bounds.re-bounds.rb)<o.min_match) {
        ++w.terminal_rejected; return false;
    }
    uint32_t nqb=qb+bounds.qb,nqe=qb+bounds.qe,nrb=rb+bounds.rb,nre=rb+bounds.re;
    auto refined=measuredAlign(r.substr(nrb,nre-nrb),q.substr(nqb,nqe-nqb),o,w);
    // Re-alignment can choose another optimal CIGAR. Require its terminal
    // windows to pass too, rather than silently accepting a different bad end.
    if (!refined.ok || detail::terminalBounds(parse(refined.cigar),o.terminal_window,
                                             o.terminal_identity,o.k).changed) {
        ++w.terminal_rejected; return false;
    }
    ++w.terminal_trimmed; w.terminal_project_trimmed += projection;
    w.terminal_removed_bases += (qe-qb)-(nqe-nqb);
    qb=nqb;qe=nqe;rb=nrb;re=nre;a=std::move(refined);
    return true;
}
#include "block_graph_endpoints.inc"

// Match geometry is fixed by direct alignment against the matching reference.
// Re-encode substitutions against immutable stored DNA, without realigning or
// changing a single column. Insertions/deletions keep exactly their geometry.
void encodeStoredReference(const Rep &rep,const std::string &query,uint32_t qb,uint32_t rb,
                           Alignment &alignment) {
    if (!rep.profile.changed)return;
    std::vector<Run> runs;std::string edits;uint32_t q=qb,r=rb,distance=0;
    for (auto run:parse(alignment.cigar)) {
        if (run.op=='=' || run.op=='X') {
            for (uint32_t j=0;j<run.n;++j) {
                bool same=query[q+j]==rep.seq[r+j];
                addRun(runs,same ? '=' : 'X',1);
                if (!same) {edits+=query[q+j];++distance;}
            }
        } else {
            addRun(runs,run.op,run.n);distance+=run.n;
            if (run.op=='I')edits.append(query,q,run.n);
        }
        if (run.op!='D')q+=run.n;
        if (run.op!='I')r+=run.n;
    }
    alignment={true,distance,cigarOf(runs),std::move(edits)};
}
// MST/greedy's epoch + touched pattern, but bounded by active query candidates,
// not representatives * workers (which would be enormous for millions of blocks).
struct SearchScratch {
    struct Node {
        uint32_t q, r, next;
    };
    detail::EpochGroups candidates{1};
    detail::EpochGroups sketchCandidates{1};
    std::vector<uint32_t> shortlist;
    std::vector<Node> nodes;
    std::vector<Hit> hits;
    std::vector<Chain> chains;
    std::vector<uint32_t> score, parent;
    std::vector<uint8_t> used;
    void reset() {
        candidates.reset();
        nodes.clear();
    }
    size_t capacityBytes() const {
        return candidates.capacityBytes() + nodes.capacity() * sizeof(Node) +
               hits.capacity() * sizeof(Hit) + chains.capacity() * sizeof(Chain) +
               (score.capacity() + parent.capacity() + shortlist.capacity()) * sizeof(uint32_t) +
               used.capacity() + sketchCandidates.capacityBytes();
    }
};
struct TargetFilter {
    uint32_t begin = 0;
    const std::vector<uint8_t> *excluded = nullptr;
    const std::vector<uint32_t> *failed = nullptr;
    bool allows(uint32_t id) const {
        return id >= begin && (!excluded || !(*excluded)[id]) &&
               (!failed || !std::binary_search(failed->begin(), failed->end(), id));
    }
};
void sketchShortlist(const std::string &query, const SketchIndex &index,
                     const detail::CandidateSketcher &sketcher, const Options &o,
                     uint32_t before, SearchScratch &scratch, Work &work,
                     const TargetFilter *filter = nullptr) {
    ++work.sketch_queries;
    auto &groups = scratch.sketchCandidates;
    groups.reset();
    scratch.shortlist.clear();
    if (index.featureCounts.empty()) { ++work.sketch_empty_candidates; return; }
    auto features = sketcher.features(query);
    work.sketch_features += features.size();
    if (features.empty()) ++work.sketch_empty_features;
    for (auto key : features) {
        const auto *list = index.find(key);
        if (!list) continue;
        for (uint32_t p = 0; p < list->size(); ++p) {
            ++work.sketch_visits;
            uint32_t block = list->data()[p].block;
            if (block < before && (!filter || filter->allows(block))) ++groups.touch(block).count;
        }
    }
    work.sketch_groups += groups.groups.size();
    auto better = [&](const auto &a, const auto &b) {
        // BinDash bin agreement is monotone in its collision-corrected
        // Jaccard estimate. KSSD uses Jaccard of the sampled reduced tuples.
        uint64_t da = o.sketch == "bindash" ? features.size()
                         : features.size() + index.featureCounts[a.key] - a.count;
        uint64_t db = o.sketch == "bindash" ? features.size()
                         : features.size() + index.featureCounts[b.key] - b.count;
        if (uint64_t(a.count) * db != uint64_t(b.count) * da)
            return uint64_t(a.count) * db > uint64_t(b.count) * da;
        if (a.count != b.count) return a.count > b.count;
        return a.key < b.key;
    };
    size_t keep = o.sketch_candidates ? std::min(size_t(o.sketch_candidates), groups.groups.size())
                                      : groups.groups.size();
    std::partial_sort(groups.groups.begin(), groups.groups.begin() + keep, groups.groups.end(), better);
    for (size_t i = 0; i < keep; ++i) scratch.shortlist.push_back(groups.groups[i].key);
    std::sort(scratch.shortlist.begin(), scratch.shortlist.end());
    work.sketch_selected += keep;
    if (!keep) ++work.sketch_empty_candidates;
}
void chainHits(const std::vector<Hit> &hits, size_t begin, size_t end, const Options &o,
               SearchScratch &scratch, std::vector<Chain> &chains) {
    auto &score = scratch.score;
    auto &parent = scratch.parent;
    auto &used = scratch.used;
    score.assign(end - begin, 1);
    parent.assign(end - begin, NONE);
    used.assign(end - begin, 0);
    for (unsigned round = 0; round < 4; ++round) {
        uint32_t best = NONE;
        for (size_t i = begin; i < end; ++i) {
            size_t u = i - begin;
            if (used[u])
                continue;
            score[u] = 1;
            parent[u] = NONE;
            for (size_t j = i; j > begin && i - j < 64;) {
                --j;
                size_t v = j - begin;
                if (used[v] || hits[j].q >= hits[i].q || hits[j].r >= hits[i].r)
                    continue;
                int dq = int(hits[i].q - hits[j].q), dr = int(hits[i].r - hits[j].r);
                if (std::abs(dq - dr) > int(o.max_edits))
                    continue;
                if (score[v] + 1 > score[u]) {
                    score[u] = score[v] + 1;
                    parent[u] = uint32_t(v);
                }
            }
            if (best == NONE || score[u] > score[best])
                best = uint32_t(u);
        }
        if (best == NONE || score[best] < o.min_anchors)
            break;
        auto last = hits[begin + best];
        uint32_t first = best;
        while (parent[first] != NONE)
            first = parent[first];
        auto start = hits[begin + first];
        chains.push_back({start.block, start.q, last.q + o.k, start.r, last.r + o.k, score[best],
                          start.reverse});
        for (size_t u = 0; u < end - begin; ++u)
            if (hits[begin + u].q >= start.q && hits[begin + u].q < last.q + o.k)
                used[u] = true;
    }
}
enum class SearchMode { Path, Proposals, Whole };
std::vector<Match> search(const std::string &q, const std::vector<Rep> &reps, const Index &index,
                          const Exact &exact, const Options &o, Work &w, SearchScratch &scratch,
                          uint32_t before = NONE, SearchMode mode = SearchMode::Path, SearchTrace *trace = nullptr,
                          const SketchIndex *sketchIndex = nullptr,
                          const detail::CandidateSketcher *sketcher = nullptr,
                          uint32_t forceTarget = NONE, bool onlyTarget = false,
                          const TargetFilter *filter = nullptr, SearchEvidence *evidence = nullptr) {
    const bool full=mode==SearchMode::Whole;
    if (evidence) evidence->stable.clear();
    // Equality of a very short residual is not evidence of locus homology.
    // Preserve it as its own occurrence instead of joining unrelated 1-bp ends.
    if (q.size() < o.min_match || !knownSequence(q)) {
        if (trace) trace->event(q.size() < o.min_match ? "query_short" : "query_ambiguous", 0, q.size(), NONE, 0, 0, false);
        return {};
    }
    std::string rc = reverseComplement(q);
    bool reverse = rc < q;
    const auto &canonical = reverse ? rc : q;
    auto same = exact.lookup(reps, canonical);
    if (same != NONE && same < before && (!onlyTarget || same == forceTarget) &&
        (!filter || filter->allows(same))) {
        w.exact += q.size();
        if (trace)
            trace->event("exact", 0, q.size(), same, 0, q.size(), reverse,
                         std::to_string(q.size()) + "=");
        std::vector<Match> matches{{same,
                 0,
                 uint32_t(q.size()),
                 0,
                 uint32_t(q.size()),
                 reverse,
                 {true, 0, std::to_string(q.size()) + "=", ""}}};
        if (evidence)evidence->stable=matches;
        return matches;
    }
    bool filterSketch = sketchIndex != nullptr;
    if (filterSketch) {
        sketchShortlist(q, *sketchIndex, *sketcher, o, before, scratch, w, filter);
        if (forceTarget != NONE) {
            scratch.shortlist.push_back(forceTarget);
            std::sort(scratch.shortlist.begin(), scratch.shortlist.end());
            scratch.shortlist.erase(std::unique(scratch.shortlist.begin(), scratch.shortlist.end()),
                                    scratch.shortlist.end());
        }
        if (scratch.shortlist.empty()) {
            if (trace) trace->event("sketch_empty", 0, q.size(), NONE, 0, 0, false);
            if (!o.sketch_empty_fallback) return {};
            filterSketch = false;
            ++w.sketch_fallbacks;
        }
        if (trace)
            for (uint32_t block : scratch.shortlist)
                trace->event("sketch", 0, q.size(), block, 0, reps[block].seq.size(), false);
    }
    auto admitted = [&](uint32_t block) {
        if (filter && !filter->allows(block)) return false;
        if (onlyTarget && block != forceTarget) return false;
        if (!filterSketch || std::binary_search(scratch.shortlist.begin(), scratch.shortlist.end(), block))
            return true;
        ++w.sketch_rejected_hits;
        return false;
    };
    auto &chains = scratch.chains;
    chains.clear();
    if (o.reference_search) {
        // Original sort-all route retained as an executable differential oracle.
        auto &hits = scratch.hits;
        hits.clear();
        scanSeeds(q, o.k, o.anchor_scale, [&](Seed s) {
            auto found = index.find(s.key);
            if (!found)
                return;
            for (uint32_t p = found->size(); p > 0;) {
                ++w.visits;
                const auto a = found->data()[--p];
                if (a.block >= before)
                    continue;
                if (!admitted(a.block)) continue;
                bool rev = s.reverse != bool(a.pos_direction & 1);
                uint32_t qp = rev ? uint32_t(q.size()) - s.pos - o.k : s.pos;
                hits.push_back({a.block, qp, a.pos_direction >> 1, rev});
            }
        });
        w.hits += hits.size();
        w.sorted_hits += hits.size();
        std::sort(hits.begin(), hits.end(), [](const Hit &a, const Hit &b) {
            return std::tie(a.block, a.reverse, a.q, a.r) < std::tie(b.block, b.reverse, b.q, b.r);
        });
        for (size_t begin = 0; begin < hits.size();) {
            size_t end = begin + 1;
            while (end < hits.size() && hits[end].block == hits[begin].block &&
                   hits[end].reverse == hits[begin].reverse)
                ++end;
            ++w.groups;
            if (trace)
                trace->event("hits", 0, q.size(), hits[begin].block, 0,
                             reps[hits[begin].block].seq.size(), hits[begin].reverse, ".", uint32_t(end-begin));
            if (end - begin < o.min_anchors)
                ++w.pruned_groups;
            else if (full)
                chains.push_back({hits[begin].block, 0, uint32_t(q.size()), 0,
                                  uint32_t(reps[hits[begin].block].seq.size()),
                                  uint32_t(end - begin), hits[begin].reverse});
            else
                chainHits(hits, begin, end, o, scratch, chains);
            begin = end;
        }
    } else {
        scratch.reset();
        scanSeeds(q, o.k, o.anchor_scale, [&](Seed s) {
            auto found = index.find(s.key);
            if (!found)
                return;
            for (uint32_t p = found->size(); p > 0;) {
                ++w.visits;
                const auto a = found->data()[--p];
                if (a.block >= before)
                    continue;
                if (!admitted(a.block)) continue;
                ++w.hits;
                bool rev = s.reverse != bool(a.pos_direction & 1);
                auto &group = scratch.candidates.touch((uint64_t(a.block) << 1) | uint32_t(rev));
                check(group.count < NONE, "anchor support overflow");
                ++group.count;
                if (full) {
                    ++w.count_only_hits;
                    continue;
                }
                check(scratch.nodes.size() < NONE, "too many positional hits");
                uint32_t qp = rev ? uint32_t(q.size()) - s.pos - o.k : s.pos;
                scratch.nodes.push_back({qp, a.pos_direction >> 1, group.head});
                group.head = uint32_t(scratch.nodes.size() - 1);
            }
        });
        // This is the original minimum-support condition, not a new heuristic.
        // The reference's candidate ranking/budget is left unchanged below.
        w.groups += scratch.candidates.groups.size();
        std::sort(scratch.candidates.groups.begin(), scratch.candidates.groups.end(),
                  [](const auto &a, const auto &b) { return a.key < b.key; });
        for (const auto &group : scratch.candidates.groups) {
            if (trace)
                trace->event("hits", 0, q.size(), uint32_t(group.key >> 1), 0,
                             reps[group.key >> 1].seq.size(), bool(group.key & 1), ".", group.count);
            if (group.count < o.min_anchors) {
                ++w.pruned_groups;
                continue;
            }
            uint32_t block = uint32_t(group.key >> 1);
            bool rev = bool(group.key & 1);
            if (full) {
                chains.push_back({block, 0, uint32_t(q.size()), 0, uint32_t(reps[block].seq.size()),
                                  group.count, rev});
                continue;
            }
            auto &hits = scratch.hits;
            hits.clear();
            for (uint32_t n = group.head; n != NONE; n = scratch.nodes[n].next) {
                const auto &node = scratch.nodes[n];
                hits.push_back({block, node.q, node.r, rev});
            }
            w.sorted_hits += hits.size();
            std::sort(hits.begin(), hits.end(), [](const Hit &a, const Hit &b) {
                return std::tie(a.q, a.r) < std::tie(b.q, b.r);
            });
            chainHits(hits, 0, hits.size(), o, scratch, chains);
        }
    }
    std::sort(chains.begin(), chains.end(), [](const Chain &a, const Chain &b) {
        uint32_t as = std::min(a.qe - a.qb, a.re - a.rb), bs = std::min(b.qe - b.qb, b.re - b.rb);
        if (as != bs)
            return as > bs;
        if (a.support != b.support)
            return a.support > b.support;
        return std::tie(a.block, a.reverse, a.qb, a.rb) < std::tie(b.block, b.reverse, b.qb, b.rb);
    });
    std::vector<Match> result;
    uint32_t chainRank = 0;
    if (trace)
        for (const auto &c : chains)
            trace->event("chain", c.reverse ? q.size() - c.qe : c.qb,
                         c.reverse ? q.size() - c.qb : c.qe, c.block,
                         c.rb, c.re, c.reverse, ".", c.support, ++chainRank);
    uint32_t tried = 0;
    for (auto c : chains) {
        if (tried++ >= o.candidates)
            break;
        if (trace)
            trace->event("candidate", 0, q.size(), c.block, 0,
                         reps[c.block].seq.size(), c.reverse, ".", c.support, tried);
        const auto &s = c.reverse ? rc : q;
        const auto &r = reps[c.block].matching();
        uint32_t qb = c.qb, qe = c.qe, rb = c.rb, re = c.re;
        while (qb && rb && s[qb - 1] == r[rb - 1]) {
            --qb;
            --rb;
        }
        while (qe < s.size() && re < r.size() && s[qe] == r[re]) {
            ++qe;
            ++re;
        }
        // Try to cover short differing ends as well; retain the anchor-bounded
        // interval if those extensions would invalidate the alignment.
        uint32_t left = std::min(qb, rb),
                 right = std::min(uint32_t(s.size()) - qe, uint32_t(r.size()) - re);
        uint32_t aqb = qb - left, aqe = qe + right, arb = rb - left, are = re + right;
        const uint32_t coreQb=qb,coreQe=qe,coreRb=rb,coreRe=re;
        // The minimum is a property of a verified match, not of its exact
        // anchor core. A core shortened by terminal substitutions can still
        // support a full interval meeting every original acceptance criterion.
        if (std::min(aqe-aqb,are-arb)<o.min_match) {
            if (trace)trace->event("interval_short",c.reverse ? q.size()-aqe : aqb,
                c.reverse ? q.size()-aqb : aqe,c.block,arb,are,c.reverse,".",c.support,tried);
            continue;
        }
        auto a = measuredAlign(r.substr(arb, are - arb), s.substr(aqb, aqe - aqb), o, w);
        const bool maximalFailed=!a.ok;
        if (a.ok) {
            qb = aqb;
            qe = aqe;
            rb = arb;
            re = are;
        } else if ((left || right) && std::min(qe-qb,re-rb)>=o.min_match)
            a = measuredAlign(r.substr(rb, re - rb), s.substr(qb, qe - qb), o, w);
        bool terminalChecked=false;
        auto storedMatch=[&]() {
            auto stored=a;encodeStoredReference(reps[c.block],s,qb,rb,stored);
            return Match{c.block,c.reverse ? uint32_t(q.size())-qe : qb,
                         c.reverse ? uint32_t(q.size())-qb : qe,rb,re,c.reverse,std::move(stored)};
        };
        if (o.endpoint_search && !full && maximalFailed && (left || right)) {
            // Keep the old guarded core as incumbent. A failed endpoint
            // proposal must never erase a previously accepted core here.
            if (a.ok && !guardTerminal(s,r,qb,qe,rb,re,a,o,w)) a.ok=false;
            terminalChecked=true;
            if (evidence && a.ok) {
                auto original=storedMatch();
                evidence->stable.push_back(original);result.push_back(original);
                ++w.evidence_original_candidates;
                if (trace)trace->event("evidence_original",original.qb,original.qe,original.block,
                    original.rb,original.re,original.reverse,original.alignment.cigar,c.support,tried);
            }
            if (rescueEndpoints(r,s,c,coreQb,coreQe,coreRb,coreRe,o,w,qb,qe,rb,re,a) && trace)
                trace->event("endpoint_recovered",c.reverse ? q.size()-qe : qb,
                    c.reverse ? q.size()-qb : qe,c.block,rb,re,c.reverse,a.cigar,c.support,tried);
        }
        if (!a.ok) {
            if (trace) trace->event("alignment_rejected", c.reverse ? q.size()-qe : qb,
                c.reverse ? q.size()-qb : qe, c.block, rb, re, c.reverse, ".", c.support, tried);
            continue;
        }
        if (!terminalChecked && !guardTerminal(s,r,qb,qe,rb,re,a,o,w)) {
            if (trace) trace->event("terminal_rejected", c.reverse ? q.size()-qe : qb,
                c.reverse ? q.size()-qb : qe, c.block, rb, re, c.reverse, ".", c.support, tried);
            continue;
        }
        check(std::min(qe-qb,re-rb)>=o.min_match,"accepted match below minimum evidence length");
        if (evidence && !terminalChecked)evidence->stable.push_back(storedMatch());
        encodeStoredReference(reps[c.block],s,qb,rb,a);
        uint32_t fqb = c.reverse ? uint32_t(q.size()) - qe : qb,
                 fqe = c.reverse ? uint32_t(q.size()) - qb : qe;
        if (trace)
            trace->event("aligned", fqb, fqe, c.block, rb, re, c.reverse, a.cigar, c.support, tried);
        result.push_back({c.block, fqb, fqe, rb, re, c.reverse, std::move(a)});
    }
    // Within-batch targets are not canonical representatives yet. Keep their
    // verified alternatives until projection/direct validation has succeeded.
    if (evidence) {
        if (mode==SearchMode::Path)
            evidence->stable=selectMatches(std::move(evidence->stable),nullptr,"stable_overlap_rejected");
        std::sort(evidence->stable.begin(),evidence->stable.end(),[](const Match &a,const Match &b) {
            return std::tie(a.qb,a.block,a.reverse)<std::tie(b.qb,b.block,b.reverse);
        });
        auto count=result.size();result=deduplicateMatches(std::move(result));
        w.evidence_duplicate_candidates+=count-result.size();
    } else if (mode==SearchMode::Path) result=selectMatches(std::move(result),trace,"overlap_rejected");
    if (trace) for (const auto &m:result)
        trace->event("accepted",m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar);
    std::sort(result.begin(), result.end(), [](const Match &a, const Match &b) {
        return std::tie(a.qb, a.block, a.reverse) < std::tie(b.qb, b.block, b.reverse);
    });
    return result;
}
// Dense seeds are cached per immutable representative, but not expanded into
// another global posting index. Only Sketch-shortlisted targets of failed gaps
// are intersected with query seeds. This bounds work by active candidates.
struct RescueSeeds {
    std::vector<std::vector<Seed>> seeds;
    void add(const std::vector<Rep> &reps, size_t begin, const Options &o,
             const std::vector<uint8_t> *excluded = nullptr) {
        if (!o.rescue_anchor_scale) return;
        seeds.resize(reps.size());
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = begin; i < reps.size(); ++i) try {
            if (reps[i].seq.size() < o.min_match || (excluded && (*excluded)[i])) continue;
            scanSeeds(reps[i].matching(), o.k, o.rescue_anchor_scale,
                      [&](Seed s) { seeds[i].push_back(s); });
            std::sort(seeds[i].begin(), seeds[i].end(), [](const Seed &a, const Seed &b) {
                return std::tie(a.key, a.pos) < std::tie(b.key, b.pos);
            });
        } catch (const std::exception &e) { errors[omp_get_thread_num()] = e.what(); }
        for (const auto &e : errors) check(e.empty(), e);
    }
    void refresh(const std::vector<Rep> &reps,const std::vector<uint32_t> &changed,const Options &o) {
        if (!o.rescue_anchor_scale)return;
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic,32)
        for (size_t i=0;i<changed.size();++i)try {
            auto id=changed[i];auto &cached=seeds[id];cached.clear();
            scanSeeds(reps[id].matching(),o.k,o.rescue_anchor_scale,[&](Seed s) {cached.push_back(s);});
            std::sort(cached.begin(),cached.end(),[](const Seed &a,const Seed &b) {
                return std::tie(a.key,a.pos)<std::tie(b.key,b.pos);
            });
        } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
        for (const auto &e:errors)check(e.empty(),e);
    }
    uint64_t bytes() const {
        uint64_t n = seeds.capacity() * sizeof(std::vector<Seed>);
        for (const auto &s : seeds) n += s.capacity() * sizeof(Seed);
        return n;
    }
};
#include "block_graph_dense_capacity.inc"
std::vector<Match> rescueGaps(const std::string &query, std::vector<Match> primary,
        const std::vector<Rep> &reps, const Exact &exact, const RescueSeeds &cached,
        const SketchIndex &sketchIndex, const detail::CandidateSketcher &sketcher,
        const Options &o, Work &work, SearchScratch &scratch, uint32_t before,
        SearchTrace *trace, uint32_t forceTarget = NONE, const TargetFilter *filter = nullptr,
        const std::vector<Match> *gapCoverage = nullptr, bool deferSelection = false) {
    if (!o.rescue_anchor_scale) return primary;
    std::vector<Match> recovered;
    auto gap = [&](uint32_t lo, uint32_t hi) {
        if (hi - lo < o.min_match) return;
        auto q = query.substr(lo, hi-lo);
        if (!knownSequence(q)) return;
        ++work.rescue_queries;
        if (gapCoverage) {
            ++work.evidence_gap_queries;work.evidence_gap_bases+=hi-lo;
            if (trace)trace->event("evidence_gap",lo,hi,NONE,0,0,false);
        }
        sketchShortlist(q, sketchIndex, sketcher, o, before, scratch, work, filter);
        auto targets = scratch.shortlist;
        if (forceTarget != NONE) targets.push_back(forceTarget);
        std::sort(targets.begin(), targets.end());
        targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
        targets.erase(std::remove_if(targets.begin(), targets.end(), [&](uint32_t id) {
            return id >= reps.size() || id >= before || (filter && !filter->allows(id));
        }), targets.end());
        if (trace) for (auto target : targets)
            trace->event("rescue_sketch", lo, hi, target, 0, reps[target].seq.size(), false);
        work.rescue_targets += targets.size();
        if (targets.empty()) return;
        std::vector<Seed> qseeds;
        scanSeeds(q, o.k, o.rescue_anchor_scale, [&](Seed s) { qseeds.push_back(s); });
        std::sort(qseeds.begin(), qseeds.end(), [](const Seed &a, const Seed &b) { return a.key < b.key; });
        Index transient;
        auto options = o; options.anchor_scale = o.rescue_anchor_scale;
        buildDenseIndex(transient,qseeds,cached,targets,o,work,trace,lo,hi);
        // Candidate ranking, minimum support, edit acceptance and repeat
        // handling are the normal search rules, not truth-guided rescue.
        SearchTrace denseTrace;
        denseTrace.prefix = "rescue_attempt_"; denseTrace.offset = lo;
        auto checkedBefore = work.terminal_checked, trimmedBefore = work.terminal_trimmed;
        auto alignmentsBefore = work.alignments, alignedBasesBefore = work.aligned_bases;
        auto visitsBefore = work.visits, hitsBefore = work.hits;
        auto groupsBefore = work.groups, prunedBefore = work.pruned_groups;
        SearchEvidence denseEvidence;
        auto matches = search(q,reps,transient,exact,options,work,scratch,before,SearchMode::Path,
                              trace ? &denseTrace : nullptr,nullptr,nullptr,NONE,false,filter,
                              deferSelection ? &denseEvidence : nullptr);
        work.terminal_rescue_checked += work.terminal_checked-checkedBefore;
        work.terminal_rescue_trimmed += work.terminal_trimmed-trimmedBefore;
        work.dense_alignments += work.alignments-alignmentsBefore;
        work.dense_aligned_bases += work.aligned_bases-alignedBasesBefore;
        work.dense_visits += work.visits-visitsBefore;
        work.dense_hits += work.hits-hitsBefore;
        work.dense_groups += work.groups-groupsBefore;
        work.dense_pruned_groups += work.pruned_groups-prunedBefore;
        if (trace) trace->rows += denseTrace.rows;
        for (auto &m : matches) {
            m.qb += lo; m.qe += lo;
            m.rescued = true;
            work.rescue_bases += m.qe-m.qb;
            if (trace) trace->event("rescue_aligned",m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar);
            recovered.push_back(std::move(m));
        }
    };
    for (auto bounds:evidenceGaps(query.size(),gapCoverage ? *gapCoverage : primary,o.min_match))
        gap(bounds.first,bounds.second);
    for (auto &m : recovered) primary.push_back(std::move(m));
    std::sort(primary.begin(),primary.end(),[](const Match &a,const Match &b) {
        return std::tie(a.qb,a.qe,a.block)<std::tie(b.qb,b.qe,b.block);
    });
    return primary;
}

// One orchestration point for historical and within-batch searches. Extension
// hypotheses cannot cancel the old discovery schedule. They still compete
// normally at final selection; no old mapping is permanently locked.
std::vector<Match> searchWithRescue(const std::string &query,const std::vector<Rep> &reps,
        const Index &index,const Exact &exact,const RescueSeeds &cached,
        const SketchIndex &sketchIndex,const detail::CandidateSketcher &sketcher,
        const Options &o,Work &work,SearchScratch &scratch,uint32_t before=NONE,
        SearchMode mode=SearchMode::Path,SearchTrace *trace=nullptr,uint32_t forceTarget=NONE,
        const TargetFilter *filter=nullptr) {
    SearchEvidence evidence;auto capture=o.preserve_evidence ? &evidence : nullptr;
    auto matches=search(query,reps,index,exact,o,work,scratch,before,mode,trace,
        o.sketch=="none" ? nullptr : &sketchIndex,&sketcher,forceTarget,false,filter,capture);
    matches=rescueGaps(query,std::move(matches),reps,exact,cached,sketchIndex,sketcher,o,work,
        scratch,before,trace,forceTarget,filter,capture ? &capture->stable : nullptr,bool(capture));
    if (capture) {
        auto count=matches.size();matches=deduplicateMatches(std::move(matches));
        work.evidence_duplicate_candidates+=count-matches.size();
        work.evidence_joint_candidates+=matches.size();
        if (mode==SearchMode::Path)matches=selectMatches(std::move(matches),trace,"evidence_overlap_rejected");
        if (trace)for (const auto &m:matches)
            trace->event("evidence_selected",m.qb,m.qe,m.block,m.rb,m.re,m.reverse,m.alignment.cigar);
        std::sort(matches.begin(),matches.end(),[](const Match &a,const Match &b) {
            return std::tie(a.qb,a.qe,a.block)<std::tie(b.qb,b.qe,b.block);
        });
    }
    return matches;
}
struct BatchPlacement {
    Match match;
    bool created; // This interval created its canonical representative directly.
};
using BatchMappings = std::vector<std::vector<BatchPlacement>>;
struct FailedProjection {
    uint32_t qb, qe, block;
    uint64_t revision;
};
using FailedProjections = std::vector<std::vector<FailedProjection>>;

BatchMappings commitLocalMatches(const std::vector<Rep> &local,
                                const std::vector<std::vector<Match>> &proposals,
                                std::vector<Rep> &reps, Exact &exact, const Options &o,
                                std::vector<Work> &work, std::vector<SearchTrace> *traces,
                                FailedProjections *failed = nullptr) {
    BatchMappings maps(local.size());
    const size_t oldRepresentatives=reps.size();
    for (uint32_t i = 0; i < local.size(); ++i) {
        const auto &sequence = local[i].seq;
        auto traceMap=[&]() {
            if (traces)for (const auto &piece:maps[i]) {
                const auto &m=piece.match;
                (*traces)[i].event("commit_map",m.qb,m.qe,m.block,m.rb,m.re,m.reverse,
                                   m.alignment.cigar,piece.created ? 1 : 0);
            }
        };
        auto privateInterval = [&](uint32_t lo, uint32_t hi) {
            if (lo == hi) return;
            auto seq = sequence.substr(lo, hi - lo), rc = reverseComplement(seq);
            bool reverse = rc < seq;
            if (reverse) seq = std::move(rc);
            bool eligible = seq.size() >= o.min_match && knownSequence(seq);
            auto id = eligible ? exact.lookup(reps, seq) : NONE;
            bool created = id == NONE;
            if (created) {
                check(reps.size() < NONE, "too many partial representatives");
                id = uint32_t(reps.size());
                reps.push_back({std::move(seq), {0, hi - lo}, NONE});
                if (eligible) exact.insert(reps, id);
            }
            maps[i].push_back({{id, lo, hi, 0, hi - lo, reverse,
                              {true, 0, std::to_string(hi - lo) + "=", ""}}, created});
        };
        auto same = sequence.size() >= o.min_match && knownSequence(sequence)
                        ? exact.lookup(reps, sequence) : NONE;
        if (same != NONE) {
            maps[i].push_back({{same, 0, uint32_t(sequence.size()), 0, uint32_t(sequence.size()),
                               false, {true, 0, std::to_string(sequence.size()) + "=", ""}}, false});
            if (traces)(*traces)[i].event("commit_exact",0,sequence.size(),same,0,sequence.size(),
                                         false,std::to_string(sequence.size())+"=");
            traceMap();
            continue;
        }
        std::vector<Match> accepted;
        uint64_t candidateOrdinal=0;
        for (const auto &candidate : proposals[i]) {
            ++candidateOrdinal;
            check(candidate.block < i, "batch projection must target an earlier residual");
            // This one diagnostic stage uses a LOCAL target ID. All subsequent
            // commit stages use canonical IDs; support/rank link candidate/piece.
            if (traces)(*traces)[i].event("commit_source",candidate.qb,candidate.qe,candidate.block,
                candidate.rb,candidate.re,candidate.reverse,candidate.alignment.cigar,candidateOrdinal);
            auto querySpans = detail::alignmentSpans(candidate.qb, candidate.qe,
                candidate.rb, candidate.re, candidate.reverse, parse(candidate.alignment.cigar), true);
            uint64_t pieceOrdinal=0;
            for (const auto &target : maps[candidate.block]) {
                ++pieceOrdinal;
                const auto &t = target.match;
                if (candidate.rb >= t.qe || candidate.re <= t.qb) continue;
                if (traces)(*traces)[i].event("commit_target",t.qb,t.qe,t.block,t.rb,t.re,t.reverse,
                                            t.alignment.cigar,candidateOrdinal,pieceOrdinal);
                if (!target.created && o.batch_matching == "local") {
                    ++work[i].batch_nonroot_skipped;
                    continue;
                }
                Match projected;
                if (target.created && !t.reverse && candidate.rb >= t.qb && candidate.re <= t.qe) {
                    // The target interval is literally a substring of this new
                    // representative. Reuse the already directly verified CIGAR.
                    projected = candidate;
                    projected.block = t.block;
                    projected.rb = t.rb + candidate.rb - t.qb;
                    projected.re = t.rb + candidate.re - t.qb;
                } else {
                    auto repSpans = detail::alignmentSpans(t.qb, t.qe, t.rb, t.re,
                                                          t.reverse, parse(t.alignment.cigar), false);
                    auto p = detail::projectSpanOverlap(querySpans, repSpans);
                    ++work[i].batch_projections;
                    if (!p.ok) {
                        ++work[i].batch_project_rejected;
                        if (traces) (*traces)[i].event("project_no_shared_columns",candidate.qb,candidate.qe,
                                                     t.block,t.rb,t.re,candidate.reverse != t.reverse,".",candidateOrdinal,pieceOrdinal);
                        continue;
                    }
                    bool reverse = candidate.reverse != t.reverse;
                    auto query = sequence.substr(p.qb, p.qe - p.qb);
                    if (reverse) query = reverseComplement(query);
                    if (traces) {
                        (*traces)[i].event("projected", p.qb, p.qe, t.block, p.rb, p.re, reverse,".",candidateOrdinal,pieceOrdinal);
                        if (candidate.rescued) (*traces)[i].event("rescue_projected", p.qb, p.qe,
                                                                t.block, p.rb, p.re, reverse);
                    }
                    // Composition is a coordinate proposal only. Never transfer
                    // an approximate homology relationship without direct proof.
                    auto rememberFailure = [&]() {
                        if (failed) (*failed)[i].push_back({p.qb,p.qe,t.block,reps[t.block].profile.revision});
                    };
                    auto alignment = measuredAlign(reps[t.block].matching().substr(p.rb, p.re - p.rb),
                                                   query, o, work[i]);
                    if (!alignment.ok) {
                        rememberFailure();
                        ++work[i].batch_project_rejected;
                        if (traces) (*traces)[i].event("project_rejected", p.qb, p.qe, t.block,
                                                     p.rb, p.re, reverse,".",candidateOrdinal,pieceOrdinal);
                        continue;
                    }
                    uint32_t gqb=0,gqe=query.size(),grb=p.rb,gre=p.re;
                    if (!guardTerminal(query,reps[t.block].matching(),gqb,gqe,grb,gre,alignment,o,work[i],true)) {
                        rememberFailure();
                        ++work[i].batch_project_rejected;
                        if (traces) (*traces)[i].event("project_terminal_rejected",p.qb,p.qe,t.block,
                                                     p.rb,p.re,reverse,".",candidateOrdinal,pieceOrdinal);
                        continue;
                    }
                    uint32_t pqb=reverse ? p.qe-gqe : p.qb+gqb,
                             pqe=reverse ? p.qe-gqb : p.qb+gqe;
                    // min_match is a discovery-evidence threshold, not a
                    // minimum representation slice. A short projected child
                    // still needs direct verification AND the long candidate's
                    // composed column support, with no shifted/gap-filled ties.
                    if (std::min(p.qe-p.qb,p.re-p.rb)<o.min_match) {
                        auto direct=detail::alignmentSpans(pqb,pqe,grb,gre,reverse,
                                                           parse(alignment.cigar),false);
                        if (!detail::agreesWithProjection(querySpans,repSpans,direct)) {
                            rememberFailure();
                            ++work[i].batch_project_rejected;
                            if (traces) (*traces)[i].event("project_context_rejected",pqb,pqe,t.block,
                                                         grb,gre,reverse,alignment.cigar,candidateOrdinal,pieceOrdinal);
                            continue;
                        }
                    }
                    ++work[i].batch_project_accepted;
                    encodeStoredReference(reps[t.block],query,gqb,grb,alignment);
                    projected = {t.block, pqb, pqe, grb, gre, reverse, std::move(alignment)};
                }
                projected.rescued = candidate.rescued;
                if (traces)(*traces)[i].event("commit_validated",projected.qb,projected.qe,projected.block,
                    projected.rb,projected.re,projected.reverse,projected.alignment.cigar,candidateOrdinal,pieceOrdinal);
                accepted.push_back(std::move(projected));
            }
        }
        accepted=selectMatches(std::move(accepted),traces ? &(*traces)[i] : nullptr,
                               "commit_overlap_rejected");
        uint32_t end = 0;
        for (auto &m : accepted) {
            // Independent query intervals are required by the path encoding.
            check(m.qb>=end,"interval selection returned overlapping matches");
            privateInterval(end, m.qb);
            end = m.qe;
            if (traces) (*traces)[i].event("committed", m.qb, m.qe, m.block,
                                         m.rb, m.re, m.reverse, m.alignment.cigar);
            if (traces && m.rescued) (*traces)[i].event("rescue_committed", m.qb, m.qe, m.block,
                                                      m.rb, m.re, m.reverse, m.alignment.cigar);
            // Only new representatives can change during serial local commit.
            // Prior-batch profiles remain the immutable query snapshot.
            if (o.representative_consensus && m.block>=oldRepresentatives &&
                reps[m.block].seq.size()>=o.min_match) {
                auto &rep=reps[m.block];
                if (rep.profile.empty())rep.profile.exactCopy();
                auto q=sequence.substr(m.qb,m.qe-m.qb);
                if (m.reverse)q=reverseComplement(q);
                rep.profile.observe(rep.seq,m.rb,q,parse(m.alignment.cigar));
            }
            maps[i].push_back({std::move(m), false});
        }
        privateInterval(end, uint32_t(sequence.size()));
        traceMap();
    }
    return maps;
}

#include "block_graph_recheck.inc"

struct Contig {
    uint32_t genome;
    std::string name, seq;
};
class FastaReader {
    std::string path;
    gzFile f;
    kseq_t *ks;
    uint64_t records = 0;
public:
    explicit FastaReader(const std::string &p) : path(p), f(gzopen(p.c_str(), "rb")), ks(nullptr) {
        check(f, "cannot open input " + path);
        gzbuffer(f, 1 << 20);
        ks = kseq_init(f);
    }
    FastaReader(const FastaReader &) = delete;
    FastaReader &operator=(const FastaReader &) = delete;
    ~FastaReader() {
        kseq_destroy(ks);
        if (f) gzclose(f);
    }
    bool next(Contig &record, uint32_t genome) {
        if (!f) return false;
        const int status = kseq_read(ks);
        if (status >= 0) {
            check(ks->seq.l < UINT32_MAX, "contig exceeds 32-bit coordinates");
            std::string s(ks->seq.s, ks->seq.l);
            for (auto &c : s) {
                c = NORMALIZE[static_cast<unsigned char>(c)];
                check(c != 0, "non-IUPAC DNA base in input");
            }
            check(!s.empty(), "empty FASTA record in " + path);
            record = {genome, ks->name.s, std::move(s)};
            ++records;
            return true;
        }
        int error = 0;
        gzerror(f, &error);
        check(status == -1 && (error == Z_OK || error == Z_STREAM_END),
              "invalid/truncated FASTA in " + path);
        check(records > 0, "no sequences in " + path);
        const int closed = gzclose(f);
        f = nullptr;
        check(closed == Z_OK, "input close failed " + path);
        return false;
    }
};
std::vector<Contig> readFasta(const std::string &path, uint32_t genome) {
    FastaReader reader(path);
    std::vector<Contig> records;
    Contig record;
    while (reader.next(record, genome)) records.push_back(std::move(record));
    return records;
}
struct Task {
    uint64_t contig;
    uint32_t start;
    std::string seq;
    std::vector<Match> matches;
    Work work;
    uint64_t fingerprint = 0;
};
#include "block_graph_context.inc"
struct Residual {
    uint32_t task, qb, qe, local;
    bool reverse;
};
struct ContigInfo {
    uint64_t length, hash;
};
struct Slice {
    uint32_t child, qsize = 0;
    SliceRuns runs;
    std::string edits;
};
std::vector<Slice> splitOccurrence(const Rep &rep, uint32_t rb, uint32_t re,
                                   const SliceRuns &runs, std::string_view edits) {
    uint32_t child =
        uint32_t(std::lower_bound(rep.cuts.begin(), rep.cuts.end(), rb) - rep.cuts.begin());
    check(child < rep.cuts.size() - 1 && rep.cuts[child] == rb, "missing start boundary");
    std::vector<Slice> slices;
    uint32_t r = rb;
    size_t e = 0;
    for (auto run : runs) {
        uint32_t remaining = run.n;
        while (remaining) {
            while (child + 1 < rep.cuts.size() - 1 && r == rep.cuts[child + 1] && r < re)
                ++child;
            if (slices.empty() || slices.back().child != child)
                slices.push_back({child, 0, {}, {}});
            uint32_t n = run.op == 'I' ? remaining : std::min(remaining, rep.cuts[child + 1] - r);
            check(n > 0, "invalid CIGAR at block boundary");
            auto &slice = slices.back();
            addRun(slice.runs, run.op, n);
            if (run.op != 'D')
                slice.qsize += n;
            if (run.op == 'I' || run.op == 'X') {
                check(e <= edits.size() && n <= edits.size() - e, "split exceeds edits");
                slice.edits.append(edits.data() + e, n);
                e += n;
            }
            if (run.op != 'I')
                r += n;
            remaining -= n;
        }
    }
    check(r == re && e == edits.size(), "split CIGAR consumption mismatch");
    return slices;
}
#include "block_graph_snapshot_probe.inc"
struct SliceSummary {
    uint64_t count = 0, query = 0;
    uint32_t first = NONE, last = NONE;
};
SliceSummary summarizeSlices(const Rep &rep, uint32_t rb, uint32_t re, const SliceRuns &runs,
                             size_t editSize) {
    auto begin = std::lower_bound(rep.cuts.begin(), rep.cuts.end(), rb);
    auto end = std::lower_bound(rep.cuts.begin(), rep.cuts.end(), re);
    check(begin != rep.cuts.end() && *begin == rb && end != rep.cuts.end() && *end == re && rb < re,
          "missing interval boundaries");
    uint32_t r = rb, covered = uint32_t(begin - rep.cuts.begin());
    size_t edits = 0;
    SliceSummary result;
    auto childAt = [&](uint32_t position) {
        return uint32_t(std::upper_bound(rep.cuts.begin(), rep.cuts.end(), position) -
                        rep.cuts.begin() - 1);
    };
    for (auto run : runs) {
        if (run.op != 'I')
            check(run.n <= re - r, "CIGAR exceeds interval");
        if (run.op != 'D') {
            result.query += run.n;
            uint32_t lo = childAt(run.op == 'I' && r == re ? r - 1 : r);
            uint32_t hi = run.op == 'I' ? lo + 1 : childAt(r + run.n - 1) + 1;
            if (result.first == NONE)
                result.first = lo;
            result.last = hi - 1;
            if (hi > covered)
                result.count += hi - std::max(lo, covered);
            covered = std::max(covered, hi);
        }
        if (run.op == 'X' || run.op == 'I') {
            check(run.n <= editSize - edits, "CIGAR exceeds edits");
            edits += run.n;
        }
        if (run.op != 'I')
            r += run.n;
    }
    check(r == re && edits == editSize, "interval consumption mismatch");
    return result;
}
uint64_t exportPaths(const std::vector<Rep> &reps, const std::vector<uint64_t> &offsets,
                     const std::vector<ContigInfo> &contigInfos, const Options &o) {
    auto path = [&](const std::string &name) {
        return (std::filesystem::path(o.output) / name).string();
    };
    std::unique_ptr<GzipChunks> members, edges;
    if (!o.compact_paths) {
        members = std::make_unique<GzipChunks>(path("occurrences.tsv.gz"));
        edges = std::make_unique<GzipChunks>(path("edges.tsv.gz"));
        members->put(gzipMember("occurrence\tcontig\tstart\tend\tblock\tstrand\tcigar\tedits\n"));
        edges->put(gzipMember("contig\tfrom_occurrence\tto_occurrence\tfrom_block\tfrom_strand\tto_"
                              "block\tto_strand\n"));
    }
    GzIn in(path("intervals.tsv.gz"));
    uint64_t outputOccurrences = 0, currentContig = UINT64_MAX, position = 0,
             hash = 14695981039346656037ULL, previousBlock = 0;
    char previousStrand = '+';
    auto finishContig = [&]() {
        if (currentContig != UINT64_MAX) {
            check(position == contigInfos[currentContig].length, "final contig length mismatch");
            if (o.verify)
                check(hash == contigInfos[currentContig].hash, "final contig checksum mismatch");
        }
    };
    struct ExportRecord {
        uint64_t contig = 0, first = 0, count = 0, lastBlock = 0;
        uint32_t start = 0, end = 0, block = 0;
        char strand = '+';
        std::vector<Slice> slices;
        std::string sequence, memberText, edgeText;
    };
    // Reuse input-line allocations instead of allocating/freeing one string
    // serially for every historical occurrence. Large lines are released below
    // so a few pathological records cannot inflate every retained slot.
    std::vector<std::string> lines(32768);
    for (;;) {
        size_t lineCount = 0;
        uint64_t queryBytes = 0;
        while (lineCount < lines.size() && queryBytes < (8u << 20) &&
               in.line(lines[lineCount])) {
            auto fields = tabFields<9>(lines[lineCount]);
            auto begin = parseNumber<uint32_t>(fields[1]), end = parseNumber<uint32_t>(fields[2]);
            check(end > begin, "invalid query interval");
            queryBytes += end - begin;
            ++lineCount;
        }
        if (!lineCount)
            break;
        std::vector<ExportRecord> records(lineCount);
        std::vector<std::string> errors(o.threads);
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = 0; i < lineCount; ++i)
            try {
                auto &out = records[i];
                auto row = tabFields<9>(lines[i]);
                out.contig = parseNumber<uint64_t>(row[0]);
                out.start = parseNumber<uint32_t>(row[1]);
                out.end = parseNumber<uint32_t>(row[2]);
                out.block = parseNumber<uint32_t>(row[3]);
                uint32_t rb = parseNumber<uint32_t>(row[4]), re = parseNumber<uint32_t>(row[5]);
                check(row[6] == "+" || row[6] == "-", "invalid interval strand");
                out.strand = row[6][0];
                std::string_view edits = row[8] == "." ? std::string_view{} : row[8];
                check(out.block < reps.size() && out.contig < contigInfos.size(),
                      "invalid interval ID");
                const auto &r = reps[out.block];
                check(rb < re && re <= r.seq.size() && out.start < out.end &&
                          out.end <= contigInfos[out.contig].length,
                      "invalid interval coordinates");
                auto runs = parse(row[7]);
                auto summary = summarizeSlices(r, rb, re, runs, edits.size());
                check(summary.count > 0 && summary.query == out.end - out.start,
                      "interval query length mismatch");
                if (o.verify)
                    out.sequence.reserve(out.end - out.start);
                if (o.compact_paths) {
                    out.count = summary.count;
                    out.lastBlock =
                        offsets[out.block] + (out.strand == '-' ? summary.first : summary.last);
                    if (o.verify)
                        appendReconstructed(out.sequence,
                                            std::string_view(r.seq).substr(rb, re - rb), runs,
                                            edits, out.strand == '-');
                    continue;
                }
                out.slices = splitOccurrence(r, rb, re, runs, edits);
                if (out.strand == '-')
                    std::reverse(out.slices.begin(), out.slices.end());
                uint32_t length = 0;
                for (const auto &slice : out.slices)
                    if (slice.qsize) {
                        ++out.count;
                        length += slice.qsize;
                        out.lastBlock = offsets[out.block] + slice.child;
                        if (o.verify) {
                            appendReconstructed(out.sequence,
                                                std::string_view(r.seq).substr(
                                                    r.cuts[slice.child],
                                                    r.cuts[slice.child + 1] - r.cuts[slice.child]),
                                                slice.runs, slice.edits, out.strand == '-');
                        }
                    }
                check(out.count > 0 && length == out.end - out.start,
                      "split occurrence length mismatch");
                check(out.count == summary.count, "compact/expanded occurrence count mismatch");
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        uint64_t next = outputOccurrences;
        for (auto &record : records) {
            record.first = next;
            next += record.count;
        }
        if (!o.compact_paths) {
#pragma omp parallel for schedule(dynamic, 32)
            for (size_t i = 0; i < records.size(); ++i)
                try {
                    auto &out = records[i];
                    uint64_t id = out.first, prev = i ? records[i - 1].lastBlock : previousBlock;
                    char prevStrand = i ? records[i - 1].strand : previousStrand;
                    uint32_t pos = out.start;
                    out.memberText.reserve(out.count * 64);
                    out.edgeText.reserve(out.count * 60);
                    for (const auto &slice : out.slices)
                        if (slice.qsize) {
                            uint64_t child = offsets[out.block] + slice.child;
                            appendField(out.memberText, id);
                            appendField(out.memberText, out.contig);
                            appendField(out.memberText, pos);
                            appendField(out.memberText, pos + slice.qsize);
                            appendField(out.memberText, child);
                            out.memberText += out.strand;
                            out.memberText += '\t';
                            out.memberText += cigarOf(slice.runs);
                            out.memberText += '\t';
                            out.memberText += slice.edits.empty() ? "." : slice.edits;
                            out.memberText += '\n';
                            if (pos > 0) {
                                appendField(out.edgeText, out.contig);
                                appendField(out.edgeText, id - 1);
                                appendField(out.edgeText, id);
                                appendField(out.edgeText, prev);
                                out.edgeText += prevStrand;
                                out.edgeText += '\t';
                                appendField(out.edgeText, child);
                                out.edgeText += out.strand;
                                out.edgeText += '\n';
                            }
                            pos += slice.qsize;
                            prev = child;
                            prevStrand = out.strand;
                            ++id;
                        }
                } catch (const std::exception &e) {
                    errors[omp_get_thread_num()] = e.what();
                }
            for (const auto &e : errors)
                check(e.empty(), e);
        }
        // FNV is order-sensitive within a contig, but separate contigs are
        // independent. Only the first group may carry a partial checksum from
        // the preceding export buffer.
        std::vector<size_t> groupsStart{0};
        for (size_t i = 1; i < records.size(); ++i)
            if (records[i].contig != records[i - 1].contig) {
                check(records[i].contig == records[i - 1].contig + 1, "nonconsecutive contigs");
                groupsStart.push_back(i);
            }
        groupsStart.push_back(records.size());
        if (records[0].contig != currentContig) {
            finishContig();
            check(records[0].contig == (currentContig == UINT64_MAX ? 0 : currentContig + 1),
                  "missing contig");
        }
        std::vector<uint64_t> groupHashes(groupsStart.size() - 1),
            groupEnds(groupsStart.size() - 1);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t group = 0; group < groupHashes.size(); ++group)
            try {
                size_t begin = groupsStart[group], end = groupsStart[group + 1];
                uint64_t id = records[begin].contig;
                bool carry = group == 0 && id == currentContig;
                uint64_t pos = carry ? position : 0, h = carry ? hash : 14695981039346656037ULL;
                for (size_t i = begin; i < end; ++i) {
                    check(pos == records[i].start, "final path has a gap/overlap");
                    if (o.verify)
                        h = digest(records[i].sequence, h);
                    pos = records[i].end;
                }
                if (group + 1 < groupHashes.size() || pos == contigInfos[id].length) {
                    check(pos == contigInfos[id].length, "final contig length mismatch");
                    if (o.verify)
                        check(h == contigInfos[id].hash, "final contig checksum mismatch");
                }
                groupHashes[group] = h;
                groupEnds[group] = pos;
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        currentContig = records.back().contig;
        position = groupEnds.back();
        hash = groupHashes.back();
        if (!o.compact_paths) {
            // Independent gzip members permit parallel compression without changing
            // the decoded TSV stream. Emit members in a deterministic order.
            uint32_t groups = std::min({o.threads, 32u, uint32_t(records.size())});
            std::vector<std::string> memberChunks(groups), edgeChunks(groups);
#pragma omp parallel for schedule(dynamic, 1)
            for (uint32_t job = 0; job < 2 * groups; ++job)
                try {
                    uint32_t group = job / 2;
                    bool edge = job & 1;
                    std::string buffer;
                    size_t begin = records.size() * group / groups,
                           end = records.size() * (group + 1) / groups;
                    for (size_t j = begin; j < end; ++j)
                        buffer += edge ? records[j].edgeText : records[j].memberText;
                    (edge ? edgeChunks[group] : memberChunks[group]) = gzipMember(buffer);
                } catch (const std::exception &e) {
                    errors[omp_get_thread_num()] = e.what();
                }
            for (const auto &e : errors)
                check(e.empty(), e);
            for (uint32_t group = 0; group < groups; ++group) {
                members->put(memberChunks[group]);
                edges->put(edgeChunks[group]);
            }
        }
        outputOccurrences = next;
        previousBlock = records.back().lastBlock;
        previousStrand = records.back().strand;
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = 0; i < records.size(); ++i) {
            records[i] = ExportRecord{};
            if (lines[i].capacity() > 1024)
                std::string{}.swap(lines[i]);
        }
    }
    finishContig();
    check(currentContig != UINT64_MAX && currentContig + 1 == contigInfos.size(),
          "missing final contigs");
    if (members)
        members->close();
    if (edges)
        edges->close();
    return outputOccurrences;
}
void writeFormat(const Options &o) {
    std::ofstream file((std::filesystem::path(o.output) / "format.tsv").string());
    file << "key\tvalue\nformat\trabbit-block-graph\nversion\t2\npath_encoding\t"
         << (o.compact_paths ? "intervals" : "expanded")
         << "\ninput_unit\t" << o.input_unit
         << "\nmatching_reference\t" << (o.representative_consensus ? "substitution-consensus" : "actual-representative")
         << "\ngenome_column_meaning\tinput unit ID (not a biological genome count)"
         << "\ninterval_columns\tcontig,start,end,parent,ref_start,ref_end,strand,cigar,edits\n";
    file.flush();
    check(bool(file), "cannot write graph format metadata");
}
} // namespace

std::string reverseComplement(const std::string &s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i)
        r[s.size() - 1 - i] = complement(s[i]);
    return r;
}
Alignment align(const std::string &r, const std::string &q, uint32_t budget) {
    check(r.size() < INT32_MAX && q.size() < INT32_MAX, "alignment interval too large");
    int n = int(r.size()), m = int(q.size());
    if (std::abs(n - m) > int(budget))
        return {};
    if (r == q)
        return {true, 0, r.empty() ? "" : std::to_string(r.size()) + "=", ""};
    budget = std::min(budget, uint32_t(std::max(n, m)));
    int width = int(2 * budget + 3), offset = int(budget + 1), bad = -1000000000;
    std::vector<std::vector<int>> wave;
    std::vector<std::vector<char>> trace;
    wave.emplace_back(width, bad);
    trace.emplace_back(width, 0);
    int initial = 0;
    while (initial < n && initial < m && r[initial] == q[initial])
        ++initial;
    wave[0][offset] = initial;
    int terminal = -1;
    for (uint32_t d = 1; d <= budget; ++d) {
        wave.emplace_back(width, bad);
        trace.emplace_back(width, 0);
        for (int k = -int(d); k <= int(d); ++k) {
            int best = bad;
            char op = 0;
            auto take = [&](int old, int dx, int dy, char candidate) {
                if (old < 0)
                    return;
                int prevk = k - dx + dy, oldy = old - prevk;
                if (oldy < 0 || old > n || oldy > m || old + dx > n || oldy + dy > m)
                    return;
                if (old + dx > best) {
                    best = old + dx;
                    op = candidate;
                }
            };
            take(wave[d - 1][offset + k], 1, 1, 'X');
            take(wave[d - 1][offset + k - 1], 1, 0, 'D');
            take(wave[d - 1][offset + k + 1], 0, 1, 'I');
            if (best < 0)
                continue;
            int y = best - k;
            while (best < n && y < m && r[best] == q[y]) {
                ++best;
                ++y;
            }
            wave[d][offset + k] = best;
            trace[d][offset + k] = op;
            if (best == n && y == m)
                terminal = int(d);
        }
        if (terminal >= 0)
            break;
    }
    if (terminal < 0)
        return {};
    std::string ops;
    int x = n, y = m, k = n - m;
    for (int d = terminal; d > 0; --d) {
        char op = trace[d][offset + k];
        int previous = k + (op == 'D' ? -1 : op == 'I' ? 1 : 0);
        int px = wave[d - 1][offset + previous];
        int after = px + (op == 'I' ? 0 : 1);
        while (x > after) {
            ops += '=';
            --x;
            --y;
        }
        ops += op;
        if (op != 'I')
            --x;
        if (op != 'D')
            --y;
        k = previous;
    }
    while (x > 0 && y > 0) {
        ops += '=';
        --x;
        --y;
    }
    check(x == 0 && y == 0, "wavefront traceback failed");
    std::reverse(ops.begin(), ops.end());
    std::vector<Run> runs;
    std::string edits;
    size_t pos = 0;
    for (char op : ops) {
        addRun(runs, op, 1);
        if (op == 'X' || op == 'I')
            edits += q[pos];
        if (op != 'D')
            ++pos;
    }
    return {true, uint32_t(terminal), cigarOf(runs), std::move(edits)};
}
std::string reconstruct(const std::string &ref, const std::string &cigar,
                        const std::string &edits) {
    std::string q;
    q.reserve(ref.size());
    appendReconstructed(q, ref, parse(cigar), edits);
    return q;
}

void build(const Options &o) {
    check(o.input_unit == "record" || o.input_unit == "file", "invalid input unit");
    const bool recordUnits = o.input_unit == "record";
    check(std::isfinite(o.terminal_identity) && o.terminal_identity > 0 && o.terminal_identity <= 1 &&
          (!o.terminal_window || (o.terminal_window >= o.k && o.terminal_window <= 4096 &&
                                 o.batch_matching != "whole")),
          "terminal check requires window k..4096, identity in (0,1], local/verified matching");
    check(!o.rescue_anchor_scale || (o.rescue_anchor_scale < o.anchor_scale && o.sketch != "none" &&
          o.batch_matching != "whole"), "rescue requires denser anchors, a Sketch backend and local/verified matching");
    check(o.rescue_postings == "shared" || o.rescue_postings == "target" || o.rescue_postings == "expanded",
          "invalid dense posting mode");
    check(o.batch_matching == "whole" || o.batch_matching == "local" || o.batch_matching == "verified",
          "invalid batch matching mode");
    check(!o.representative_consensus || o.batch_matching=="verified",
          "representative consensus requires verified batch matching");
    check(!o.postcommit_recheck || (o.batch_matching=="verified" && o.within_batch),
          "postcommit recheck requires verified within-batch matching");
    check(!o.context_rescue || (o.batch_matching=="verified" && uint64_t(o.max_tile)>=3ULL*o.min_match),
          "context rescue requires verified matching and max-tile >= 3 * min-match");
    check(!o.endpoint_search || o.batch_matching!="whole",
          "endpoint search requires local or verified matching");
    check(!o.preserve_evidence || (o.endpoint_search && o.batch_matching!="whole"),
          "evidence preservation requires endpoint search and local/verified matching");
    check(!o.diagnose_search || (o.max_tile <= 8192 && o.identity >= .9),
          "diagnostic alignments require max-tile<=8192 and identity>=0.9");
    check(o.batch && o.threads && o.threads <= 1024,
          "batch and threads must be positive (threads <=1024)");
    check(o.k >= 7 && o.k <= 31 && (o.k & 1), "k must be odd, 7..31");
    check(o.anchor_scale && o.tile_scale && o.max_tile >= o.k && o.max_tile <= 100000,
          "invalid sampling/tile options");
    check(o.min_match >= o.k && o.min_anchors >= 2 && o.candidates > 0,
          "invalid candidate options");
    check(!o.min_span_tiles || uint64_t(o.max_tile)>=2ULL*o.min_match,
          "minimum-span tiling requires max-tile >=2*min-match");
    check(o.identity > 0 && o.identity <= 1 && o.max_edits <= 4096, "invalid alignment options");
    namespace fs = std::filesystem;
    check(!fs::exists(o.output), "output already exists: " + o.output);
    std::ifstream input(o.list);
    check(bool(input), "cannot open list " + o.list);
    std::vector<std::string> files;
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty() || line[0] == '#')
            continue;
        fs::path p = line;
        if (!fs::exists(p) && p.is_relative())
            p = fs::path(o.list).parent_path() / p;
        check(fs::is_regular_file(p), "missing input " + p.string());
        files.push_back(fs::absolute(p).string());
        if (o.limit && files.size() == o.limit)
            break;
    }
    check(!files.empty(), "empty input list");
    check(files.size() < NONE, "too many input genomes");
    fs::create_directories(o.output);
    SnapshotProbe snapshotProbe(o);
    const auto start = Clock::now();
    omp_set_dynamic(0);
    omp_set_num_threads(int(o.threads));
    auto sketchStarted = Clock::now();
    detail::CandidateSketcher sketcher(o);
    double sketchSetupTime = elapsed(sketchStarted), sketchIndexTime = 0;
    uint64_t localSketchPostings = 0, localSketchOmitted = 0;
    auto path = [&](const std::string &name) { return (fs::path(o.output) / name).string(); };
    if (o.sketch != "none") {
        std::ofstream config(path("sketch.tsv"));
        config << "parameter\tvalue\nbackend\t" << o.sketch << "\nimplementation\tRabbitSketch\n"
               << "sketch_k\t" << o.sketch_k << "\nbindash_bins\t" << o.sketch_bins
               << "\nbindash_bits\t16\nseed\t42\nkssd_drlevel\t" << o.kssd_drlevel
               << "\nkssd_half_subk\t" << o.kssd_subk << "\nkssd_shuffle_fingerprint\t"
               << sketcher.shuffleFingerprint() << "\ncandidates\t" << o.sketch_candidates
               << "\npostings_cap\t" << o.sketch_postings << "\nempty_fallback\t"
               << o.sketch_empty_fallback
               << "\nindex_scope\trepresentative and batch-residual sequences; no member-variant sketches\n";
        config.flush(); check(bool(config), "cannot write sketch configuration");
    }
    std::ofstream manifest(path("manifest.tsv")), contigFile(path("contigs.tsv")),
        sources(path("sequence_sources.tsv")), inputFiles(path("input_files.tsv")),
        batches(path("batches.tsv"));
    check(manifest && contigFile && sources && inputFiles && batches, "cannot create metadata outputs");
    manifest << "genome\tpath\n";
    inputFiles << "source_file\tpath\n";
    sources << "contig\tunit\tsource_file\tsource_record\n";
    for (size_t i = 0; i < files.size(); ++i) {
        inputFiles << i << '\t' << files[i] << '\n';
        if (!recordUnits) manifest << i << '\t' << files[i] << '\n';
    }
    contigFile << "contig\tgenome\tname\tlength\tfnv1a64\n";
    batches << (recordUnits ? "batch\tsequences" : "batch\tgenomes")
            << "\tbases\trepresentatives\tread_s\tquery_s\twithin_s\tcommit_s\tindex_"
               "s\tposting_visits\talignments\taligned_bases\tmatched_bases\tbatch_shared_"
               "bases\trss_kib\tcleanup_s\n";
    GzipChunks spool(path("intervals.tsv.gz"));
    std::ofstream traceOrigins, traceSearch, traceBatches;
    if (o.trace_search) {
        traceOrigins.open(path("trace_origins.tsv"));
        traceSearch.open(path("trace_search.tsv"));
        traceBatches.open(path("trace_batches.tsv"));
        check(traceOrigins && traceSearch && traceBatches, "cannot create trace outputs");
        traceOrigins << "node\tcontig\tstart\tend\tstrand\n";
        traceSearch << "query\ttarget_space\tstage\tqb\tqe\tblock\trb\tre\tstrand\tcigar\tsupport\trank\tcoordinate_query\n";
        traceBatches << "batch\tfirst_genome\tgenomes\tsnapshot_representatives\tqueries\tlocal_residuals\n";
    }
    auto traceOrigin = [&](const std::string &node, uint64_t contig, uint32_t begin,
                           uint32_t end, bool reverse) {
        if (o.trace_search)
            traceOrigins << node << '\t' << contig << '\t' << begin << '\t' << end
                         << '\t' << (reverse ? '-' : '+') << '\n';
    };
    auto traceRows = [&](const std::string &node, const std::string &space,
                         const SearchTrace &trace, const std::vector<uint32_t> *remap = nullptr,
                         const std::string &retiredSpace = "") {
        size_t start = 0;
        std::string sourceTarget;
        while (start < trace.rows.size()) {
            auto end = trace.rows.find('\n', start);
            auto row=trace.rows.substr(start,end+1-start);
            std::string targetSpace=space;
            std::string coordinateQuery=node;
            // Source proposals address the within-batch library, not the
            // canonical representatives used by all other commit events.
            const bool localSource=row.compare(0,14,"commit_source\t")==0;
            if (localSource) {
                auto split=node.rfind('_');
                check(split!=std::string::npos && node[0]=='L',"invalid local commit trace node");
                targetSpace=node.substr(0,split+1);
                auto fields=tabFields<10>(row);
                sourceTarget=targetSpace+std::string(fields[3]);
            }
            if (row.compare(0,14,"commit_target\t")==0) {
                check(!sourceTarget.empty(),"target map trace without source proposal");
                // query owns this diagnostic event; the target-map CIGAR has
                // its own explicit local coordinate system.
                coordinateQuery=sourceTarget;
            }
            if (!localSource && remap && !remap->empty()) {
                size_t begin=0;
                for (unsigned i=0;i<3;++i)begin=row.find('\t',begin)+1;
                auto stop=row.find('\t',begin);
                auto id=parseNumber<uint32_t>(std::string_view(row).substr(begin,stop-begin));
                if (id!=NONE) {
                    check(id<remap->size(),"trace target outside recheck remap");
                    if ((*remap)[id]==NONE)targetSpace=retiredSpace;
                    else row.replace(begin,stop-begin,std::to_string((*remap)[id]));
                }
            }
            row.pop_back();
            traceSearch << node << '\t' << targetSpace << '\t' << row << '\t' << coordinateQuery << '\n';
            start = end + 1;
        }
    };
    std::vector<Rep> reps;
    Index index;
    SketchIndex sketchIndex;
    RescueSeeds rescueSeeds;
    Exact exact;
    std::vector<ContigInfo> contigInfos;
    Work totals;
    PostcommitStats postcommit;
    ObservedContexts contexts;
    std::vector<SearchScratch> searchScratch(o.threads);
    uint64_t bases = 0, occurrences = 0, variantPostings = 0;
    uint64_t queryTasks = 0, distinctQueries = 0, reusedQueryBases = 0;
    uint64_t variantSeedRecords = 0, reusedVariantSeeds = 0;
    double readTime = 0, queryTime = 0, withinTime = 0, commitTime = 0, indexTime = 0,
           cleanupTime = 0;
    double queryGroupTime = 0, queryExecuteTime = 0, queryScatterTime = 0;
    size_t sourceFile = 0, sourceRecord = 0, totalUnits = 0;
    std::unique_ptr<FastaReader> recordReader;
    for (size_t batchStart = 0; ; batchStart += o.batch) {
        auto timer = Clock::now();
        if (!recordUnits && batchStart >= files.size()) break;
        std::vector<std::vector<Contig>> genomes;
        // Streaming record mode never concatenates contigs or loads a whole
        // multi-record file just to fill a batch. Duplicate names remain distinct.
        if (recordUnits) {
            while (genomes.size() < o.batch && sourceFile < files.size()) {
                if (!recordReader) {
                    recordReader = std::make_unique<FastaReader>(files[sourceFile]);
                    sourceRecord = 0;
                }
                check(batchStart + genomes.size() < NONE, "too many input sequences");
                Contig record;
                const auto unit = uint32_t(batchStart + genomes.size());
                if (!recordReader->next(record, unit)) {
                    recordReader.reset();
                    ++sourceFile;
                    continue;
                }
                sources << unit << '\t' << unit << '\t' << sourceFile << '\t' << sourceRecord++ << '\n';
                manifest << unit << '\t' << files[sourceFile] << '\n';
                genomes.emplace_back();
                genomes.back().push_back(std::move(record));
            }
        } else genomes.resize(std::min(size_t(o.batch), files.size() - batchStart));
        const size_t count = genomes.size();
        if (!count) break;
        totalUnits += count;
        std::vector<std::string> errors(count);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < count; ++i)
            try {
                if (!recordUnits)
                    genomes[i] = readFasta(files[batchStart + i], uint32_t(batchStart + i));
            } catch (const std::exception &e) {
                errors[i] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        std::vector<Contig *> inputs;
        for (auto &g : genomes) {
            size_t record = 0;
            for (auto &c : g) {
                if (!recordUnits)
                    sources << contigInfos.size() + inputs.size() << '\t' << c.genome << '\t'
                            << c.genome << '\t' << record++ << '\n';
                inputs.push_back(&c);
            }
        }
        std::vector<std::vector<Task>> prepared(inputs.size());
        std::vector<uint64_t> hashes(inputs.size());
        errors.assign(o.threads, "");
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < inputs.size(); ++i)
            try {
                const auto &c = *inputs[i];
                hashes[i] = digest(c.seq);
                for (auto interval : tiles(c.seq, o)) {
                    prepared[i].push_back(
                        {contigInfos.size() + i,
                         interval.first,
                         c.seq.substr(interval.first, interval.second - interval.first),
                         {},
                         {}});
                    if (o.query_reuse)
                        prepared[i].back().fingerprint = digest(prepared[i].back().seq);
                }
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        std::vector<Task> tasks;
        uint64_t batchBases = 0;
        for (size_t i = 0; i < inputs.size(); ++i) {
            auto &c = *inputs[i];
            uint64_t id = contigInfos.size();
            contigInfos.push_back({c.seq.size(), hashes[i]});
            batchBases += c.seq.size();
            contigFile << id << '\t' << c.genome << '\t' << c.name << '\t' << c.seq.size() << '\t'
                       << hashes[i] << '\n';
            for (auto &task : prepared[i])
                tasks.push_back(std::move(task));
        }
        genomes.clear();
        prepared.clear();
        check(!(o.trace_search || o.diagnose_search) ||
              (!o.diagnose_search && !o.trace_contigs.empty()) || bases + batchBases <= 2000000,
              "search diagnostics are limited to <=2 Mb inputs");
        auto selectedTrace = [&](uint64_t contig) {
            return o.trace_search && (o.trace_contigs.empty() ||
                std::find(o.trace_contigs.begin(), o.trace_contigs.end(), contig) != o.trace_contigs.end());
        };
        if (!o.trace_contigs.empty()) {
            uint64_t selectedBases = 0;
            for (size_t i = 0; i < contigInfos.size(); ++i)
                if (selectedTrace(i)) selectedBases += contigInfos[i].length;
            check(selectedBases <= 32000000, "selected trace sequences exceed 32 Mb");
        }
        const std::string localSpace = "L" + std::to_string(batchStart / o.batch) + "_";
        const std::string taskSpace = "T" + std::to_string(batchStart / o.batch) + "_";
        if (o.trace_search)
            for (size_t i = 0; i < tasks.size(); ++i)
                traceOrigin(taskSpace + std::to_string(i), tasks[i].contig, tasks[i].start,
                            tasks[i].start + tasks[i].seq.size(), false);
        std::vector<SearchTrace> queryTraces(o.trace_search ? tasks.size() : 0);
        double reading = elapsed(timer);
        timer = Clock::now();
        errors.assign(o.threads, "");
        // Only byte-identical, same-orientation queries in this immutable
        // snapshot can share results. Hash collisions are always checked.
        // No results survive into a changed snapshot or the within-batch index.
        check(tasks.size() < NONE, "too many query tiles in one batch");
        std::vector<uint32_t> queryRoots(tasks.size()), uniqueQueries;
        uniqueQueries.reserve(tasks.size());
        if (o.query_reuse) {
            std::array<std::vector<uint32_t>, Index::SHARDS> buckets;
            for (uint32_t i = 0; i < tasks.size(); ++i)
                buckets[Index::shardFor(tasks[i].fingerprint)].push_back(i);
            std::vector<uint32_t> next(tasks.size(), NONE);
#pragma omp parallel for schedule(dynamic, 1)
            for (uint32_t b = 0; b < Index::SHARDS; ++b)
                try {
                    phmap::flat_hash_map<uint64_t, uint32_t> heads;
                    heads.reserve(buckets[b].size());
                    for (uint32_t i : buckets[b]) {
                        auto it = heads.find(tasks[i].fingerprint);
                        uint32_t root = it == heads.end() ? NONE : it->second;
                        while (root != NONE && tasks[root].seq != tasks[i].seq)
                            root = next[root];
                        if (root == NONE) {
                            next[i] = it == heads.end() ? NONE : it->second;
                            heads[tasks[i].fingerprint] = i;
                            root = i;
                        }
                        queryRoots[i] = root;
                    }
                } catch (const std::exception &e) {
                    errors[omp_get_thread_num()] = e.what();
                }
            for (const auto &error : errors)
                check(error.empty(), error);
            for (uint32_t i = 0; i < tasks.size(); ++i)
                if (queryRoots[i] == i)
                    uniqueQueries.push_back(i);
                else
                    reusedQueryBases += tasks[i].seq.size();
        } else {
            std::iota(queryRoots.begin(), queryRoots.end(), 0u);
            uniqueQueries = queryRoots;
        }
        queryTasks += tasks.size();
        distinctQueries += uniqueQueries.size();
        if (o.trace_search) {
            for (auto &trace : queryTraces) trace.enabled = false;
            for (size_t i = 0; i < tasks.size(); ++i)
                if (selectedTrace(tasks[i].contig)) queryTraces[queryRoots[i]].enabled = true;
        }
        double grouping = elapsed(timer);
        auto executeStart = Clock::now();
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t u = 0; u < uniqueQueries.size(); ++u)
            try {
                size_t i = uniqueQueries[u];
                tasks[i].matches = searchWithRescue(tasks[i].seq,reps,index,exact,rescueSeeds,sketchIndex,sketcher,o,tasks[i].work,
                                          searchScratch[omp_get_thread_num()], NONE, SearchMode::Path,
                                          o.trace_search && queryTraces[i].enabled ? &queryTraces[i] : nullptr);
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        double executing = elapsed(executeStart);
        auto scatterStart = Clock::now();
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = 0; i < tasks.size(); ++i)
            try {
                if (queryRoots[i] != i) {
                    const auto &source = tasks[queryRoots[i]];
                    tasks[i].matches = source.matches;
                    // exact is coverage, not work: retain it for every member.
                    // visits/alignments count only searches actually executed.
                    tasks[i].work.exact = source.work.exact;
                }
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        if (o.trace_search)
            for (size_t i = 0; i < tasks.size(); ++i)
                if (selectedTrace(tasks[i].contig)) traceRows(taskSpace + std::to_string(i), "R", queryTraces[queryRoots[i]]);
        if (!o.snapshot_probe.empty())
            for (size_t i = 0; i < tasks.size(); ++i)
                snapshotProbe.task(taskSpace+std::to_string(i),tasks[i].seq,tasks[i].matches,reps,index,exact,rescueSeeds,
                                   sketchIndex,sketcher,o);
        queryGroupTime += grouping;
        queryExecuteTime += executing;
        queryScatterTime += elapsed(scatterStart);
        // Occurrence-specific halos must not use the tile-DNA reuse cache:
        // identical short cores can occur in different genomic contexts.
        if (o.context_rescue)
            contexts.recover(tasks,reps,index,exact,rescueSeeds,sketchIndex,sketcher,o,searchScratch);
        double querying = elapsed(timer);
        timer = Clock::now();
        std::vector<Rep> local;
        Exact localExact;
        std::vector<Residual> residuals;
        for (uint32_t i = 0; i < tasks.size(); ++i) {
            uint32_t last = 0;
            auto add = [&](uint32_t a, uint32_t b) {
                if (a == b)
                    return;
                std::string s = tasks[i].seq.substr(a, b - a), rc = reverseComplement(s);
                bool rev = rc < s;
                if (rev)
                    s = std::move(rc);
                bool eligible = s.size() >= o.min_match && knownSequence(s);
                uint32_t id = eligible ? localExact.lookup(local, s) : NONE;
                if (id == NONE) {
                    check(local.size() < NONE, "too many residuals");
                    id = uint32_t(local.size());
                    local.push_back({std::move(s), {}, NONE});
                    if (eligible)
                        localExact.insert(local, id);
                }
                residuals.push_back({i, a, b, id, rev});
            };
            for (const auto &m : tasks[i].matches) {
                add(last, m.qb);
                last = m.qe;
            }
            add(last, uint32_t(tasks[i].seq.size()));
        }
        Index localIndex;
        SketchIndex localSketch;
        RescueSeeds localRescue;
        std::vector<Residual> localOrigins;
        if (o.trace_search) {
            localOrigins.resize(local.size());
            std::vector<bool> seen(local.size(), false);
            for (const auto &f : residuals)
            {
                // Exact local dedup can connect samples without a search call.
                SearchTrace equality;
                equality.event("exact", f.qb, f.qe, f.local, 0, f.qe - f.qb,
                               f.reverse, std::to_string(f.qe - f.qb) + "=");
                if (selectedTrace(tasks[f.task].contig)) traceRows(taskSpace + std::to_string(f.task), localSpace, equality);
                if (!seen[f.local]) {
                    localOrigins[f.local] = f;
                    seen[f.local] = true;
                    const auto &t = tasks[f.task];
                    traceOrigin(localSpace + std::to_string(f.local), t.contig,
                                t.start + f.qb, t.start + f.qe, f.reverse);
                }
            }
            traceBatches << batchStart / o.batch << '\t' << batchStart << '\t' << count
                         << '\t' << reps.size() << '\t' << tasks.size() << '\t'
                         << local.size() << '\n';
        }
        std::vector<SearchTrace> localTraces(o.trace_search ? local.size() : 0);
        if (o.trace_search) {
            for (auto &trace : localTraces) trace.enabled = false;
            for (const auto &f : residuals)
                if (selectedTrace(tasks[f.task].contig)) localTraces[f.local].enabled = true;
        }
        std::vector<std::vector<Match>> proposals(local.size());
        std::vector<Work> localWork(local.size());
        if (o.within_batch) {
            auto sketchTimer = Clock::now();
            localSketch.add(local, 0, o, sketcher);
            localRescue.add(local, 0, o);
            sketchIndexTime += elapsed(sketchTimer);
            localSketchPostings += localSketch.count;
            localSketchOmitted += localSketch.omitted;
            {
                Index::Pending pending;
                localIndex.prepare(pending, local, 0, o);
                localIndex.apply(pending, o);
            }
#pragma omp parallel for schedule(dynamic, 32)
            for (uint32_t i = 0; i < local.size(); ++i)
                try {
                    proposals[i] =
                        searchWithRescue(local[i].seq,local,localIndex,localExact,localRescue,localSketch,sketcher,o,localWork[i],
                               searchScratch[omp_get_thread_num()], i,
                               o.batch_matching == "whole" ? SearchMode::Whole : SearchMode::Proposals,
                               o.trace_search && localTraces[i].enabled ? &localTraces[i] : nullptr);
                } catch (const std::exception &e) {
                    errors[omp_get_thread_num()] = e.what();
                }
            for (const auto &e : errors)
                check(e.empty(), e);
        }
        if (!snapshotProbe.pending.empty())
            for (uint32_t i=0;i<local.size();++i)
                snapshotProbe.task(localSpace+std::to_string(i),local[i].seq,proposals[i],local,
                                   localIndex,localExact,localRescue,localSketch,sketcher,o,i);
        if (o.trace_search)
            for (size_t i = 0; i < local.size(); ++i)
                traceRows(localSpace + std::to_string(i), localSpace, localTraces[i]);
        double within = elapsed(timer);
        timer = Clock::now();
        size_t oldReps = reps.size();
        std::vector<uint32_t> global(local.size(), NONE);
        std::vector<bool> root(local.size(), false);
        std::vector<Match> mapped(local.size());
        if (o.batch_matching != "whole") {
            std::vector<SearchTrace> committedTraces(o.trace_search ? local.size() : 0);
            if (o.trace_search) for (size_t i = 0; i < local.size(); ++i)
                committedTraces[i].enabled = localTraces[i].enabled;
            FailedProjections failed(o.postcommit_recheck ? local.size() : 0);
            auto maps = commitLocalMatches(local, proposals, reps, exact, o, localWork,
                                            o.trace_search ? &committedTraces : nullptr,
                                            o.postcommit_recheck ? &failed : nullptr);
            std::vector<uint32_t> remap;
            const auto retiredSpace="retired_b"+std::to_string(batchStart)+"_";
            if (o.postcommit_recheck) {
                std::vector<uint32_t> multiplicity(local.size(),0);
                for (const auto &f:residuals) {
                    check(multiplicity[f.local]!=NONE,"residual multiplicity overflow");
                    ++multiplicity[f.local];
                }
                // Preserve origins for provisional roots referenced by failed
                // diagnostics even when recovery retires/renumbers them. Live
                // trace targets below are translated to final representative IDs.
                if (o.trace_search)for (size_t i=0;i<maps.size();++i) {
                    const auto &f=localOrigins[i];const auto &task=tasks[f.task];
                    uint32_t length=f.qe-f.qb;
                    for (const auto &p:maps[i])if (p.created) {
                        const auto &m=p.match;
                        uint32_t lo=f.reverse ? length-m.qe : m.qb;
                        uint32_t hi=f.reverse ? length-m.qb : m.qe;
                        traceOrigin(retiredSpace+std::to_string(m.block),task.contig,
                            task.start+f.qb+lo,task.start+f.qb+hi,m.reverse!=f.reverse);
                    }
                }
                remap=recheckPrivateRoots(maps,proposals,multiplicity,failed,reps,exact,oldReps,
                    index,sketchIndex,rescueSeeds,sketcher,o,localWork,searchScratch,
                    o.trace_search ? &committedTraces : nullptr,postcommit);
            }
            if (o.trace_search)
                for (size_t i = 0; i < local.size(); ++i)
                    traceRows(localSpace + std::to_string(i), "R", committedTraces[i],&remap,retiredSpace);
            std::vector<bool> seen(local.size(), false);
            for (const auto &f : residuals) {
                auto &task = tasks[f.task];
                uint32_t length = f.qe - f.qb;
                for (const auto &piece : maps[f.local]) {
                    auto m = piece.match;
                    uint32_t lo = f.reverse ? length - m.qe : m.qb;
                    uint32_t hi = f.reverse ? length - m.qb : m.qe;
                    m.qb = f.qb + lo; m.qe = f.qb + hi;
                    m.reverse = m.reverse != f.reverse;
                    if (!piece.created || seen[f.local]) task.work.batch_shared += hi - lo;
                    if (piece.created && !seen[f.local])
                        traceOrigin("R" + std::to_string(m.block), task.contig,
                                    task.start + m.qb, task.start + m.qe, m.reverse);
                    task.matches.push_back(std::move(m));
                }
                seen[f.local] = true;
            }
        } else {
        for (uint32_t i = 0; i < local.size(); ++i) {
            bool eligible = local[i].seq.size() >= o.min_match && knownSequence(local[i].seq);
            auto existing = eligible ? exact.lookup(reps, local[i].seq) : NONE;
            if (existing != NONE) {
                global[i] = existing;
                mapped[i] = {existing,
                             0,
                             uint32_t(local[i].seq.size()),
                             0,
                             uint32_t(local[i].seq.size()),
                             false,
                             {true, 0, std::to_string(local[i].seq.size()) + "=", ""}};
                continue;
            }
            bool accepted = false;
            for (auto m : proposals[i])
                if (root[m.block]) {
                    if (o.trace_search) {
                        SearchTrace selected;
                        selected.event("committed", m.qb, m.qe, m.block, m.rb, m.re,
                                       m.reverse, m.alignment.cigar);
                        traceRows(localSpace + std::to_string(i), localSpace, selected);
                    }
                    global[i] = global[m.block];
                    m.block = global[i];
                    mapped[i] = std::move(m);
                    accepted = true;
                    break;
                } else ++localWork[i].batch_nonroot_skipped;
            if (!accepted) {
                check(reps.size() < NONE, "too many block representatives");
                global[i] = uint32_t(reps.size());
                root[i] = true;
                uint32_t len = uint32_t(local[i].seq.size());
                reps.push_back({std::move(local[i].seq), {0, len}, NONE});
                if (o.trace_search) {
                    const auto &f = localOrigins[i];
                    const auto &t = tasks[f.task];
                    traceOrigin("R" + std::to_string(global[i]), t.contig,
                                t.start + f.qb, t.start + f.qe, f.reverse);
                }
                if (eligible)
                    exact.insert(reps, global[i]);
                mapped[i] = {
                    global[i], 0, len, 0, len, false, {true, 0, std::to_string(len) + "=", ""}};
            }
        }
        std::vector<bool> seenLocal(local.size(), false);
        for (const auto &f : residuals) {
            auto m = mapped[f.local];
            m.qb = f.qb;
            m.qe = f.qe;
            m.reverse = m.reverse != f.reverse;
            tasks[f.task].matches.push_back(std::move(m));
            if (!root[f.local] || global[f.local] < oldReps || seenLocal[f.local])
                tasks[f.task].work.batch_shared += f.qe - f.qb;
            seenLocal[f.local] = true;
        }
        }
        std::vector<uint32_t> changedConsensus;
        if (o.representative_consensus) {
            // Discard provisional distinct-residual votes for newly created
            // representatives. The persistent snapshot counts actual path
            // observations exactly once, including duplicated input records.
#pragma omp parallel for schedule(dynamic,32)
            for (size_t id=oldReps;id<reps.size();++id)reps[id].profile={};
            struct Observation {uint32_t task,match;};
            std::array<std::vector<Observation>,Index::SHARDS> observations;
            std::array<std::vector<uint32_t>,Index::SHARDS> changed;
            for (uint32_t ti=0;ti<tasks.size();++ti)
                for (uint32_t mi=0;mi<tasks[ti].matches.size();++mi)
                    observations[tasks[ti].matches[mi].block%Index::SHARDS].push_back({ti,mi});
#pragma omp parallel for schedule(dynamic,1)
            for (uint32_t shard=0;shard<Index::SHARDS;++shard)try {
                auto &entries=observations[shard];
                std::stable_sort(entries.begin(),entries.end(),[&](auto a,auto b) {
                    return tasks[a.task].matches[a.match].block<tasks[b.task].matches[b.match].block;
                });
                uint32_t active=NONE;uint64_t revision=0;
                auto finish=[&]() {
                    if (active<oldReps && reps[active].profile.revision!=revision)changed[shard].push_back(active);
                };
                for (auto entry:entries) {
                    const auto &task=tasks[entry.task];const auto &m=task.matches[entry.match];
                    auto &rep=reps[m.block];
                    if (active!=m.block) {finish();active=m.block;revision=rep.profile.revision;}
                    if (rep.seq.size()<o.min_match || !knownSequence(rep.seq))continue;
                    auto q=task.seq.substr(m.qb,m.qe-m.qb);
                    if (m.reverse)q=reverseComplement(q);
                    rep.profile.observe(rep.seq,m.rb,q,parse(m.alignment.cigar));
                }
                finish();
            } catch (const std::exception &e) {errors[omp_get_thread_num()]=e.what();}
            for (const auto &e:errors)check(e.empty(),e);
            for (const auto &ids:changed)changedConsensus.insert(changedConsensus.end(),ids.begin(),ids.end());
            std::sort(changedConsensus.begin(),changedConsensus.end());
        }
        struct VariantSeed {
            uint64_t key;
            uint32_t block, pos;
            bool reverse;
            bool operator==(const VariantSeed &other) const {
                return key == other.key && block == other.block && pos == other.pos &&
                       reverse == other.reverse;
            }
        };
        std::vector<std::vector<VariantSeed>> variantSeeds(tasks.size());
        std::vector<uint32_t> touched;
        std::vector<std::string> records(tasks.size());
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t ti = 0; ti < tasks.size(); ++ti)
            try {
                auto &t = tasks[ti];
                std::sort(t.matches.begin(), t.matches.end(),
                          [](const Match &a, const Match &b) { return a.qb < b.qb; });
                uint32_t covered = 0;
                for (auto &m : t.matches) {
                    check(m.qb == covered && m.qe > m.qb, "query coverage gap/overlap");
                    covered = m.qe;
                    auto &rep = reps[m.block];
                    if (o.verify) {
                        std::string sequence;
                        sequence.reserve(m.qe - m.qb);
                        appendReconstructed(sequence,
                                            std::string_view(rep.seq).substr(m.rb, m.re - m.rb),
                                            parse(m.alignment.cigar), m.alignment.edits, m.reverse);
                        check(sequence == std::string_view(t.seq).substr(m.qb, m.qe - m.qb),
                              "occurrence reconstruction mismatch");
                    }
                    if (m.block < oldReps)
                        t.work.accepted += m.qe - m.qb;
                    // Supplement the index with member-variant seeds whose entire
                    // k-mer projects to contiguous representative coordinates.
                    // Seeds spanning an insertion/deletion remain unresolved here.
                    if (!m.alignment.edits.empty()) {
                        auto sequence = t.seq.substr(m.qb, m.qe - m.qb);
                        if (m.reverse)
                            sequence = reverseComplement(sequence);
                        struct Span {
                            uint32_t qb, qe, rb;
                        };
                        std::vector<Span> spans;
                        std::vector<std::pair<uint32_t, uint32_t>> changed;
                        uint32_t qpos = 0, rpos = m.rb;
                        for (auto run : parse(m.alignment.cigar)) {
                            if (run.op == '=' || run.op == 'X') {
                                if (!spans.empty() && spans.back().qe == qpos &&
                                    spans.back().rb + (qpos - spans.back().qb) == rpos)
                                    spans.back().qe += run.n;
                                else
                                    spans.push_back({qpos, qpos + run.n, rpos});
                            }
                            if (run.op == 'X') {
                                uint32_t lo = qpos >= o.k - 1 ? qpos - o.k + 1 : 0,
                                         hi = std::min(uint32_t(sequence.size()),
                                                       qpos + run.n + o.k - 1);
                                if (!changed.empty() && changed.back().second >= lo)
                                    changed.back().second = hi;
                                else
                                    changed.push_back({lo, hi});
                            }
                            if (run.op != 'D')
                                qpos += run.n;
                            if (run.op != 'I')
                                rpos += run.n;
                        }
                        size_t span = 0;
                        for (auto interval : changed)
                            scanSeeds(
                                sequence.substr(interval.first, interval.second - interval.first),
                                o.k, o.anchor_scale, [&](Seed s) {
                                    s.pos += interval.first;
                                    while (span < spans.size() && spans[span].qe <= s.pos)
                                        ++span;
                                    if (span < spans.size() && s.pos >= spans[span].qb &&
                                        s.pos + o.k <= spans[span].qe)
                                        variantSeeds[ti].push_back(
                                            {s.key, m.block,
                                             spans[span].rb + s.pos - spans[span].qb, s.reverse});
                                });
                    }
                    auto &record = records[ti];
                    appendField(record, t.contig);
                    appendField(record, t.start + m.qb);
                    appendField(record, t.start + m.qe);
                    appendField(record, m.block);
                    appendField(record, m.rb);
                    appendField(record, m.re);
                    record += m.reverse ? '-' : '+';
                    record += '\t';
                    record += m.alignment.cigar;
                    record += '\t';
                    record += m.alignment.edits.empty() ? "." : m.alignment.edits;
                    record += '\n';
                }
                check(covered == t.seq.size(), "uncovered query tail");
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        Work work;
        writeChunks(spool, records, o.threads);
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            auto &t = tasks[ti];
            work += t.work;
            occurrences += t.matches.size();
            for (const auto &m : t.matches) {
                auto &rep = reps[m.block];
                if (m.rb != 0 && m.rb != rep.seq.size()) {
                    rep.cuts.push_back(m.rb);
                    touched.push_back(m.block);
                }
                if (m.re != 0 && m.re != rep.seq.size()) {
                    rep.cuts.push_back(m.re);
                    touched.push_back(m.block);
                }
            }
        }
        for (auto w : localWork)
            work += w;
        // Deduplicate boundaries at each batch, so popular blocks do not retain
        // a pair of identical cut requests for every occurrence indefinitely.
        std::sort(touched.begin(), touched.end());
        touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
        for (auto id : touched) {
            auto &rep = reps[id];
            std::sort(rep.cuts.begin(), rep.cuts.end());
            rep.cuts.erase(std::unique(rep.cuts.begin(), rep.cuts.end()), rep.cuts.end());
        }
        double committing = elapsed(timer);
        timer = Clock::now();
        // Identical queries commonly repeat the same projected member seeds.
        // Confirm the entire projection vector (private residual IDs may differ)
        // before sharing index-update work. Process its earliest occurrence only.
        std::vector<uint32_t> variantCopies(tasks.size(), 1);
        for (size_t i = 0; i < tasks.size(); ++i) {
            variantSeedRecords += variantSeeds[i].size();
            uint32_t root = queryRoots[i];
            if (root != i && variantSeeds[i] == variantSeeds[root]) {
                ++variantCopies[root];
                variantCopies[i] = 0;
                reusedVariantSeeds += variantSeeds[i].size();
            }
        }
        Index::Pending pending;
        index.prepare(pending, reps, oldReps, o);
        for (auto id:changedConsensus)
            scanSeeds(reps[id].matching(),o.k,o.anchor_scale,[&](Seed s) {
                Index::queue(pending,{s.key,id,(s.pos<<1)|uint32_t(s.reverse),1});
            });
        for (size_t i = 0; i < variantSeeds.size(); ++i)
            if (variantCopies[i])
                for (auto s : variantSeeds[i])
                    Index::queue(pending, {s.key, s.block, (s.pos << 1) | uint32_t(s.reverse),
                                           variantCopies[i]});
        index.apply(pending, o);
        auto sketchTimer = Clock::now();
        sketchIndex.add(reps, oldReps, o, sketcher);
        sketchIndex.refresh(reps,changedConsensus,o,sketcher);
        rescueSeeds.add(reps, oldReps, o);
        rescueSeeds.refresh(reps,changedConsensus,o);
        sketchIndexTime += elapsed(sketchTimer);
        if (o.context_rescue) contexts.capture(tasks,sketcher,o);
        variantPostings = index.variants;
        double indexing = elapsed(timer);
        // These buffers were allocated by many workers. Release their nested
        // allocations in parallel, after all index/cut updates have consumed
        // them, instead of serially freeing millions of strings at batch exit.
        timer = Clock::now();
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < tasks.size(); ++i) {
            tasks[i] = Task{};
            std::string{}.swap(records[i]);
            std::vector<VariantSeed>{}.swap(variantSeeds[i]);
        }
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < local.size(); ++i) {
            local[i] = Rep{};
            std::vector<Match>{}.swap(proposals[i]);
            mapped[i] = Match{};
        }
        double cleanup = elapsed(timer);
        bases += batchBases;
        totals += work;
        readTime += reading;
        queryTime += querying;
        withinTime += within;
        commitTime += committing;
        indexTime += indexing;
        cleanupTime += cleanup;
        struct rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        batches << batchStart / o.batch << '\t' << count << '\t' << batchBases << '\t'
                << reps.size() << '\t' << reading << '\t' << querying << '\t' << within << '\t'
                << committing << '\t' << indexing << '\t' << work.visits << '\t' << work.alignments
                << '\t' << work.aligned_bases << '\t' << work.accepted << '\t' << work.batch_shared
                << '\t' << usage.ru_maxrss << '\t' << cleanup << '\n';
        batches.flush();
        std::cerr << (recordUnits ? "[block-graph] sequences=" : "[block-graph] genomes=")
                  << batchStart + count << '/' << (recordUnits ? "stream" : std::to_string(files.size()))
                  << " bases=" << bases << " reps=" << reps.size()
                  << " batch_s=" << reading + querying + within + committing + indexing + cleanup
                  << " rss_gib=" << usage.ru_maxrss / 1048576.0 << '\n';
    }
    spool.close();
    uint64_t consensusProfiles=0,consensusBytes=0,consensusChanged=0;
    for (auto &rep:reps) {
        consensusProfiles+=!rep.profile.counts.empty();
        consensusBytes+=rep.profile.bytes();consensusChanged+=rep.profile.changed;
        // No further search: consensus is not needed by stored-reference export.
        rep.profile={};
    }
    if (o.trace_search) {
        traceOrigins.flush(); traceSearch.flush(); traceBatches.flush();
        check(traceOrigins && traceSearch && traceBatches, "trace output write failed");
    }
    size_t indexKeys = index.keys();
    uint64_t scratchBytes = 0;
    for (const auto &scratch : searchScratch)
        scratchBytes += scratch.capacityBytes();
    auto releaseStart = Clock::now();
    index.release();
    if (o.sketch != "none") sketchIndex.release();
    uint64_t rescueCacheBytes=rescueSeeds.bytes();
    rescueSeeds=RescueSeeds{};
    exact = Exact{};
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < searchScratch.size(); ++i)
        searchScratch[i] = SearchScratch{};
    double indexReleaseTime = elapsed(releaseStart);
    auto finalStart = Clock::now();
    std::vector<uint64_t> offsets(reps.size() + 1, 0);
    uint64_t representativeBases = 0;
    GzipChunks blocks(path("blocks.fa.gz"));
    for (size_t i = 0; i < reps.size(); ++i) {
        auto &r = reps[i];
        std::sort(r.cuts.begin(), r.cuts.end());
        r.cuts.erase(std::unique(r.cuts.begin(), r.cuts.end()), r.cuts.end());
        offsets[i + 1] = offsets[i] + r.cuts.size() - 1;
        representativeBases += r.seq.size();
    }
    for (size_t begin = 0; begin < reps.size(); begin += 32768) {
        size_t end = std::min(reps.size(), begin + 32768);
        std::vector<std::string> records(end - begin), errors(o.threads);
#pragma omp parallel for schedule(dynamic, 32)
        for (size_t i = begin; i < end; ++i)
            try {
                const auto &r = reps[i];
                auto &record = records[i - begin];
                record.reserve(r.seq.size() + (r.cuts.size() - 1) * 64);
                for (size_t j = 1; j < r.cuts.size(); ++j) {
                    record += ">b";
                    appendNumber(record, offsets[i] + j - 1);
                    record += " parent=";
                    appendNumber(record, i);
                    record += " range=";
                    appendNumber(record, r.cuts[j - 1]);
                    record += ':';
                    appendNumber(record, r.cuts[j]);
                    record += '\n';
                    record.append(r.seq, r.cuts[j - 1], r.cuts[j] - r.cuts[j - 1]);
                    record += '\n';
                }
            } catch (const std::exception &e) {
                errors[omp_get_thread_num()] = e.what();
            }
        for (const auto &e : errors)
            check(e.empty(), e);
        writeChunks(blocks, records, o.threads);
    }
    blocks.close();
    double blockWriteTime = elapsed(finalStart);
    auto pathStart = Clock::now();
    uint64_t outputOccurrences = exportPaths(reps, offsets, contigInfos, o);
    double pathWriteTime = elapsed(pathStart);
    writeFormat(o);
    double finalTime = elapsed(finalStart);
    struct rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    std::ofstream metrics(path("metrics.tsv"));
    check(bool(metrics), "cannot create metrics");
    metrics << std::setprecision(12) << "metric\tvalue\n";
    auto metric = [&](const std::string &k, auto value) { metrics << k << '\t' << value << '\n'; };
    metric("genomes", totalUnits); // Legacy schema: computational units, not biological genomes.
    metric("input_files", files.size());
    metric("input_units", totalUnits);
    metric("input_unit_records", recordUnits ? 1 : 0);
    metric("contigs", contigInfos.size());
    metric("input_bases", bases);
    metric("representatives", reps.size());
    metric("representative_bases", representativeBases);
    metric("blocks", offsets.back());
    metric("interval_occurrences", occurrences);
    metric("occurrences", outputOccurrences);
    metric("materialized_occurrences", o.compact_paths ? 0 : outputOccurrences);
    metric("compact_paths", o.compact_paths ? 1 : 0);
    metric("posting_keys", indexKeys);
    metric("index_shards", Index::SHARDS);
    metric("postings", index.postingCount);
    metric("omitted_postings", index.omitted);
    metric("index_dedup_entry_checks", index.dedupProbes);
    metric("variant_seed_records", variantSeedRecords);
    metric("reused_variant_seed_records", reusedVariantSeeds);
    metric("posting_visits", totals.visits);
    metric("anchor_hits", totals.hits);
    metric("candidate_groups", totals.groups);
    metric("support_pruned_groups", totals.pruned_groups);
    metric("sorted_anchor_hits", totals.sorted_hits);
    metric("count_only_hits", totals.count_only_hits);
    metric("reference_search", o.reference_search ? 1 : 0);
    metric("query_reuse", o.query_reuse ? 1 : 0);
    metric("snapshot_query_tasks", queryTasks);
    metric("distinct_snapshot_queries", distinctQueries);
    metric("reused_snapshot_queries", queryTasks - distinctQueries);
    metric("reused_snapshot_bases", reusedQueryBases);
    metric("query_group_seconds", queryGroupTime);
    metric("query_execute_seconds", queryExecuteTime);
    metric("query_scatter_seconds", queryScatterTime);
    metric("search_scratch_capacity_bytes", scratchBytes);
    metric("alignment_calls", totals.alignments);
    metric("alignment_input_bases", totals.aligned_bases);
    metric("snapshot_matched_bases", totals.accepted);
    metric("exact_tile_bases", totals.exact);
    metric("batch_shared_bases", totals.batch_shared);
    metric("variant_postings", variantPostings);
    metric("read_tile_seconds", readTime);
    metric("query_seconds", queryTime);
    metric("within_seconds", withinTime);
    metric("commit_seconds", commitTime);
    metric("index_seconds", indexTime);
    metric("index_release_seconds", indexReleaseTime);
    metric("cleanup_seconds", cleanupTime);
    metric("finalize_seconds", finalTime);
    metric("write_blocks_seconds", blockWriteTime);
    metric("export_paths_seconds", pathWriteTime);
    metric("wall_seconds", elapsed(start));
    metric("max_rss_kib", usage.ru_maxrss);
    metric("verified", o.verify ? 1 : 0);
    metric("threads", o.threads);
    metric("batch_size", o.batch);
    metric("k", o.k);
    metric("anchor_scale", o.anchor_scale);
    metric("tile_scale", o.tile_scale);
    metric("max_tile", o.max_tile);
    metric("min_match", o.min_match);
    metric("min_anchors", o.min_anchors);
    metric("max_postings", o.max_postings);
    metric("candidates", o.candidates);
    metric("max_edits", o.max_edits);
    metric("identity", o.identity);
    metric("within_batch", o.within_batch ? 1 : 0);
    metric("batch_matching", o.batch_matching == "whole" ? 0 : o.batch_matching == "local" ? 1 : 2);
    snapshotProbe.finish();
    metric("diagnose_search", o.diagnose_search ? 1 : 0);
    metric("min_span_tiles", o.min_span_tiles ? 1 : 0);
    metric("representative_consensus",o.representative_consensus ? 1 : 0);
    metric("postcommit_recheck",o.postcommit_recheck ? 1 : 0);
    metric("postcommit_eligible_roots",postcommit.eligible);
    metric("postcommit_shared_roots_skipped",postcommit.shared_skipped);
    metric("postcommit_query_bases",postcommit.query_bases);
    metric("postcommit_unchanged_failed_targets_skipped",postcommit.failed_targets);
    metric("postcommit_recovered_roots",postcommit.recovered);
    metric("postcommit_recovered_query_bases",postcommit.recovered_bases);
    metric("postcommit_retired_representatives",postcommit.retired);
    metric("postcommit_private_tails",postcommit.tails);
    metric("postcommit_new_targets",postcommit.new_targets);
    metric("postcommit_alignment_calls",postcommit.alignments);
    metric("postcommit_alignment_input_bases",postcommit.aligned_bases);
    metric("postcommit_index_seconds",postcommit.index_seconds);
    metric("postcommit_seconds",postcommit.seconds);
    metric("context_rescue",o.context_rescue ? 1 : 0);
    metric("context_windows",contexts.dna.size());
    metric("context_stored_bases",contexts.stats.stored_bases);
    metric("context_duplicate_junctions",contexts.stats.duplicates);
    metric("context_queries",contexts.stats.queries);
    metric("context_query_bases",contexts.stats.query_bases);
    metric("context_parent_matches",contexts.stats.parents);
    metric("context_projected_children",contexts.stats.projected);
    metric("context_projection_rejected",contexts.stats.rejected);
    metric("context_recovered_bases",contexts.stats.recovered_bases);
    metric("context_recovered_short_children",contexts.stats.short_children);
    metric("context_alignment_calls",contexts.stats.alignments);
    metric("context_alignment_input_bases",contexts.stats.aligned_bases);
    metric("context_exact_query_bases",contexts.stats.exact_query_bases);
    metric("context_query_seconds",contexts.stats.query_seconds);
    metric("context_capture_seconds",contexts.stats.capture_seconds);
    metric("endpoint_search",o.endpoint_search ? 1 : 0);
    metric("preserve_evidence",o.preserve_evidence ? 1 : 0);
    metric("evidence_original_candidates",totals.evidence_original_candidates);
    metric("evidence_gap_queries",totals.evidence_gap_queries);
    metric("evidence_gap_bases",totals.evidence_gap_bases);
    metric("evidence_joint_candidates",totals.evidence_joint_candidates);
    metric("evidence_duplicate_candidates",totals.evidence_duplicate_candidates);
    metric("endpoint_searches",totals.endpoint_searches);
    metric("endpoint_core_calls",totals.endpoint_core_calls);
    metric("endpoint_wavefront_states",totals.endpoint_wavefront_states);
    metric("endpoint_wavefront_base_comparisons",totals.endpoint_wavefront_bases);
    metric("endpoint_proposals",totals.endpoint_proposals);
    metric("endpoint_truncated",totals.endpoint_truncated);
    metric("endpoint_verified",totals.endpoint_verified);
    metric("endpoint_anchor_rejected",totals.endpoint_anchor_rejected);
    metric("endpoint_recovered",totals.endpoint_recovered);
    metric("consensus_dense_profiles",consensusProfiles);
    metric("consensus_profile_buffer_bytes",consensusBytes);
    metric("consensus_changed_bases",consensusChanged);
    metric("rescue_anchor_scale",o.rescue_anchor_scale);
    metric("rescue_posting_mode",o.rescue_postings=="shared" ? 0 : o.rescue_postings=="target" ? 1 : 2);
    metric("dense_postings_offered",totals.dense_postings_offered);
    metric("dense_postings_kept",totals.dense_postings_kept);
    metric("dense_postings_shared",totals.dense_postings_shared);
    metric("dense_postings_target",totals.dense_postings_target);
    metric("dense_postings_expanded",totals.dense_postings_expanded);
    metric("dense_anchors_offered",totals.dense_anchors_offered);
    metric("dense_anchors_kept",totals.dense_anchors_kept);
    metric("dense_targets_competed",totals.dense_targets_competed);
    metric("dense_targets_hidden",totals.dense_targets_hidden);
    metric("dense_alignments",totals.dense_alignments);
    metric("dense_aligned_bases",totals.dense_aligned_bases);
    metric("dense_visits",totals.dense_visits);
    metric("dense_hits",totals.dense_hits);
    metric("dense_groups",totals.dense_groups);
    metric("dense_pruned_groups",totals.dense_pruned_groups);
    metric("rescue_queries",totals.rescue_queries);
    metric("rescue_targets",totals.rescue_targets);
    metric("rescue_aligned_bases",totals.rescue_bases);
    metric("rescue_cache_bytes",rescueCacheBytes);
    metric("terminal_window",o.terminal_window);
    metric("terminal_identity",o.terminal_identity);
    metric("terminal_checked",totals.terminal_checked);
    metric("terminal_trimmed",totals.terminal_trimmed);
    metric("terminal_rejected",totals.terminal_rejected);
    metric("terminal_removed_query_bases",totals.terminal_removed_bases);
    metric("terminal_projection_checked",totals.terminal_project_checked);
    metric("terminal_projection_trimmed",totals.terminal_project_trimmed);
    metric("terminal_rescue_checked",totals.terminal_rescue_checked);
    metric("terminal_rescue_trimmed",totals.terminal_rescue_trimmed);
    metric("terminal_sparse_checked",totals.terminal_checked-totals.terminal_project_checked-totals.terminal_rescue_checked);
    metric("terminal_sparse_trimmed",totals.terminal_trimmed-totals.terminal_project_trimmed-totals.terminal_rescue_trimmed);
    metric("alignment_failed_attempts", totals.alignment_failed);
    metric("alignment_length_rejected", totals.alignment_length_rejected);
    metric("diagnostic_alignments", totals.diagnostic_alignments);
    metric("alignment_cap_confirmed_rejections", totals.alignment_cap_confirmed);
    metric("batch_projection_candidates", totals.batch_projections);
    metric("batch_projection_accepted", totals.batch_project_accepted);
    metric("batch_projection_rejected", totals.batch_project_rejected);
    metric("batch_nonroot_skipped", totals.batch_nonroot_skipped);
    metric("sketch_backend", o.sketch == "bindash" ? 1 : o.sketch == "kssd" ? 2 : 0);
    metric("sketch_k", o.sketch_k);
    metric("sketch_bins", o.sketch_bins);
    metric("sketch_candidates", o.sketch_candidates);
    metric("sketch_max_postings", o.sketch_postings);
    metric("kssd_drlevel", o.kssd_drlevel);
    metric("kssd_half_subk", o.kssd_subk);
    metric("sketch_setup_seconds", sketchSetupTime);
    metric("sketch_index_seconds", sketchIndexTime);
    metric("sketch_postings", sketchIndex.count);
    metric("sketch_posting_keys", sketchIndex.keys);
    metric("sketch_records", sketchIndex.records);
    metric("sketch_omitted_postings", sketchIndex.omitted);
    metric("sketch_local_postings", localSketchPostings);
    metric("sketch_local_omitted_postings", localSketchOmitted);
    metric("sketch_queries", totals.sketch_queries);
    metric("sketch_query_features", totals.sketch_features);
    metric("sketch_posting_visits", totals.sketch_visits);
    metric("sketch_candidate_groups", totals.sketch_groups);
    metric("sketch_selected_candidates", totals.sketch_selected);
    metric("sketch_empty_features", totals.sketch_empty_features);
    metric("sketch_empty_candidates", totals.sketch_empty_candidates);
    metric("sketch_fallbacks", totals.sketch_fallbacks);
    metric("sketch_rejected_anchor_hits", totals.sketch_rejected_hits);
    metrics.flush();
    manifest.flush();
    sources.flush();
    inputFiles.flush();
    contigFile.flush();
    check(metrics && manifest && sources && inputFiles && contigFile && batches, "metadata write failed");
    std::cerr << (recordUnits ? "[block-graph] complete sequences=" : "[block-graph] complete genomes=")
              << totalUnits << " source_files=" << files.size() << " seconds=" << elapsed(start)
              << " verified=" << o.verify << '\n';
}
#include "block_graph_coalesce.inc"

void expand(const std::string &graph, const std::string &output, uint32_t threads, bool verify) {
    namespace fs = std::filesystem;
    check(threads > 0 && threads <= 1024, "threads must be in 1..1024");
    check(fs::is_regular_file(fs::path(graph) / "metrics.tsv"),
          "source graph is not a completed run");
    check(!fs::exists(output), "output already exists: " + output);
    auto started = Clock::now();
    omp_set_dynamic(0);
    omp_set_num_threads(int(threads));
    std::vector<Rep> reps;
    uint64_t blockId = 0, bases = 0;
    GzIn input((fs::path(graph) / "blocks.fa.gz").string());
    std::string header, sequence;
    while (input.line(header)) {
        check(input.line(sequence), "missing block sequence");
        size_t parent = header.find(" parent="), range = header.find(" range="),
               colon = header.find(':', range);
        check(header.rfind(">b", 0) == 0 && parent != std::string::npos &&
                  range != std::string::npos && colon != std::string::npos && parent < range,
              "invalid block header");
        std::string_view view(header);
        check(parseNumber<uint64_t>(view.substr(2, parent - 2)) == blockId++,
              "nonconsecutive block IDs");
        uint32_t id = parseNumber<uint32_t>(view.substr(parent + 8, range - parent - 8));
        uint32_t lo = parseNumber<uint32_t>(view.substr(range + 7, colon - range - 7));
        uint32_t hi = parseNumber<uint32_t>(view.substr(colon + 1));
        if (id == reps.size()) {
            check(reps.size() < NONE, "too many parents");
            reps.push_back({"", {0}, NONE});
        }
        check(!reps.empty() && id + uint64_t(1) == reps.size(), "nonconsecutive parent IDs");
        auto &rep = reps.back();
        check(lo == rep.seq.size() && hi > lo && uint64_t(hi) - lo == sequence.size(),
              "invalid block ranges");
        for (char c : sequence)
            complement(c);
        rep.seq += sequence;
        rep.cuts.push_back(hi);
        bases += sequence.size();
    }
    check(!reps.empty(), "empty block graph");
    std::vector<uint64_t> offsets(reps.size() + 1, 0);
    for (size_t i = 0; i < reps.size(); ++i)
        offsets[i + 1] = offsets[i] + reps[i].cuts.size() - 1;
    std::vector<ContigInfo> contigs;
    std::ifstream metadata(fs::path(graph) / "contigs.tsv");
    check(bool(metadata), "missing contig metadata");
    std::string line;
    std::getline(metadata, line);
    check(line == "contig\tgenome\tname\tlength\tfnv1a64", "invalid contig metadata header");
    uint64_t inputBases = 0, genomes = 0;
    while (std::getline(metadata, line)) {
        auto fields = tabFields<5>(line);
        check(parseNumber<uint64_t>(fields[0]) == contigs.size(), "nonconsecutive contig IDs");
        uint64_t length = parseNumber<uint64_t>(fields[3]);
        check(length > 0, "empty contig");
        contigs.push_back({length, parseNumber<uint64_t>(fields[4])});
        inputBases += length;
        genomes = std::max(genomes, parseNumber<uint64_t>(fields[1]) + 1);
    }
    check(metadata.eof() && !contigs.empty(), "invalid contig metadata");
    fs::create_directories(output);
    for (const auto *file : {"blocks.fa.gz", "intervals.tsv.gz", "contigs.tsv", "manifest.tsv"})
        fs::copy_file(fs::path(graph) / file, fs::path(output) / file);
    fs::copy_file(fs::path(graph) / "metrics.tsv", fs::path(output) / "source_metrics.tsv");
    if (fs::is_regular_file(fs::path(graph) / "sketch.tsv"))
        fs::copy_file(fs::path(graph) / "sketch.tsv", fs::path(output) / "sketch.tsv");
    for (const auto *file : {"sequence_sources.tsv", "input_files.tsv"})
        if (fs::is_regular_file(fs::path(graph) / file))
            fs::copy_file(fs::path(graph) / file, fs::path(output) / file);
    Options o;
    o.input_unit = "file"; // Older graphs used file units and lack this field.
    o.representative_consensus = false; // Construction defaults do not describe older graphs.
    std::ifstream sourceFormat(fs::path(graph) / "format.tsv");
    while (std::getline(sourceFormat, line)) {
        if (line.rfind("input_unit\t", 0) == 0) o.input_unit = line.substr(11);
        if (line=="matching_reference\tsubstitution-consensus")o.representative_consensus=true;
    }
    o.output = output;
    o.threads = threads;
    o.verify = verify;
    auto exportStart = Clock::now();
    uint64_t count = exportPaths(reps, offsets, contigs, o);
    double exportSeconds = elapsed(exportStart);
    writeFormat(o);
    std::ofstream result(fs::path(output) / "metrics.tsv");
    struct rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    result << std::setprecision(12) << "metric\tvalue\ngenomes\t" << genomes << "\ncontigs\t"
           << contigs.size() << "\ninput_bases\t" << inputBases << "\nblocks\t" << blockId
           << "\nrepresentatives\t" << reps.size() << "\nrepresentative_bases\t" << bases
           << "\noccurrences\t" << count << "\nmaterialized_occurrences\t" << count
           << "\ncompact_paths\t0\nexpansion_only\t1\nthreads\t" << threads << "\nverified\t"
           << verify << "\nexport_paths_seconds\t" << exportSeconds << "\nwall_seconds\t"
           << elapsed(started) << "\nmax_rss_kib\t" << usage.ru_maxrss
           << "\ninput_unit_records\t" << (o.input_unit == "record" ? 1 : 0) << '\n';
    result.flush();
    check(bool(result), "cannot write expansion metrics");
    std::cerr << "[block-graph] expanded occurrences=" << count << " seconds=" << elapsed(started)
              << " verified=" << verify << '\n';
}
void probe(const std::string &panelPath, const std::string &requestPath,
           const std::string &outputPath, Options o) {
    check(!std::filesystem::exists(outputPath), "probe output exists");
    omp_set_num_threads(1); o.threads = 1;
    auto records = readFasta(panelPath, 0);
    std::vector<Rep> reps;
    Exact exact;
    size_t bases = 0;
    for (const auto &record : records) {
        check(record.seq.size() <= 8192, "probe reference too long");
        bases += record.seq.size();
        check(bases <= 2000000, "probe panel exceeds 2 Mb");
        reps.push_back({record.seq, {}, NONE});
        exact.insert(reps, uint32_t(reps.size() - 1));
    }
    Index index, dense;
    Index::Pending pending;
    index.prepare(pending, reps, 0, o); index.apply(pending, o);
    auto denseOptions = o; denseOptions.anchor_scale = 8;
    Index::Pending densePending;
    dense.prepare(densePending, reps, 0, denseOptions); dense.apply(densePending, denseOptions);
    detail::CandidateSketcher sketcher(o);
    SketchIndex sketches; sketches.add(reps, 0, o, sketcher);
    std::ifstream input(requestPath);
    std::ofstream output(outputPath);
    check(bool(input) && bool(output), "cannot open probe files");
    output << "id\tmode\thits\tchains\talignments\tfailed\tmatches\tchain_detail\n";
    std::string line;
    SearchScratch scratch;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        std::istringstream row(line);
        std::string id, kind, query, reference;
        uint32_t target, before, qb, qe, rb, re, reverse;
        row >> id >> kind >> target >> before >> qb >> qe >> rb >> re >> reverse >> query >> reference;
        check(bool(row) && target < reps.size() && reverse <= 1, "invalid probe request");
        check(query.size() <= 8192 && qb <= qe && qe <= query.size(), "invalid probe query");
        const auto &r = kind == "direct" ? reference : reps[target].seq;
        check(r.size() <= 8192 && rb <= re && re <= r.size(), "invalid probe reference");
        auto emit = [&](const char *mode, const Work &w, const std::vector<Match> &matches,
                        const std::vector<Chain> &chains) {
            output << id << '\t' << mode << '\t' << w.hits << '\t' << chains.size()
                   << '\t' << w.alignments << '\t' << w.alignment_failed << '\t';
            if (matches.empty()) output << '.';
            for (size_t i = 0; i < matches.size(); ++i) {
                const auto &m = matches[i];
                if (i) output << ';';
                output << m.block << ',' << m.qb << ',' << m.qe << ',' << m.rb << ','
                       << m.re << ',' << m.reverse << ',' << m.alignment.cigar;
            }
            output << '\t';
            bool any = false;
            for (size_t i = 0; i < chains.size(); ++i) if (chains[i].block == target) {
                const auto &c = chains[i];
                if (any) output << ';'; any = true;
                output << i + 1 << ',' << c.qb << ',' << c.qe << ',' << c.rb << ','
                       << c.re << ',' << c.reverse << ',' << c.support;
            }
            if (!any) output << '.';
            output << '\n';
        };
        if (kind == "search") {
            for (int mode = 0; mode < 5; ++mode) {
                auto options = mode == 4 ? denseOptions : o;
                if (mode == 3) options.candidates = UINT32_MAX;
                Work work;
                scratch.chains.clear();
                auto matches = search(query, reps, mode == 4 ? dense : index, exact, options,
                    work, scratch, before, SearchMode::Path, nullptr, mode < 2 || mode == 3 ? &sketches : nullptr,
                    &sketcher, mode ? target : NONE, mode == 2 || mode == 4);
                emit(std::array<const char *, 5>{"normal", "forced", "isolated", "all_chains", "dense"}[mode],
                     work, matches, scratch.chains);
            }
        } else check(kind == "direct", "unknown probe kind");
        Work work;
        std::vector<Match> matches;
        auto q = query.substr(qb, qe - qb);
        if (reverse) q = reverseComplement(q);
        auto aligned = measuredAlign(r.substr(rb, re - rb), q, o, work);
        if (aligned.ok) matches.push_back({target, qb, qe, rb, re, bool(reverse), std::move(aligned)});
        emit(kind == "search" ? "oracle" : "member", work, matches, {});
    }
    output.flush(); check(bool(output), "probe output failed");
}
#include "block_graph_bridge_probe.inc"
#include "block_graph_interval_probe.inc"
} // namespace rabbitgraph
