#include "bindash_index.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>

#include <omp.h>

namespace rabbit_bindash {
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
std::vector<uint32_t> allIds(size_t size) {
    std::vector<uint32_t> result(size);
    std::iota(result.begin(), result.end(), 0u);
    return result;
}
}

Data::Data(const std::vector<SketchInfo>& input, int threads, bool cache_values) {
    require(threads > 0, "BinDash index requires positive threads");
    require(input.size() <= size_t(std::numeric_limits<int>::max()),
            "BinDash clustering exceeds supported genome IDs");
    if (input.empty()) return;
    require(input.front().binDash != nullptr, "Missing BinDash sketch");
    const auto& first = *input.front().binDash;
    bins = first.getNumBins(); bits = first.getBbits(); k = first.getKmerSize(); seed = first.getSeed();
    require(bins > 0 && bins % 64 == 0 && bins < UINT32_MAX, "Invalid BinDash bin count");
    require(bits == 16, "Indexed BinDash clustering requires 16-bit signatures");
    require(k > 0, "Invalid BinDash k-mer size");
    original_ids_.reserve(input.size());
    require(input.size() <= packed_.max_size() / packedWords(), "BinDash packed cache is too large");
    packed_.resize(input.size() * packedWords());
    // Finish all lazy mutation before parallel reads; validate every member,
    // not a sample. Empty packed signatures retain native BinDash semantics.
    for (const auto& info : input) {
        require(info.binDash != nullptr, "Missing BinDash sketch");
        const auto& value = *info.binDash;
        require(value.getNumBins() == bins && value.getBbits() == bits &&
                value.getKmerSize() == k && value.getSeed() == first.getSeed(),
                "Incompatible BinDash sketch parameters");
        require(info.kmerSize == k, "Inconsistent BinDash k-mer metadata");
        require(!info.isContainment, "BinDash index does not support containment clustering");
        const auto& packed = value.packedSignatures();
        require(packed.size() == packedWords(), "Incomplete BinDash packed signature");
        std::copy(packed.begin(), packed.end(), packed_.data() + original_ids_.size() * packedWords());
        original_ids_.push_back(info.id);
        raw_nonempty_.push_back(value.getRawNonempty());
    }
    initializeDistances();
    if (cache_values) {
        require(size() <= values_.max_size() / bins, "BinDash decoded cache is too large");
        values_.resize(size() * bins);
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t id = 0; id < size(); ++id) decode(id, values_.data() + id * bins);
    }
}

Data::Data(const std::vector<SketchInfo>& input, uint32_t count, int kmer, uint64_t hash_seed)
    : bins(count), k(kmer), seed(hash_seed) {
    require(input.size() <= size_t(std::numeric_limits<int>::max()), "Too many BinDash genomes");
    require(bins > 0 && bins % 64 == 0 && bins < UINT32_MAX && k > 0,
            "Invalid flat BinDash parameters");
    original_ids_.reserve(input.size());
    raw_nonempty_.resize(input.size());
    for (const auto& info : input) {
        require(info.kmerSize == k && !info.isContainment, "Incompatible flat BinDash metadata");
        original_ids_.push_back(info.id);
    }
    initializeDistances();
}

void Data::initializeDistances() {
    distances_.resize(size_t(bins) + 1);
    const double random = std::ldexp(1.0, -int(bits));
    for (uint32_t count = 0; count <= bins; ++count) {
        const double matched = double(count) / double(bins);
        const double j = std::max(0.0, std::min(1.0, (matched - random) / (1.0 - random)));
        // Same expression and clamp order as SketchInfo::sketchDistance.
        double distance = j >= 1.0 ? 0.0 : j <= 0.0 ? 1.0 :
            -std::log(2.0 * j / (1.0 + j)) / static_cast<double>(k);
        if (!std::isfinite(distance) || distance >= 1.0) distance = 1.0;
        else if (distance <= 0.0) distance = 0.0;
        distances_[count] = distance;
    }
}

void Data::validateInput(const std::vector<SketchInfo>& input) const {
    require(input.size() == size(), "Prepared BinDash input size changed");
    for (size_t id = 0; id < size(); ++id) {
        const auto& info = input[id];
        require(info.id == original_ids_[id] && info.kmerSize == k && !info.isContainment,
                "Prepared BinDash input order or metadata changed");
        // Legacy callers may still supply objects. They are not retained or
        // dereferenced by query kernels; production supplies metadata only.
        if (info.binDash) {
            const auto& sketch = *info.binDash;
            require(sketch.getNumBins() == bins && sketch.getBbits() == bits &&
                    sketch.getKmerSize() == k && sketch.getSeed() == seed,
                    "Prepared BinDash sketch parameters changed");
            const auto& packed = sketch.packedSignatures();
            require(packed.size() == packedWords() &&
                    std::equal(packed.begin(), packed.end(), signatures(id)),
                    "Prepared BinDash sketch values changed");
        }
    }
}

const uint16_t* Data::row(uint32_t id) const {
    if (id >= size() || values_.empty())
        throw std::out_of_range("BinDash decoded row unavailable");
    return values_.data() + size_t(id) * bins;
}

Data::Data(const Data& source, int node)
    : bins(source.bins), bits(source.bits), k(source.k), seed(source.seed), original_ids_(source.original_ids_),
      raw_nonempty_(source.raw_nonempty_),
      values_(source.values_.begin(), source.values_.end(), rabbit_numa::Allocator<uint16_t>(node)),
      packed_(source.packed_.begin(), source.packed_.end(), rabbit_numa::Allocator<uint64_t>(node)),
      distances_(source.distances_) {}

const uint64_t* Data::signatures(uint32_t id) const {
    return packed_.data() + size_t(id) * packedWords();
}

void Data::decode(uint32_t id, uint16_t* destination) const {
    const auto* packed = signatures(id);
    for (uint32_t bin = 0; bin < bins; ++bin) {
        uint16_t value = 0;
        for (uint32_t bit = 0; bit < bits; ++bit)
            value |= uint16_t(((packed[size_t(bin / 64) * bits + bit] >> (bin % 64)) & 1ULL) << bit);
        destination[bin] = value;
    }
}

uint32_t Data::common(uint32_t a, uint32_t b) const {
    return static_cast<uint32_t>(Sketch::BinDash::countSameBits(
        signatures(a), signatures(b), bins / 64, bits));
}

uint32_t Data::commonBounded(uint32_t a, uint32_t b, double limit) const {
    if (limit >= 1.0 || bins <= 512) return common(a, b);
    const auto* lhs = signatures(a);
    const auto* rhs = signatures(b);
    const uint32_t groups = bins / 64;
    uint32_t matches = 0;
    // Reuse the native SIMD kernel on contiguous 512-bin blocks. This is an
    // upper-bound rejection, never a partial-signature similarity estimate.
    for (uint32_t first = 0; first < groups; first += 8) {
        const uint32_t count = std::min(uint32_t(8), groups - first);
        matches += uint32_t(Sketch::BinDash::countSameBits(
            lhs + size_t(first) * bits, rhs + size_t(first) * bits, count, bits));
        const uint32_t remaining = (groups - first - count) * 64;
        if (remaining && distance(matches + remaining) > limit) return UINT32_MAX;
    }
    return matches;
}

uint32_t Data::minimumCommon(double threshold) const {
    require(std::isfinite(threshold) && threshold >= 0.0 && threshold <= 1.0,
            "BinDash clustering threshold must be finite and in [0, 1]");
    if (!bins) return 0;
    uint32_t low = 0, high = bins + 1;
    while (low < high) {
        const uint32_t middle = low + (high - low) / 2;
        if (middle <= bins && distance(middle) <= threshold) high = middle;
        else low = middle + 1;
    }
    return low;
}

Index::Index(const Data& data, int threads) { build(data, allIds(data.size()), threads); }
Index::Index(const Data& data, const std::vector<uint32_t>& ids, int threads) {
    build(data, ids, threads);
}

Index::Index(const Index& source, int node) : postings_(source.postings_), keys_(source.keys_) {
    bins_.reserve(source.bins_.size());
    for (const auto& source_bin : source.bins_) {
        bins_.emplace_back(node);
        auto& target = bins_.back();
        target.values.assign(source_bin.values.begin(), source_bin.values.end());
        target.offsets.assign(source_bin.offsets.begin(), source_bin.offsets.end());
        target.ids.assign(source_bin.ids.begin(), source_bin.ids.end());
        target.key_offset = source_bin.key_offset;
    }
}

std::shared_ptr<const NumaReplicas> NumaReplicas::create(const Data& data, const Index& index, int threads) {
    if (rabbit_numa::mode() == rabbit_numa::Mode::Off || !data.size()) return {};
    const long double readonly_bytes = index.bytes() + 4.0L * data.size() * data.bins;
    // Hardware/work-size decision only, unrelated to sequence labels or d.
    if (rabbit_numa::mode() == rabbit_numa::Mode::Auto && readonly_bytes < 64 * 1024 * 1024) return {};
    auto result = std::make_shared<NumaReplicas>();
    result->nodes = rabbit_numa::discover(threads);
    if (result->nodes.empty()) {
        std::cerr << "-----BinDash NUMA: shared fallback (fewer than two usable CPU/memory nodes)\n";
        return {};
    }
    // Greedy replicas include geometrically grown representative block arenas.
    // Other executables retain their existing replica budget and policy.
#ifdef GREEDY_CLUST
    constexpr size_t posting_bytes_per_entry = 32, mappings_per_bin = 7;
#else
    constexpr size_t posting_bytes_per_entry = 24, mappings_per_bin = 3;
#endif
    // Leave >=75% of available host/cgroup memory untouched by replicas;
    // also check free/reclaimable file pages on each chosen node.
    const long double per_node = readonly_bytes + static_cast<long double>(posting_bytes_per_entry) *
        data.size() * data.bins + 4.0L * index.keys();
    const size_t count = result->nodes.size();
    bool fits = per_node * count <= rabbit_numa::availableMemory() / 4 &&
        count * (size_t(data.bins) * mappings_per_bin + 8) < rabbit_numa::mappingLimit() / 2;
    for (const auto& node : result->nodes) fits = fits && per_node <= node.free_bytes / 2;
    if (!fits) {
        std::cerr << "-----BinDash NUMA: shared fallback (replica memory/mapping budget)\n";
        return {};
    }
    const double started = omp_get_wtime();
    result->data.resize(count); result->index.resize(count);
    std::vector<std::exception_ptr> errors(count);
    #pragma omp parallel for num_threads(int(count)) schedule(static, 1)
    for (size_t n = 0; n < count; ++n) {
        try {
            rabbit_numa::Affinity pin(&result->nodes[n]);
            // mbind applies to fresh anonymous mappings before any first
            // touch, even when OMP affinity prevents moving a copy worker.
            result->data[n].reset(new Data(data, result->nodes[n].id));
            result->index[n].reset(new Index(index, result->nodes[n].id));
        } catch (...) { errors[n] = std::current_exception(); }
    }
    for (auto error : errors) if (error) {
        try { std::rethrow_exception(error); }
        catch (const std::exception& e) {
            std::cerr << "-----BinDash NUMA: shared fallback (" << e.what() << ")\n";
        }
        return {};
    }
    std::cerr << "-----BinDash NUMA replicas: nodes=";
    for (size_t n = 0; n < count; ++n) std::cerr << (n ? "," : "") << result->nodes[n].id;
    std::cerr << " copies=" << count << " readonly_bytes=" << uint64_t(readonly_bytes * count)
              << " placement=mbind query_affinity=node seconds=" << omp_get_wtime() - started << '\n';
    return result;
}

void Index::build(const Data& data, std::vector<uint32_t> ids, int threads) {
    require(threads > 0, "BinDash index requires positive threads");
    std::sort(ids.begin(), ids.end());
    require(ids.empty() || ids.back() < data.size(), "Invalid BinDash posting ID");
    require(std::adjacent_find(ids.begin(), ids.end()) == ids.end(), "Duplicate BinDash posting ID");
    bins_.resize(data.bins);
    if (ids.empty()) return;
    // Check cache availability outside OpenMP, so a failed API precondition
    // raises a normal exception instead of escaping a worker region.
    data.row(ids.front());
    std::vector<std::exception_ptr> errors(data.bins);
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (uint32_t bin = 0; bin < data.bins; ++bin) {
      try {
        auto& target = bins_[bin];
        std::vector<size_t> cursor(65536, 0);
        for (auto id : ids) ++cursor[data.row(id)[bin]];
        size_t nonempty = 0;
        for (auto count : cursor) nonempty += count != 0;
        target.values.reserve(nonempty); target.offsets.reserve(nonempty + 1);
        size_t offset = 0;
        for (uint32_t value = 0; value < cursor.size(); ++value) {
            const size_t count = cursor[value];
            if (count) {
                target.values.push_back(uint16_t(value)); target.offsets.push_back(offset);
                cursor[value] = offset; offset += count;
            }
        }
        target.offsets.push_back(offset); target.ids.resize(ids.size());
        for (auto id : ids) target.ids[cursor[data.row(id)[bin]]++] = id;
      } catch (...) { errors[bin] = std::current_exception(); }
    }
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
    for (auto& bin : bins_) {
        bin.key_offset = keys_;
        postings_ += bin.ids.size(); keys_ += bin.values.size();
    }
}

Posting Index::lookup(uint32_t bin, uint16_t value) const {
    const auto& source = bins_.at(bin);
    const auto found = std::lower_bound(source.values.begin(), source.values.end(), value);
    if (found == source.values.end() || *found != value) return {};
    const size_t position = found - source.values.begin();
    return {source.ids.data() + source.offsets[position],
            source.offsets[position + 1] - source.offsets[position],
            source.key_offset + position, source.offsets[position]};
}

size_t Index::keyId(uint32_t bin, uint16_t value) const {
    const auto& source = bins_.at(bin);
    const auto found = std::lower_bound(source.values.begin(), source.values.end(), value);
    if (found == source.values.end() || *found != value) return missingKey;
    return source.key_offset + size_t(found - source.values.begin());
}

template<class Emit>
void Index::lookupTile(const Data& data, const uint32_t* queries, size_t count,
                       uint32_t first_bin, uint32_t bin_count, Emit&& emit) const {
    require(count <= queryTile && bin_count <= binTile && data.bins == bins_.size() &&
            first_bin <= data.bins && bin_count <= data.bins - first_bin,
            "Invalid BinDash lookup tile");
    // Transpose just this tile: both signature reads and result writes touch
    // short adjacent runs, while all queries reuse the current bin directory.
    uint16_t values[binTile][queryTile];
    for (size_t q = 0; q < count; ++q) {
        const auto* row = data.row(queries[q]) + first_bin;
        for (uint32_t b = 0; b < bin_count; ++b) values[b][q] = row[b];
    }
    for (uint32_t b = 0; b < bin_count; ++b) {
        const auto& source = bins_[first_bin + b];
        std::array<size_t, queryTile> lower{}, remaining;
        remaining.fill(source.values.size());
        // Interleave binary-search steps, exposing independent memory reads
        // rather than completing a dependent search for each query in turn.
        bool searching = count && !source.values.empty();
        while (searching) {
            searching = false;
            for (size_t q = 0; q < count; ++q) {
                if (!remaining[q]) continue;
                const size_t half = remaining[q] / 2;
                const size_t middle = lower[q] + half;
                if (source.values[middle] < values[b][q]) {
                    lower[q] = middle + 1;
                    remaining[q] -= half + 1;
                } else remaining[q] = half;
                searching |= remaining[q] != 0;
            }
        }
        for (size_t q = 0; q < count; ++q) {
            const size_t position = lower[q];
            const bool found = position < source.values.size() && source.values[position] == values[b][q];
            emit(q * data.bins + first_bin + b, source, position, found);
        }
    }
}

void Index::keyIdsTile(const Data& data, const uint32_t* queries, size_t count,
                       uint32_t first_bin, uint32_t bin_count, uint64_t* output) const {
    lookupTile(data, queries, count, first_bin, bin_count,
        [&](size_t cell, const Bin& source, size_t position, bool found) {
            output[cell] = found ? source.key_offset + position : missingKey;
        });
}

Index::BinView Index::binView(uint32_t bin) const {
    const auto& source = bins_.at(bin);
    return {source.values.data(), source.offsets.data(), source.ids.data(),
            source.values.size(), source.key_offset};
}

size_t Index::bytes() const {
    size_t bytes = bins_.capacity() * sizeof(Bin);
    for (const auto& bin : bins_) bytes += bin.values.capacity() * sizeof(uint16_t) +
        bin.offsets.capacity() * sizeof(size_t) + bin.ids.capacity() * sizeof(uint32_t);
    return bytes;
}

struct Builder::Impl {
    struct Shard {
        std::mutex mutex;
        // Columns share a row-ID vector: do not repeat the 32-bit genome ID
        // in every (bin,value) entry. Only final 16-bit values are retained.
        std::vector<std::vector<uint16_t>> bins;
        std::vector<uint32_t> original_ids;
        std::vector<uint32_t> raw_nonempty;
        std::vector<uint32_t> final_ids;
        std::vector<const Sketch::BinDash*> original_sketches;
        std::vector<uint64_t> packed;
        std::vector<uint16_t> values;
        int k = 0;
        uint64_t seed = 42;
        explicit Shard(uint32_t count) : bins(count), values(count) {}
    };
    uint32_t bins;
    std::vector<std::unique_ptr<Shard>> shards;
    std::atomic<bool> finished{false};

    Impl(uint32_t count, int threads) : bins(count) {
        shards.reserve(size_t(threads));
        for (int i = 0; i < threads; ++i) shards.emplace_back(new Shard(count));
    }
};

Builder::Builder(uint32_t bins, int threads) {
    require(threads > 0, "BinDash streaming index requires positive threads");
    require(bins > 0 && bins % 64 == 0 && bins < UINT32_MAX,
            "Invalid BinDash streaming index bin count");
    impl_.reset(new Impl(bins, threads));
}

Builder::~Builder() = default;

void Builder::append(const Sketch::BinDash& sketch, uint32_t original_id) {
    appendImpl(sketch, original_id, nullptr);
}

Sketch::BinDash& Builder::scratch(int k, uint64_t seed) {
    require(!impl_->finished.load(std::memory_order_acquire), "BinDash builder is already finished");
    thread_local std::unique_ptr<Sketch::BinDash> scratch;
    if (!scratch || scratch->getNumBins() != impl_->bins ||
        scratch->getKmerSize() != k || scratch->getSeed() != seed)
        scratch.reset(new Sketch::BinDash(impl_->bins / 64, k, 16, seed));
    else scratch->reset(); // also discards a short/filtered previous genome
    return *scratch;
}

void Builder::finishSketch(Sketch::BinDash& sketch, uint32_t original_id) {
    appendImpl(sketch, original_id, &sketch);
}

void Builder::appendPacked(const uint64_t* packed, size_t words, uint32_t raw_nonempty,
                          uint32_t original_id, int k, uint64_t seed) {
    require(!impl_->finished.load(std::memory_order_acquire), "BinDash builder is already finished");
    require(packed && words == size_t(impl_->bins / 64) * 16 && raw_nonempty <= impl_->bins &&
            k > 0 && k <= 32 && original_id <= uint32_t(INT32_MAX), "Invalid packed BinDash record");
    const size_t worker = omp_in_parallel() ? size_t(omp_get_thread_num()) :
        std::hash<std::thread::id>{}(std::this_thread::get_id());
    auto& shard = *impl_->shards[worker % impl_->shards.size()];
    std::lock_guard<std::mutex> guard(shard.mutex);
    if (!shard.k) { shard.k = k; shard.seed = seed; }
    require(shard.k == k && shard.seed == seed, "Incompatible imported BinDash parameters");
    shard.packed.insert(shard.packed.end(), packed, packed + words);
    for (uint32_t bin = 0; bin < impl_->bins; ++bin) {
        uint16_t value = 0;
        for (uint32_t bit = 0; bit < 16; ++bit)
            value |= uint16_t(((packed[size_t(bin / 64) * 16 + bit] >> (bin % 64)) & 1ULL) << bit);
        shard.bins[bin].push_back(value);
    }
    shard.original_ids.push_back(original_id);
    shard.raw_nonempty.push_back(raw_nonempty);
    shard.original_sketches.push_back(nullptr);
}

void Builder::appendImpl(const Sketch::BinDash& sketch, uint32_t original_id,
                         Sketch::BinDash* consume) {
    require(!impl_->finished.load(std::memory_order_acquire),
            "BinDash streaming index is already finished");
    require(sketch.getNumBins() == impl_->bins && sketch.getBbits() == 16,
            "Incompatible sketch in BinDash streaming index");
    // OpenMP construction workers naturally own independent shards. The lock
    // also supports callers using other thread pools (or concurrent teams)
    // whose worker IDs collide; there is never a global all-postings lock.
    const size_t worker = omp_in_parallel() ? size_t(omp_get_thread_num()) :
        std::hash<std::thread::id>{}(std::this_thread::get_id());
    auto& shard = *impl_->shards[worker % impl_->shards.size()];
    std::lock_guard<std::mutex> guard(shard.mutex);
    if (!shard.k) { shard.k = sketch.getKmerSize(); shard.seed = sketch.getSeed(); }
    require(shard.k == sketch.getKmerSize() && shard.seed == sketch.getSeed(),
            "Incompatible BinDash construction parameters");
    const size_t stride = size_t(impl_->bins / 64) * 16;
    const size_t offset = shard.packed.size();
    require(offset <= shard.packed.max_size() - stride, "BinDash packed shard is too large");
    shard.packed.resize(offset + stride);
    const uint32_t raw_nonempty = sketch.getRawNonempty();
    if (consume) {
        // Densify once, write native packed words and final 16-bit values in
        // the same pass. There is no pack -> getBinValue round trip.
        consume->finishInto(shard.values.data(), shard.packed.data() + offset);
    } else {
        const auto& packed = sketch.packedSignatures();
        require(packed.size() == stride, "Incomplete BinDash packed signature");
        std::copy(packed.begin(), packed.end(), shard.packed.data() + offset);
        for (uint32_t bin = 0; bin < impl_->bins; ++bin) shard.values[bin] = sketch.getBinValue(bin);
    }
    for (uint32_t bin = 0; bin < impl_->bins; ++bin)
        shard.bins[bin].push_back(shard.values[bin]);
    shard.original_ids.push_back(original_id);
    shard.raw_nonempty.push_back(raw_nonempty);
    shard.original_sketches.push_back(consume ? nullptr : &sketch);
}

std::unique_ptr<Prepared> Builder::finish(
    const std::vector<SketchInfo>& finalsorted, int threads)
{
    require(threads > 0, "BinDash streaming index requires positive threads");
    require(!impl_->finished.exchange(true, std::memory_order_acq_rel),
            "BinDash streaming index finish called more than once");
    const auto start = std::chrono::steady_clock::now();
    const size_t n = finalsorted.size();
    int k = 0;
    uint64_t seed = 42;
    for (const auto& shard : impl_->shards) if (!shard->original_ids.empty()) {
        if (!k) { k = shard->k; seed = shard->seed; }
        require(k == shard->k && seed == shard->seed, "Incompatible BinDash construction shards");
    }
    std::unique_ptr<Prepared> result(new Prepared(finalsorted, impl_->bins, k ? k : 19, seed));

    std::vector<uint32_t> appended, expected;
    appended.reserve(n); expected.reserve(n);
    for (const auto& shard : impl_->shards)
        appended.insert(appended.end(), shard->original_ids.begin(), shard->original_ids.end());
    phmap::flat_hash_map<uint32_t, uint32_t> remap;
    remap.reserve(n);
    for (uint32_t id = 0; id < n; ++id) {
        require(finalsorted[id].id >= 0, "BinDash streaming index requires nonnegative original IDs");
        const uint32_t old = uint32_t(finalsorted[id].id);
        require(remap.emplace(old, id).second, "Duplicate final BinDash original ID");
        expected.push_back(old);
    }
    std::sort(appended.begin(), appended.end());
    std::sort(expected.begin(), expected.end());
    require(appended == expected,
            "BinDash streaming postings and final sketch IDs differ or repeat");
    for (const auto& shard : impl_->shards) {
        require(shard->original_ids.size() == shard->original_sketches.size(),
                "Incomplete BinDash streaming append");
        for (size_t i = 0; i < shard->original_ids.size(); ++i) {
            const uint32_t id = remap.at(shard->original_ids[i]);
            require(finalsorted[id].binDash == shard->original_sketches[i],
                    "Final BinDash sketch differs from its construction postings");
        }
    }
    if (n == 0) {
        impl_->shards.clear();
        return result;
    }
    require(result->data.bins == impl_->bins, "Final BinDash bin count changed after indexing");
    require(n <= result->data.values_.max_size() / impl_->bins,
            "BinDash streaming decoded cache is too large");
    result->data.values_.resize(n * impl_->bins);
    result->index.bins_.resize(impl_->bins);
    const size_t stride = result->data.packedWords();
    require(n <= result->data.packed_.max_size() / stride, "BinDash flat packed array is too large");
    result->data.packed_.resize(n * stride);

    // Production IDs are dense input ordinals. Preserve sparse-ID support for
    // callers without allocating an array up to an arbitrary external ID.
    std::vector<uint32_t> dense_remap;
    if (uint64_t(expected.back()) < uint64_t(n) * 4 + 1024) {
        dense_remap.resize(size_t(expected.back()) + 1, UINT32_MAX);
        for (const auto& item : remap) dense_remap[item.first] = item.second;
    }
    const auto& read_remap = remap;
    // Remap compact native signatures once, then release construction rows.
    // Kernels and NUMA replicas own arrays and never retain sketch objects.
    std::vector<std::exception_ptr> packed_errors(impl_->shards.size());
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t s = 0; s < impl_->shards.size(); ++s) {
      try {
        auto& shard = *impl_->shards[s];
        require(shard.packed.size() == shard.original_ids.size() * stride,
                "Incomplete BinDash construction signatures");
        shard.final_ids.resize(shard.original_ids.size());
        for (size_t i = 0; i < shard.original_ids.size(); ++i) {
            const uint32_t original = shard.original_ids[i];
            const uint32_t id = dense_remap.empty() ? read_remap.at(original) : dense_remap.at(original);
            shard.final_ids[i] = id;
            result->data.raw_nonempty_[id] = shard.raw_nonempty.at(i);
            std::copy_n(shard.packed.data() + i * stride, stride,
                        result->data.packed_.data() + size_t(id) * stride);
        }
        std::vector<uint64_t>().swap(shard.packed);
      } catch (...) { packed_errors[s] = std::current_exception(); }
    }
    for (const auto& error : packed_errors) if (error) std::rethrow_exception(error);
    std::vector<std::exception_ptr> errors(impl_->bins);
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (uint32_t bin = 0; bin < impl_->bins; ++bin) {
      try {
        auto& target = result->index.bins_[bin];
        std::vector<size_t> cursor(65536, 0);
        size_t seen = 0;
        for (auto& shard : impl_->shards) {
            auto& source = shard->bins[bin];
            require(source.size() == shard->final_ids.size(), "Incomplete BinDash construction column");
            for (size_t i = 0; i < source.size(); ++i) {
                const uint16_t value = source[i];
                const uint32_t id = shard->final_ids[i];
                result->data.values_[size_t(id) * impl_->bins + bin] = value;
                ++cursor[value]; ++seen;
            }
            // Reclaim construction memory a bin at a time while forming CSR.
            std::vector<uint16_t>().swap(source);
        }
        require(seen == n, "Incomplete BinDash streaming posting column");
        size_t nonempty = 0;
        for (size_t count : cursor) nonempty += count != 0;
        target.values.reserve(nonempty); target.offsets.reserve(nonempty + 1);
        size_t offset = 0;
        for (uint32_t value = 0; value < cursor.size(); ++value) {
            const size_t count = cursor[value];
            if (count) {
                target.values.push_back(uint16_t(value));
                target.offsets.push_back(offset);
                cursor[value] = offset; offset += count;
            }
        }
        target.offsets.push_back(offset); target.ids.resize(n);
        // Read the cache just materialized FROM POSTINGS, not any sketches.
        // Ascending final IDs makes every CSR posting deterministically sorted
        // without an O(N log N) comparison sort for every bin.
        for (uint32_t id = 0; id < n; ++id) {
            const uint16_t value = result->data.values_[size_t(id) * impl_->bins + bin];
            target.ids[cursor[value]++] = id;
        }
      } catch (...) { errors[bin] = std::current_exception(); }
    }
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
    for (auto& bin : result->index.bins_) {
        bin.key_offset = result->index.keys_;
        result->index.postings_ += bin.ids.size();
        result->index.keys_ += bin.values.size();
    }
    impl_->shards.clear();
    result->numa = NumaReplicas::create(result->data, result->index, threads);
    std::cerr << "-----BinDash streaming index compacted from construction postings: "
              << n << " sketches, " << result->index.keys() << " keys, "
              << result->index.postings() << " postings, "
              << result->index.bytes() << " CSR bytes, "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
              << " s; flat signatures, no retained sketch objects; no post-hoc sketch decoding\n";
    return result;
}

void Scratch::begin() {
    touched.clear();
    if (++epoch == 0) { std::fill(marks.begin(), marks.end(), 0); epoch = 1; }
}
void Scratch::add(uint32_t id) {
    if (marks[id] != epoch) { marks[id] = epoch; counts[id] = 1; touched.push_back(id); }
    else ++counts[id];
}
} // namespace rabbit_bindash
