#ifndef RABBIT_BINDASH_INDEX_H
#define RABBIT_BINDASH_INDEX_H

#include "SketchInfo.h"
#include "numa_locality.h"
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace rabbit_bindash {

class Builder;
struct Prepared;

// Production BinDash uses 16-bit finalized bins. A bin position is part of
// every key; matching values in different bins must never count as a match.
// No cardinality/length-ratio or frequency-based pruning is valid here.
class Data {
public:
    uint32_t bins = 0, bits = 16;
    int k = 19;
    uint64_t seed = 42;
    explicit Data(const std::vector<SketchInfo>& sketches, int threads = 1,
                  bool cache_values = true);
    size_t size() const { return original_ids_.size(); }
    const uint16_t* row(uint32_t id) const;
    void decode(uint32_t id, uint16_t* destination) const;
    const uint64_t* signatures(uint32_t id) const;
    uint32_t rawNonempty(uint32_t id) const { return raw_nonempty_.at(id); }
    size_t packedWords() const { return size_t(bins / 64) * bits; }
    void validateInput(const std::vector<SketchInfo>& input) const;
    uint32_t common(uint32_t a, uint32_t b) const;
    // Exact count, or UINT32_MAX only when remaining bins cannot reach limit.
    uint32_t commonBounded(uint32_t a, uint32_t b, double limit) const;
    double distance(uint32_t matches) const { return distances_.at(matches); }
    // Native RabbitTClust acceptance is distance <= threshold, not strict <.
    // bins+1 means no possible match. Boundary decisions use the exact LUT,
    // avoiding an inverse transform or an arbitrary floating-point epsilon.
    uint32_t minimumCommon(double threshold) const;
    // Byte-identical query cache and native packed rows, allocated on a node.
    Data(const Data& source, int node);
private:
    friend class Builder;
    friend struct Prepared;
    Data(const std::vector<SketchInfo>& input, uint32_t bins, int k, uint64_t seed);
    void initializeDistances();
    std::vector<int> original_ids_;
    std::vector<uint32_t> raw_nonempty_;
    rabbit_numa::Vector<uint16_t> values_;
    rabbit_numa::Vector<uint64_t> packed_;
    std::vector<double> distances_;
};

struct Posting {
    const uint32_t* data = nullptr;
    size_t size = 0;
    size_t key_id = std::numeric_limits<size_t>::max();
    size_t bin_offset = 0;
};

// Sparse per-bin CSR: sorted 16-bit values, offsets and contiguous IDs. Build
// independently by bin, preserving ID order regardless of worker scheduling.
// No N*N distance matrix or dense bins*65536 persistent lookup table.
class Index {
public:
    // Immutable CSR view for optional query accelerators. Pointers remain valid
    // for the Index's lifetime; callers cannot mutate or reorder its postings.
    struct BinView {
        const uint16_t* values;
        const size_t* offsets;
        const uint32_t* ids;
        size_t keys, key_offset;
    };
    static constexpr size_t missingKey = std::numeric_limits<size_t>::max();
    // Small, fixed working tiles, independent of host and dataset. Lookup
    // transposes at most 1 KiB of values and interleaves independent searches
    // against one bin's directory before moving to the next bin.
    static constexpr size_t queryTile = 32;
    static constexpr uint32_t binTile = 16;
    Index(const Data& data, int threads);
    Index(const Data& data, const std::vector<uint32_t>& ids, int threads);
    Posting lookup(uint32_t bin, uint16_t value) const;
    size_t keyId(uint32_t bin, uint16_t value) const;
    BinView binView(uint32_t bin) const;
    // Output is query-major, with data.bins cells per query; only this tile's
    // cells are written. Concurrent, disjoint tiles require no synchronization.
    void keyIdsTile(const Data& data, const uint32_t* queries, size_t count,
                    uint32_t first_bin, uint32_t bin_count, uint64_t* output) const;
    size_t postings() const { return postings_; }
    size_t keys() const { return keys_; }
    size_t bytes() const;
    Index(const Index& source, int node);
private:
    friend class Builder;
    friend struct Prepared;
    Index() = default;
    struct Bin {
        rabbit_numa::Vector<uint16_t> values;
        rabbit_numa::Vector<size_t> offsets;
        rabbit_numa::Vector<uint32_t> ids;
        size_t key_offset = 0;
        explicit Bin(int node = -1) : values(rabbit_numa::Allocator<uint16_t>(node)),
            offsets(rabbit_numa::Allocator<size_t>(node)), ids(rabbit_numa::Allocator<uint32_t>(node)) {}
    };
    std::vector<Bin> bins_;
    size_t postings_ = 0, keys_ = 0;
    void build(const Data& data, std::vector<uint32_t> ids, int threads);
    template<class Emit>
    void lookupTile(const Data& data, const uint32_t* queries, size_t count,
                    uint32_t first_bin, uint32_t bin_count, Emit&& emit) const;
};

struct NumaReplicas {
    std::vector<rabbit_numa::Node> nodes;
    std::vector<std::unique_ptr<Data>> data;
    std::vector<std::unique_ptr<Index>> index;
    static std::shared_ptr<const NumaReplicas> create(const Data&, const Index&, int threads);
};

// Produced as sketches are finalized, before their final length/ID sort.
// finish() only remaps and compacts the already emitted postings; the decoded
// cache is populated from those postings, never by rereading all sketches.
struct Prepared {
    Data data;
    Index index;
    std::shared_ptr<const NumaReplicas> numa;
private:
    friend class Builder;
    Prepared(const std::vector<SketchInfo>& sketches, uint32_t bins, int k, uint64_t seed)
        : data(sketches, bins, k, seed), index() {}
};

class Builder {
public:
    Builder(uint32_t bins, int threads);
    ~Builder();
    Builder(const Builder&) = delete;
    Builder& operator=(const Builder&) = delete;
    // Concurrent calls use independent per-worker shards. original_id must
    // equal SketchInfo::id in finish()'s final sorted input.
    void append(const Sketch::BinDash& sketch, uint32_t original_id);
    // One reusable construction object per OS worker, not one per genome.
    // Only the caller's current task may use it; start before reading a genome.
    Sketch::BinDash& scratch(int k, uint64_t seed = 42);
    // Consume the scratch directly into posting shards and flat packed rows.
    // Final SketchInfo records contain metadata only (binDash == nullptr).
    void finishSketch(Sketch::BinDash& sketch, uint32_t original_id);
    // Import already finalized signatures without retaining one object per
    // genome. Consumed into the same shards used by sequence construction.
    void appendPacked(const uint64_t* packed, size_t words, uint32_t raw_nonempty,
                      uint32_t original_id, int k, uint64_t seed);
    // Call only after all append workers have joined. Each ID occurs once.
    std::unique_ptr<Prepared> finish(const std::vector<SketchInfo>& finalsorted,
                                     int threads);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
    void appendImpl(const Sketch::BinDash& sketch, uint32_t original_id,
                    Sketch::BinDash* consume);
};

struct Scratch {
    std::vector<uint32_t> counts, marks, touched;
    uint32_t epoch = 0;
    explicit Scratch(size_t n) : counts(n), marks(n) {}
    void begin();
    void add(uint32_t id);
};
} // namespace rabbit_bindash
#endif
