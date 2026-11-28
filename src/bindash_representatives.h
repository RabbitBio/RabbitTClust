#ifndef RABBIT_BINDASH_REPRESENTATIVES_H
#define RABBIT_BINDASH_REPRESENTATIVES_H

#include "bindash_index.h"
#include <array>
#include <stdexcept>
#include <utility>

namespace rabbit_bindash {

struct ActivePosting {
    uint32_t head;
    uint32_t length;
    uint32_t bin;
};

// Append-only representative lists. A singleton is encoded in its head;
// longer lists use contiguous ID blocks of 4, 8, 16, then 32 entries. Only
// block boundaries have next links. This bounds slack for sparse keys while
// amortizing dependent reads for long lists, without workload/host heuristics.
// Each bin owns its arenas, so distinct bins can activate concurrently.
class RepresentativeIndex {
    static constexpr uint32_t none = UINT32_MAX;
    static constexpr uint32_t singleton = uint32_t(1) << 31;
    static constexpr uint32_t indexMask = (uint32_t(1) << 29) - 1;
    template<size_t Capacity> struct Block {
        uint32_t next = none, length = 0, used = 0;
        std::array<uint32_t, Capacity> ids{};
    };
    struct BinBlocks {
        template<class T> using Vector = rabbit_numa::Vector<T>;
        Vector<Block<4>> small;
        Vector<Block<8>> medium;
        Vector<Block<16>> large;
        Vector<Block<32>> full;
        explicit BinBlocks(int node)
            : small(rabbit_numa::Allocator<Block<4>>(node)),
              medium(rabbit_numa::Allocator<Block<8>>(node)),
              large(rabbit_numa::Allocator<Block<16>>(node)),
              full(rabbit_numa::Allocator<Block<32>>(node)) {}

        template<size_t C>
        static uint32_t create(rabbit_numa::Vector<Block<C>>& pool, uint32_t kind,
                               uint32_t next, uint32_t length, uint32_t id) {
            if (pool.size() >= indexMask)
                throw std::length_error("BinDash representative block arena exceeds reference range");
            Block<C> block;
            block.next = next; block.length = length; block.used = 1; block.ids[0] = id;
            pool.push_back(block);
            return (kind << 29) | uint32_t(pool.size() - 1);
        }
        template<size_t C>
        static bool appendRoom(rabbit_numa::Vector<Block<C>>& pool, uint32_t head, uint32_t id) {
            auto& block = pool[head & indexMask];
            if (block.used == C) return false;
            block.ids[block.used++] = id;
            ++block.length;
            return true;
        }
        uint32_t length(uint32_t head) const {
            if (head == none) return 0;
            if (head & singleton) return 1;
            const uint32_t index = head & indexMask;
            switch (head >> 29) {
                case 0: return small[index].length;
                case 1: return medium[index].length;
                case 2: return large[index].length;
                default: return full[index].length;
            }
        }
        void append(uint32_t& head, uint32_t id) {
            if (id >= singleton - 1)
                throw std::length_error("Invalid BinDash representative ID");
            if (head == none) { head = singleton | id; return; }
            if (head & singleton) {
                const uint32_t old = head & ~singleton;
                const uint32_t fresh = create(small, 0, none, 1, old);
                appendRoom(small, fresh, id);
                head = fresh;
                return;
            }
            const uint32_t total = length(head) + 1;
            switch (head >> 29) {
                case 0:
                    if (!appendRoom(small, head, id)) head = create(medium, 1, head, total, id);
                    break;
                case 1:
                    if (!appendRoom(medium, head, id)) head = create(large, 2, head, total, id);
                    break;
                case 2:
                    if (!appendRoom(large, head, id)) head = create(full, 3, head, total, id);
                    break;
                default:
                    if (!appendRoom(full, head, id)) head = create(full, 3, head, total, id);
            }
        }
        template<size_t C, class Visitor>
        static uint32_t visitBlock(const rabbit_numa::Vector<Block<C>>& pool,
                                    uint32_t head, Visitor& visitor) {
            const auto& block = pool[head & indexMask];
            // Preserve the old newest-first traversal, including tie behavior.
            for (uint32_t i = block.used; i; --i) visitor(block.ids[i - 1]);
            return block.next;
        }
        template<class Visitor> void visit(uint32_t head, Visitor&& visitor) const {
            while (head != none) {
                if (head & singleton) { visitor(head & ~singleton); break; }
                switch (head >> 29) {
                    case 0: head = visitBlock(small, head, visitor); break;
                    case 1: head = visitBlock(medium, head, visitor); break;
                    case 2: head = visitBlock(large, head, visitor); break;
                    default: head = visitBlock(full, head, visitor);
                }
            }
        }
        void clear() { small.clear(); medium.clear(); large.clear(); full.clear(); }
        size_t bytes() const {
            return small.capacity() * sizeof(Block<4>) + medium.capacity() * sizeof(Block<8>) +
                large.capacity() * sizeof(Block<16>) + full.capacity() * sizeof(Block<32>);
        }
    };
    bool compact_shared_;
    rabbit_numa::Vector<uint32_t> compact_heads_;
    phmap::flat_hash_map<uint64_t, uint32_t> heads_;
    std::vector<BinBlocks> bins_;
    size_t active_keys_ = 0, postings_ = 0;

    uint32_t head(uint64_t slot) const {
        if (compact_shared_) return compact_heads_[slot];
        const auto found = heads_.find(slot);
        return found == heads_.end() ? none : found->second;
    }
public:
    explicit RepresentativeIndex(uint32_t bins, const Index* shared = nullptr,
                                  bool compact_shared = true, int node = -1)
        : compact_shared_(shared && compact_shared),
          compact_heads_(compact_shared_ ? shared->keys() : 0, none, rabbit_numa::Allocator<uint32_t>(node)) {
        bins_.reserve(bins);
        for (uint32_t b = 0; b < bins; ++b) bins_.emplace_back(node);
    }
    void clearDelta() {
        if (compact_shared_) throw std::logic_error("Cannot clear the frozen BinDash representative view");
        heads_.clear();
        for (auto& bin : bins_) bin.clear();
        active_keys_ = postings_ = 0;
    }
    void add(uint32_t representative, const uint64_t* slots, uint32_t bins) {
        for (uint32_t b = 0; b < bins; ++b) {
            auto& h = compact_shared_ ? compact_heads_[slots[b]] : heads_.try_emplace(slots[b], none).first->second;
            if (h == none) ++active_keys_;
            bins_[b].append(h, representative);
        }
        postings_ += bins;
    }
    size_t activateBin(uint32_t bin, const std::vector<uint32_t>& representatives,
                       size_t first, size_t query_begin, const uint64_t* slots, uint32_t bins) {
        size_t new_keys = 0;
        for (size_t i = first; i < representatives.size(); ++i) {
            const uint32_t rep = representatives[i];
            auto& h = compact_heads_[slots[(size_t(rep) - query_begin) * bins + bin]];
            if (h == none) ++new_keys;
            bins_[bin].append(h, rep);
        }
        return new_keys;
    }
    void activated(size_t new_keys, size_t new_postings) {
        active_keys_ += new_keys; postings_ += new_postings;
    }
    uint64_t count(const uint64_t* slots, uint32_t bins, Scratch& scratch) const {
        scratch.begin();
        uint64_t visits = 0;
        for (uint32_t b = 0; b < bins; ++b)
            bins_[b].visit(head(slots[b]), [&](uint32_t id) { scratch.add(id); ++visits; });
        return visits;
    }
    uint64_t gather(const uint64_t* slots, uint32_t bins, std::vector<ActivePosting>& order) const {
        order.clear();
        uint64_t total = 0;
        for (uint32_t b = 0; b < bins; ++b) {
            const uint32_t h = head(slots[b]);
            if (h == none) continue;
            const uint32_t length = bins_[b].length(h);
            order.push_back({h, length, b}); total += length;
        }
        return total;
    }
    template<class Visitor> void visit(const ActivePosting& posting, Visitor&& visitor) const {
        bins_[posting.bin].visit(posting.head, std::forward<Visitor>(visitor));
    }
    size_t keys() const { return active_keys_; }
    size_t postings() const { return postings_; }
    size_t blockBytes() const {
        size_t bytes = 0;
        for (const auto& bin : bins_) bytes += bin.bytes();
        return bytes;
    }
};
} // namespace rabbit_bindash
#endif
