#ifndef RABBIT_BLOCK_GRAPH_INDEX_H
#define RABBIT_BLOCK_GRAPH_INDEX_H
#include <algorithm>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace rabbitgraph::detail {
// Internal, query-sized epoch accumulator. Unlike a dense per-representative
// array this does not multiply the entire graph size by the worker count.
class EpochGroups {
    struct Slot {
        uint64_t key = 0;
        uint32_t epoch = 0, group = 0;
    };
    std::vector<Slot> slots;
    uint32_t epoch;
    static uint64_t hash(uint64_t x) {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    void grow() {
        size_t size = slots.empty() ? 64 : slots.size() * 2;
        if (size <= slots.size())
            throw std::length_error("candidate table capacity overflow");
        slots.assign(size, {});
        for (uint32_t i = 0; i < groups.size(); ++i) {
            size_t p = hash(groups[i].key) & (size - 1);
            while (slots[p].epoch == epoch)
                p = (p + 1) & (size - 1);
            slots[p] = {groups[i].key, epoch, i};
        }
    }

  public:
    struct Group {
        uint64_t key;
        uint32_t head = UINT32_MAX, count = 0;
    };
    std::vector<Group> groups;
    explicit EpochGroups(uint32_t initial_epoch = 1) : epoch(initial_epoch ? initial_epoch : 1) {}
    void reset() {
        groups.clear();
        if (++epoch == 0) {
            for (auto &slot : slots)
                slot.epoch = 0;
            epoch = 1;
        }
    }
    Group &touch(uint64_t key) {
        if (groups.size() * 2 >= slots.size())
            grow();
        size_t p = hash(key) & (slots.size() - 1);
        while (slots[p].epoch == epoch && slots[p].key != key)
            p = (p + 1) & (slots.size() - 1);
        if (slots[p].epoch != epoch) {
            if (groups.size() >= UINT32_MAX)
                throw std::length_error("too many active candidates");
            // Insert into groups first: an allocation failure leaves no live slot.
            groups.push_back({key, UINT32_MAX, 0});
            slots[p] = {key, epoch, uint32_t(groups.size() - 1)};
        }
        return groups[slots[p].group];
    }
    size_t capacityBytes() const {
        return slots.capacity() * sizeof(Slot) + groups.capacity() * sizeof(Group);
    }
};

struct PositionPosting {
    uint32_t block, pos_direction;
};
// Singleton keys require no allocation. Larger lists use contiguous postings,
// retaining insertion order and the original cap/duplicate-check semantics.
class PositionList {
    union Storage {
        PositionPosting one;
        PositionPosting *many;
        Storage() : one{} {}
    } storage;
    uint32_t count = 0, capacity = 1;
    void release() noexcept {
        if (capacity > 1)
            delete[] storage.many;
    }
    void moveFrom(PositionList &other) noexcept {
        count = other.count;
        capacity = other.capacity;
        if (capacity > 1)
            storage.many = other.storage.many;
        else
            storage.one = other.storage.one;
        other.count = 0;
        other.capacity = 1;
        other.storage.one = {};
    }

  public:
    PositionList() = default;
    PositionList(const PositionList &) = delete;
    PositionList &operator=(const PositionList &) = delete;
    PositionList(PositionList &&other) noexcept { moveFrom(other); }
    PositionList &operator=(PositionList &&other) noexcept {
        if (this != &other) {
            release();
            moveFrom(other);
        }
        return *this;
    }
    ~PositionList() { release(); }
    uint32_t size() const { return count; }
    const PositionPosting *data() const { return capacity > 1 ? storage.many : &storage.one; }
    PositionPosting *data() { return capacity > 1 ? storage.many : &storage.one; }
    uint32_t eraseBlock(uint32_t block) {
        uint32_t keep=0,old=count;
        for (uint32_t i=0;i<old;++i)if (data()[i].block!=block)data()[keep++]=data()[i];
        count=keep;return old-keep;
    }
    void push_back(PositionPosting value) {
        if (count == capacity) {
            uint32_t next = uint32_t(std::min(uint64_t(capacity) * 2, uint64_t(UINT32_MAX - 1)));
            if (next <= capacity)
                throw std::length_error("posting list capacity overflow");
            auto buffer = std::make_unique<PositionPosting[]>(next);
            std::copy_n(data(), count, buffer.get());
            release();
            storage.many = buffer.release();
            capacity = next;
        }
        data()[count++] = value;
    }
};
} // namespace rabbitgraph::detail
#endif
