#ifndef RABBIT_NUMA_LOCALITY_H
#define RABBIT_NUMA_LOCALITY_H

#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// Optional Linux NUMA support, with no libnuma dependency. No global memory
// policy changes: only explicitly owned replica allocations are node-bound.
namespace rabbit_numa {
enum class Mode { Auto, Off, On };
void setMode(Mode mode);
Mode mode();
std::vector<int> parseList(const std::string& text);
struct Node { int id; std::vector<int> cpus; size_t free_bytes = 0; };
std::vector<Node> discover(int workers);
size_t availableMemory();
size_t mappingLimit();
size_t workerNode(size_t worker, size_t team, const std::vector<Node>& nodes);

class Affinity {
public:
    explicit Affinity(const Node* node) noexcept;
    ~Affinity();
    bool bound() const { return bound_; }
    Affinity(const Affinity&) = delete;
    Affinity& operator=(const Affinity&) = delete;
private:
    std::vector<unsigned long> saved_;
    bool bound_ = false;
};

void* allocate(size_t bytes, int node);
void release(void* pointer, size_t bytes, int node) noexcept;
template<class T> struct Allocator {
    using value_type = T;
    int node = -1;
    Allocator() noexcept = default;
    explicit Allocator(int n) noexcept : node(n) {}
    template<class U> Allocator(const Allocator<U>& other) noexcept : node(other.node) {}
    T* allocate(size_t n) {
        if (n > std::numeric_limits<size_t>::max() / sizeof(T)) throw std::bad_alloc();
        return static_cast<T*>(rabbit_numa::allocate(n * sizeof(T), node));
    }
    void deallocate(T* p, size_t n) noexcept { release(p, n * sizeof(T), node); }
    template<class U> bool operator==(const Allocator<U>& other) const { return node == other.node; }
    template<class U> bool operator!=(const Allocator<U>& other) const { return node != other.node; }
};
template<class T> using Vector = std::vector<T, Allocator<T>>;
} // namespace rabbit_numa
#endif
