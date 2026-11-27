#include "numa_locality.h"
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <system_error>
#ifdef __linux__
#include <sched.h>
#include <sys/mman.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <linux/mempolicy.h>
#endif

namespace rabbit_numa {
namespace {
std::atomic<Mode> selected{Mode::Auto};
std::string read(const std::string& path) {
    std::ifstream in(path);
    return std::string(std::istreambuf_iterator<char>(in), {});
}
size_t field(const std::string& path, const std::string& name) {
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        auto at = line.find(name + ":");
        if (at != std::string::npos) {
            std::istringstream rest(line.substr(at + name.size() + 1));
            size_t kb = 0; rest >> kb;
            return kb <= SIZE_MAX / 1024 ? kb * 1024 : 0;
        }
    }
    return 0;
}
#ifdef __linux__
std::vector<unsigned long> affinity() {
    // Do not assume CPU_SETSIZE=1024 or contiguous online CPU IDs.
    for (size_t words = 16; words <= 16384; words *= 2) {
        std::vector<unsigned long> mask(words);
        if (sched_getaffinity(0, words * sizeof(unsigned long),
                              reinterpret_cast<cpu_set_t*>(mask.data())) == 0) return mask;
        if (errno != EINVAL) break;
    }
    return {};
}
bool contains(const std::vector<unsigned long>& mask, int cpu) {
    const size_t bits = 8 * sizeof(unsigned long);
    return cpu >= 0 && size_t(cpu) / bits < mask.size() &&
        (mask[size_t(cpu) / bits] & (1UL << (size_t(cpu) % bits)));
}
void set(std::vector<unsigned long>& mask, int cpu) {
    const size_t bits = 8 * sizeof(unsigned long);
    mask[size_t(cpu) / bits] |= 1UL << (size_t(cpu) % bits);
}
#endif
}

void setMode(Mode value) { selected.store(value); }
Mode mode() { return selected.load(); }
std::vector<int> parseList(const std::string& text) {
    std::vector<int> result;
    std::istringstream in(text);
    std::string token;
    while (std::getline(in, token, ',')) {
        std::istringstream item(token);
        int first = -1, last = -1;
        if (!(item >> first) || first < 0) return {};
        item >> std::ws;
        if (item.peek() == '-') { item.get(); if (!(item >> last)) return {}; }
        else last = first;
        item >> std::ws;
        if (!item.eof() || last < first || last > 1048575) return {};
        for (int id = first; id <= last; ++id) result.push_back(id);
    }
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

std::vector<Node> discover(int workers) {
    std::vector<Node> result;
#ifdef __linux__
    if (workers < 2 || mode() == Mode::Off) return result;
    const auto cpus = affinity();
    if (cpus.empty()) return result;
    std::string status = read("/proc/self/status");
    const auto at = status.find("Mems_allowed_list:");
    if (at == std::string::npos) return result;
    const auto line = status.substr(at + 18, status.find('\n', at) - at - 18);
    const auto memory = parseList(line);
    const auto online = parseList(read("/sys/devices/system/node/online"));
    if (online.empty()) return result;
    // Honour an explicit task-level numactl --membind as well as its cpuset.
    // A VMA policy otherwise overrides that task policy. Query failure is a
    // reason to retain the shared path, not to guess a wider allowed mask.
    auto possible = parseList(read("/sys/devices/system/node/possible"));
    const size_t bits = 8 * sizeof(unsigned long);
    const size_t last = std::max(online.back(), possible.empty() ? 0 : possible.back());
    std::vector<unsigned long> policy_nodes(last / bits + 1);
    int policy = 0;
#ifdef SYS_get_mempolicy
    if (syscall(SYS_get_mempolicy, &policy, policy_nodes.data(),
                policy_nodes.size() * bits + 1, nullptr, 0) != 0) return result;
#else
    return result;
#endif
    for (int id : online) {
        if (!std::binary_search(memory.begin(), memory.end(), id)) continue;
        if ((policy & 0xff) == MPOL_BIND && !contains(policy_nodes, id)) continue;
        const std::string meminfo = "/sys/devices/system/node/node" + std::to_string(id) + "/meminfo";
        Node node{id, {}, field(meminfo, "MemFree") + field(meminfo, "Inactive(file)")};
        for (int cpu : parseList(read("/sys/devices/system/node/node" + std::to_string(id) + "/cpulist")))
            if (contains(cpus, cpu)) node.cpus.push_back(cpu);
        if (!node.cpus.empty() && node.free_bytes) result.push_back(std::move(node));
    }
    if (result.size() > size_t(workers)) result.resize(size_t(workers));
    if (result.size() < 2) result.clear();
#endif
    return result;
}

size_t availableMemory() {
    size_t result = field("/proc/meminfo", "MemAvailable");
#ifdef __linux__
    // Account for cgroup v2 limits as well as host memory. Check ancestors:
    // a leaf may say "max" while a parent supplies the effective limit.
    std::istringstream groups(read("/proc/self/cgroup"));
    std::string line;
    while (std::getline(groups, line)) {
        std::string root, suffix, limit, usage;
        if (line.compare(0, 3, "0::") == 0) {
            root = "/sys/fs/cgroup"; suffix = line.substr(3);
            limit = "/memory.max"; usage = "/memory.current";
        } else {
            const auto colon = line.find(':');
            const auto next = line.find(':', colon == std::string::npos ? 0 : colon + 1);
            if (colon == std::string::npos || next == std::string::npos) continue;
            const auto controllers = "," + line.substr(colon + 1, next - colon - 1) + ",";
            if (controllers.find(",memory,") == std::string::npos) continue;
            root = "/sys/fs/cgroup/memory"; suffix = line.substr(next + 1);
            limit = "/memory.limit_in_bytes"; usage = "/memory.usage_in_bytes";
        }
        if (suffix.find("..") != std::string::npos) suffix.clear();
        for (;;) {
            size_t maximum, current;
            std::istringstream cap(read(root + suffix + limit)), used(read(root + suffix + usage));
            if ((cap >> maximum) && (used >> current))
                result = std::min(result, maximum > current ? maximum - current : size_t(0));
            if (suffix.empty() || suffix == "/") break;
            suffix.resize(suffix.find_last_of('/'));
        }
    }
#endif
    return result;
}
size_t mappingLimit() {
    size_t value = 0;
    std::istringstream in(read("/proc/sys/vm/max_map_count")); in >> value;
    return value;
}
size_t workerNode(size_t worker, size_t team, const std::vector<Node>& nodes) {
    if (nodes.empty() || !team || worker >= team) throw std::invalid_argument("Invalid NUMA worker assignment");
    const size_t used = std::min(team, nodes.size());
    size_t cpus = 0;
    for (size_t n = 0; n < used; ++n) {
        if (nodes[n].cpus.empty()) throw std::invalid_argument("NUMA node without CPUs");
        cpus += nodes[n].cpus.size();
    }
    std::vector<size_t> quota(used);
    std::vector<long double> ideal(used);
    size_t total = 0;
    for (size_t n = 0; n < used; ++n) {
        ideal[n] = static_cast<long double>(team) * nodes[n].cpus.size() / cpus;
        quota[n] = std::max(size_t(1), size_t(ideal[n]));
        total += quota[n];
    }
    // Rounded CPU-proportional shares, but at least one worker on every
    // selected node. This matters for small/asymmetric teams (e.g. 64+1 CPUs).
    while (total != team) {
        size_t best = used;
        long double priority = -std::numeric_limits<long double>::infinity();
        for (size_t n = 0; n < used; ++n) {
            if (total > team && quota[n] == 1) continue;
            const auto deficit = total < team ? ideal[n] - quota[n] : quota[n] - ideal[n];
            if (deficit > priority) { priority = deficit; best = n; }
        }
        if (total < team) { ++quota[best]; ++total; }
        else { --quota[best]; --total; }
    }
    for (size_t n = 0; n < used; ++n) {
        if (worker < quota[n]) return n;
        worker -= quota[n];
    }
    return used - 1;
}

Affinity::Affinity(const Node* node) noexcept {
#ifdef __linux__
    try {
    if (!node) return;
    saved_ = affinity();
    if (saved_.empty()) return;
    std::vector<unsigned long> wanted(saved_.size());
    bool any = false;
    for (int cpu : node->cpus) if (contains(saved_, cpu)) { set(wanted, cpu); any = true; }
    // Never widen a caller/OMP worker's affinity, including OMP_PROC_BIND.
    bound_ = any && sched_setaffinity(0, wanted.size() * sizeof(unsigned long),
                                    reinterpret_cast<cpu_set_t*>(wanted.data())) == 0;
    } catch (...) { bound_ = false; } // optional placement, including low memory
#endif
}
Affinity::~Affinity() {
#ifdef __linux__
    if (bound_) sched_setaffinity(0, saved_.size() * sizeof(unsigned long),
                                reinterpret_cast<cpu_set_t*>(saved_.data()));
#endif
}
void* allocate(size_t bytes, int node) {
    if (!bytes) return nullptr;
    if (node < 0) return ::operator new(bytes);
#if defined(__linux__) && defined(SYS_mbind)
    const size_t bits = 8 * sizeof(unsigned long);
    std::vector<unsigned long> mask(size_t(node) / bits + 1);
    set(mask, node);
    void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (p == MAP_FAILED) throw std::bad_alloc();
    // The Linux get_nodes ABI subtracts one from maxnode before copying the
    // bitmap. Include the last bit too (node 63, 127, ...), not just nodes 0/1.
    if (syscall(SYS_mbind, p, bytes, MPOL_BIND | MPOL_F_STATIC_NODES,
                mask.data(), mask.size() * bits + 1, 0) != 0) {
        const int error = errno;
        munmap(p, bytes);
        throw std::system_error(error, std::generic_category(), "NUMA mbind");
    }
    return p;
#else
    throw std::runtime_error("NUMA node allocation unavailable");
#endif
}
void release(void* p, size_t bytes, int node) noexcept {
    if (!p) return;
    if (node < 0) { ::operator delete(p); return; }
#ifdef __linux__
    munmap(p, bytes);
#endif
}
} // namespace rabbit_numa
