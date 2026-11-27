#ifndef RABBIT_INDEXED_MST_REDUCE_H
#define RABBIT_INDEXED_MST_REDUCE_H

#include "MSTTypes.h"
#include "UnionFind.h"
#include <algorithm>
#include <cstddef>
#include <vector>

// Same decomposition as the existing MinHash/KSSD implementation:
// enumerate each candidate edge once, retain each worker's local MSF, then
// run Kruskal on their union. A local non-tree edge cannot be needed by the
// global MST (cycle property, with a common total order for ties).
namespace rabbit_mst {
inline bool edgeLess(const EdgeInfo& a, const EdgeInfo& b) {
    if (a.dist != b.dist) return a.dist < b.dist;
    if (a.preNode != b.preNode) return a.preNode < b.preNode;
    return a.sufNode < b.sufNode;
}

inline void reduce(std::vector<EdgeInfo>& edges, size_t vertices) {
    if (edges.empty()) return;
    std::sort(edges.begin(), edges.end(), edgeLess);
    UnionFind uf(static_cast<int>(vertices));
    size_t out = 0;
    for (size_t i = 0; i < edges.size(); ++i) {
        const auto edge = edges[i];
        if (uf.connected(edge.preNode, edge.sufNode)) continue;
        uf.merge(edge.preNode, edge.sufNode);
        edges[out++] = edge;
        if (out + 1 == vertices) break;
    }
    edges.resize(out);
    uf.clear();
}

class LocalForest {
public:
    explicit LocalForest(size_t vertices)
        : vertices_(vertices), limit_(std::max<size_t>(4096, 2 * vertices)) {}
    void add(EdgeInfo edge) {
        edges.push_back(edge);
        ++accepted;
        if (edges.size() >= limit_) finish();
    }
    void finish() {
        reduce(edges, vertices_);
        ++reductions;
    }
    std::vector<EdgeInfo> edges;
    size_t accepted = 0, reductions = 0;
private:
    size_t vertices_, limit_;
};

inline std::vector<EdgeInfo> merge(std::vector<LocalForest>& local,
                                 size_t vertices, std::vector<EdgeInfo> initial = {}) {
    // Bound the merge buffer as well; do not materialize all worker forests
    // or all threshold-admissible edges at once.
    for (auto& part : local) {
        initial.insert(initial.end(), part.edges.begin(), part.edges.end());
        reduce(initial, vertices);
        std::vector<EdgeInfo>().swap(part.edges);
    }
    reduce(initial, vertices);
    return initial;
}
} // namespace rabbit_mst
#endif
