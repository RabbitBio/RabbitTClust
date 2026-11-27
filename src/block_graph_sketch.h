#ifndef RABBIT_BLOCK_GRAPH_SKETCH_H
#define RABBIT_BLOCK_GRAPH_SKETCH_H
#include "block_graph.h"
#include <memory>

namespace rabbitgraph::detail {
// Wrap the repository implementations, not a similarly named replacement hash.
// One immutable KSSD parameter table is shared by all workers and both indices.
class CandidateSketcher {
    struct State;
    std::shared_ptr<const State> state;
  public:
    explicit CandidateSketcher(const Options &options);
    std::vector<uint64_t> features(const std::string &sequence) const;
    uint64_t shuffleFingerprint() const;
};
}
#endif
