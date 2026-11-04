#ifndef RABBITTCLUST_INDEXED_CLUSTERING_H
#define RABBITTCLUST_INDEXED_CLUSTERING_H

#include "sketch_dataset.h"
#include <map>
#include <string>
#include <vector>

namespace rabbittclust {
using IndexedMetrics = std::map<std::string, double>;
struct IndexedPartition {
    std::vector<std::vector<uint32_t>> groups;
    std::vector<uint32_t> labels;
    std::vector<double> representative_similarity;
    IndexedMetrics metrics;
};
struct BudgetOptions {
    uint32_t budget = 200;
    // Zero uses every input genome; a positive value limits the candidate pool.
    uint32_t candidates = 0;
    uint64_t selection_seed = 42;
    int threads = 1;
    uint32_t lazy_batch = 128;
    bool lazy_initialization = true;
    bool adaptive_lazy_batch = true;
    bool reuse_queries = true;
    bool vectorized_counting = true;
    bool deduplicate_candidates = true;
    bool progress = false;
    uint32_t greedy_batch = 512;
    double balance = 0.0;
    double parent_distance = 0.05;
    bool size_pruning = true;
    std::string method = "facility";
    // With a limited pool, auto preserves the original sampling policy;
    // explicit policies decouple sampling from the balance weight. Full pools
    // bypass sampling regardless of policy. No taxonomy is consulted.
    std::string candidate_policy = "auto";
    double candidate_mix = 0.5;
    std::vector<uint32_t> candidate_ids;
    bool pool_coverage = false;
};
struct BudgetCheckpoint {
    uint32_t representatives;
    double seconds;
    uint64_t gain_evaluations, posting_visits;
};
struct BudgetResult {
    std::vector<uint32_t> representatives;
    std::vector<uint32_t> candidates;
    std::vector<uint32_t> assignment;
    std::vector<double> similarity;
    std::vector<double> gains;
    std::vector<double> pool_similarity;
    std::vector<BudgetCheckpoint> checkpoints;
    IndexedMetrics metrics;
};
struct StrictOptions {
    int threads = 1;
    double distance = 0.05;
    double parent_distance = 0.05;
    uint32_t greedy_batch = 512;
    uint32_t anchor_candidates = 4;
    bool certificates = true;
    bool size_pruning = true;
    // The same selected anchor stays first; this controls remaining members.
    std::string order = "anchor";
    uint64_t order_seed = 42;
};
struct StrictWitness {
    uint32_t left, right, parent;
    double similarity;
};
struct StrictResult {
    IndexedPartition partition;
    IndexedPartition parents;
    std::vector<StrictWitness> witnesses;
    IndexedMetrics metrics;
};

double retainedJaccard(const FracNode& a, const FracNode& b);
double mashFromJaccard(double similarity, int k);
double jaccardForMash(double distance, int k);
IndexedPartition indexedGreedy(const SketchDataset& data, double distance,
                              int threads, uint32_t batch, bool size_pruning = true);
BudgetResult indexedBudget(const SketchDataset& data, const BudgetOptions& options);
StrictResult indexedStrict(const SketchDataset& data, const StrictOptions& options,
                           const IndexedPartition* supplied_parents = nullptr);
IndexedPartition loadParentClusters(const SketchDataset& data, const std::string& path);
void writeIndexedPartition(const SketchDataset& data, const IndexedPartition& partition,
                           const std::string& path, double distance);
}
#endif
