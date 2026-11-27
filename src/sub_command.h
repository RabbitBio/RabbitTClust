#include <iostream>
#include "SketchInfo.h"
#include "MST.h"
#include "Sketch_IO.h"
#include "common.hpp"
#include "MST_IO.h"
#ifdef GREEDY_CLUST
#include "greedy.h"
#endif

#ifdef LEIDEN_CLUST
#include "leiden.h"
#endif

#ifdef DBSCAN_CLUST
#include "dbscan.h"
#endif
#include <vector>
#include <string>
using namespace std;

void compute_sketches(vector<SketchInfo>& sketches, string inputFile, string& folder_path, bool sketchByFile, int minLen, int kmerSize, int sketchSize, string sketchFunc, bool isContainment, int containCompress, bool isSave, int threads, MinHashInvertedIndex* inverted_index = nullptr, rabbit_bindash::Builder* bindash_builder = nullptr, rabbit_setsketch::Builder* setsketch_builder = nullptr);

void compute_clusters(vector<SketchInfo>& sketches, bool sketchByFile, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, bool no_dense, string folder_path, int sketch_func_id, double threshold, bool isSave, int threads, bool use_inverted_index, bool save_rep_index, MinHashInvertedIndex* inverted_index = nullptr, const rabbit_bindash::Prepared* bindash_prepared = nullptr, const rabbit_setsketch::Prepared* setsketch_prepared = nullptr, bool full_mst = false);

void clust_from_genomes(string inputFile, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, bool sketchByFile, bool no_dense, int kmerSize, int sketchSize, double threshold, string sketchFunc, bool isContainment, int containCompress, int minLen, string folder_path, bool noSave, int threads, bool use_inverted_index, bool save_rep_index, bool full_mst = false);

bool tune_parameters(bool sketchByFile, bool isSetKmer, string inputFile, int threads, int minLen, bool& isContainment, bool& isJaccard, int& kmerSize, double& threshold, int& containCompress, int& sketchSize);
bool tune_kssd_parameters(bool sketchByFile, bool isSetKmer, string inputFile, int threads, int minLen, bool& isContainment, int& kmerSize, double& threshold, int &drlevel);

void clust_from_sketches(string folder_path, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_auto_threshold, bool is_stability, bool no_dense, double threshold, int threads, bool use_inverted_index, bool save_rep_index, bool full_mst = false);

void clust_from_mst(string folder_path, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, bool no_dense, double threshold, int threads);
void clust_from_mst_fast(string folder_path, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, bool no_dense, double threshold, int threads);

void append_clust_mst(string folder_path, string input_file, string output_file, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool no_dense, bool sketch_by_file, int min_len, bool no_save, double threshold, int threads, bool save_rep_index, bool full_mst = false);
void append_clust_mst_fast(string folder_path, string input_file, string output_file, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool no_dense, bool sketch_by_file, bool isContainment, int min_len, bool no_save, double threshold, int threads, bool save_rep_index, bool full_mst = false);

// MST RepDB (MinHash, without --fast) -- mirrors greedy's mh_repdb_* API but
// persists an MST-medoid inverted-index state (mst_state.h) instead of the
// greedy RepDB format. Used via `clust-mst --db <path> --build/--query/...`.
void mst_repdb_build_from_sketch(string folder_path, string db_path, string output_file, bool no_dense, double threshold, int threads);
void mst_repdb_build_from_genome(string input_file, string db_path, string output_file, bool sketch_by_file, int min_len, int kmer_size, int sketch_size, string sketch_func, bool is_containment, int contain_compress, bool no_dense, double threshold, int threads);
void mst_repdb_query(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int topk, int threads);
void mst_repdb_assign(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mst_repdb_append(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mst_repdb_stats(string db_path);

// MST RepDB (KSSD, with --fast).
void mst_repdb_build_from_sketch_fast(string folder_path, string db_path, string output_file, bool no_dense, bool is_containment, double threshold, int threads);
void mst_repdb_build_from_genome_fast(string input_file, string db_path, string output_file, bool sketch_by_file, int min_len, int kmer_size, int drlevel, bool no_dense, bool is_containment, double threshold, int threads);
void mst_repdb_query_fast(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int topk, int threads);
void mst_repdb_assign_fast(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mst_repdb_append_fast(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mst_repdb_stats_fast(string db_path);

void append_clust_greedy(string folder_path, string input_file, string output_file, bool sketch_by_file, int min_len, bool no_save, double threshold, int threads, bool save_rep_index);
void append_clust_greedy_fast(string folder_path, string input_file, string output_file, bool sketch_by_file, int min_len, bool no_save, double threshold, int threads, bool save_rep_index);

// KSSD RepDB (--fast)
void repdb_build_from_sketch(string folder_path, string db_path, string output_file, double threshold, int threads);
void repdb_build_from_genome(string input_file, string db_path, string output_file, bool sketch_by_file, int min_len, int kmer_size, int drlevel, double threshold, int threads);
void repdb_query(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int topk, int threads);
void repdb_assign(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void repdb_append(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void repdb_stats(string db_path);

// MinHash RepDB (without --fast)
void mh_repdb_build_from_sketch(string folder_path, string db_path, string output_file, double threshold, int threads, bool use_inverted_index);
void mh_repdb_build_from_genome(string input_file, string db_path, string output_file, bool sketch_by_file, int min_len, int kmer_size, int sketch_size, string sketch_func, bool is_containment, int contain_compress, double threshold, int threads);
void mh_repdb_query(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int topk, int threads);
void mh_repdb_assign(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mh_repdb_append(string db_path, string input_file, string output_file, bool sketch_by_file, int min_len, int threads);
void mh_repdb_stats(string db_path);

void compute_kssd_sketches(vector<KssdSketchInfo>& sketches, KssdParameters& info, bool isSave, const string inputFile, string& folder_path, bool sketchByFile, const int minLen, const int kmerSize, const int drlevel, int threads);
void compute_kssd_sketches_with_index(vector<KssdSketchInfo>& sketches, KssdParameters& info, KssdInvertedIndex& inverted_index, bool isSave, const string inputFile, string& folder_path, bool sketchByFile, const int minLen, const int kmerSize, const int drlevel, int threads);
void compute_kssd_clusters(vector<KssdSketchInfo>& sketches, const KssdParameters info, bool sketchByFile, bool no_dense, bool isContainment, const string folder_path, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, double threshold, bool isSave, int threads, double dedup_dist, int reps_per_cluster, bool save_rep_index, KssdInvertedIndex* inverted_index = nullptr, bool full_mst = false);

void clust_from_genome_fast(const string inputFile, string outputFile, string folder_path, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool is_stability, bool no_dense, bool sketchByFile, bool isContainment, const int kmerSize, const double threshold, const int drlevel, const int minLen, bool noSave, int threads, double dedup_dist, int reps_per_cluster, bool save_rep_index, bool full_mst = false);
void clust_from_sketch_fast(string folder_path, string outputFile, bool is_newick_tree, bool is_phylip_tree, bool is_nexus_tree, bool is_linkage_matrix, bool is_auto_threshold, bool no_dense, bool isContainment, double threshold, int threads, double dedup_dist, int reps_per_cluster, bool use_inverted_index, bool save_rep_index, bool full_mst = false);

// Build a reusable KSSD sketch + inverted index "database" into db_folder and exit.
// input_file can be either:
// - a plain genome file list (-l), one path per line
// - a RabbitTClust cluster output (e.g. *.cluster / *.cluster.dedup), from which genome paths will be extracted.
void build_kssd_db_fast(const string input_file, const string db_folder, bool isSetKmer, bool& isContainment, int minLen, int& kmerSize, int& drlevel, int threads);

// Graph-based clustering functions (Leiden/Louvain)
void clust_from_genome_leiden(const string inputFile, string outputFile, string folder_path, bool sketchByFile, const int kmerSize, const int drlevel, const int minLen, bool noSave, double threshold, double resolution, bool use_leiden, bool use_parallel_louvain, bool use_edge_parallel, bool use_warm_start, int knn_k, int threads);
void clust_from_sketch_leiden(string folder_path, string outputFile, double threshold, double resolution, bool use_leiden, bool use_parallel_louvain, bool use_edge_parallel, bool use_warm_start, int knn_k, int threads);
void clust_from_pregraph_leiden(string folder_path, string outputFile, double resolution, bool use_leiden, int threads);

// DBSCAN clustering functions
void clust_from_genome_dbscan(const string inputFile, string outputFile, string folder_path, bool sketchByFile, const int kmerSize, const int drlevel, const int minLen, bool noSave, double eps, int minPts, int threads, int knn_k = 0, int max_posting = 0);
void clust_from_sketch_dbscan(string folder_path, string outputFile, bool sketchByFile, double eps, int minPts, int threads, int knn_k = 0, int max_posting = 0);
void clust_from_genome_dbscan_generic(const string inputFile, string outputFile, string folder_path, bool sketchByFile, int kmerSize, int sketchSize, string sketchFunc, bool isContainment, int containCompress, int minLen, bool noSave, double eps, int minPts, int threads);
void clust_from_sketch_dbscan_generic(string folder_path, string outputFile, double eps, int minPts, int threads);
