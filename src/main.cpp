/*
 * This version is for result checking using single thread.
 * The input parameter and the final output is the same with the final version.
 *
 * The input can be a single file with numbers of sequences to create sketches by sequences.
 * And it can alse be a single file with list of genome files to create sketches by files(genomes).
 * This is strategy of clustering based distance computing by sequences or by genomes.
 *
 * The program includes several sections:
 * section 1: read the input arguments and init the parameters.
 * section 2: read genome files and create the sketches.
 * section 3: compute the distance matrix and generate the Minimum Spanning Tree(MST) or greedy incremental clustering.
 * section 4: generate the clusters with the MST using different distance threshold.
 *
 * Author: Xiaoming Xu
 * Mar 5, 2021
 *
 */
#include <iostream>
#include "SketchInfo.h"
#include "numa_locality.h"
#include "Sketch.h"// need to add the include path in Makefile.
#include <zlib.h>
#include "MST.h"
#include <omp.h>
#include "UnionFind.h"
#include <algorithm>
#include "common.hpp"
#include "MST_IO.h"
#include <math.h>
#include "Sketch_IO.h"
#include "bindash_io.h"

#ifdef GREEDY_CLUST
#include "greedy.h"
#endif

#ifdef LEIDEN_CLUST
#include "leiden.h"
#endif

#ifdef DBSCAN_CLUST
#include "dbscan.h"
#endif

#include <fstream>
#include <sstream>
#include <sys/sysinfo.h>
#include <sys/stat.h>

#include "CLI11.hpp"
#include "sub_command.h"

#ifdef GREEDY_CLUST
#else
#endif


using namespace std;

int main(int argc, char * argv[]){
	#ifdef GREEDY_CLUST
		CLI::App app{"clust-greedy v2.4.0, greedy incremental clustering module for RabbitTClust"};
	#elif defined(LEIDEN_CLUST)
		CLI::App app{"clust-leiden v2.4.0, graph-based community detection module for RabbitTClust"};
	#elif defined(DBSCAN_CLUST)
		CLI::App app{"clust-dbscan v2.4.0, DBSCAN density-based clustering module for RabbitTClust"};
	#else
		CLI::App app{"clust-mst v2.4.0, minimum-spanning-tree-based module for RabbitTClust"};
	#endif
	//section 1: init parameters
	int argIndex = 1;
	string inputFile = "genome.fna";
	string inputFile1 = "genome.info";
	string sketchFunc = "MinHash";
	string outputFile = "result.out";
	int threads = 1;
	threads = get_nprocs_conf();
	bool sketchByFile = false;
	bool isContainment = false;
	bool isJaccard = false;
	bool useFile = false;
	double threshold = 0.05;
	int kmerSize = 19;
	int sketchSize = 1000;
	int setsketch_np = 10;
	int containCompress = 1000;
	int drlevel = 3;
	bool mstLoadSketch = false;
	string mstSketchFile = "sketch.info";
	bool isSetKmer = false;
	uint64_t minLen = 10000;
	string folder_path;
	bool is_newick_tree = false;
	bool is_phylip_tree = false;
	bool is_nexus_tree = false;
	bool is_linkage_matrix = false;
	bool is_auto_threshold = false;
	bool is_stability = false;
	bool full_mst = false;
	bool is_fast = false;
	bool dense = false;  // --dense: enable density/ANI/noise-removal; default off (saves RAM)
	double dedup_dist = -1.0;
	int reps_per_cluster = 0;
	string buildDB_folder;

	bool noSave = false;
	bool use_inverted_index = true;  // Default: use inverted index optimization
	string bindash_numa = "auto";

	string repdb_path;
	bool repdb_build_flag = false;
	bool repdb_query_flag = false;
	bool repdb_assign_flag = false;
	bool repdb_stats_flag = false;
	int topk = 5;

	auto option_threads = app.add_option("-t, --threads", threads,  "set the thread number, default all CPUs of the platform");
	auto option_min_len = app.add_option("-m, --min-length", minLen, "set the filter minimum length (minLen), genome length less than minLen will be ignore, default 10,000");

	auto option_containment = app.add_option("-c, --containment", containCompress, "use AAF distance with containment coefficient, set the containCompress, the sketch size is in proportion with 1/containCompress");
	auto option_kmer_size = app.add_option("-k, --kmer-size", kmerSize, "set the kmer size");
	auto option_sketch_size = app.add_option("-s, --sketch-size", sketchSize, "set the sketch size for Jaccard Index and Mash distance, default 1000 (BinDash: 1024 bins; SetSketch: 1024 registers, see --np)");
	auto option_setsketch_np = app.add_option("--np", setsketch_np,
		"SetSketch register precision: 2^np registers (default 10, range 10..16)");
	option_setsketch_np->excludes(option_sketch_size);

	auto flag_input_list = app.add_flag("-l, --list", sketchByFile, "input is genome list, one genome per line");
	auto flag_no_save = app.add_flag("-e, --no-save", noSave, "not save the intermediate files, such as sketches or MST");
	bool save_rep_index = false;
	auto flag_save_rep = app.add_flag("--save-rep", save_rep_index, "save representative inverted index for incremental clustering (greedy or mst)");
	auto option_threshold = app.add_option("-d, --threshold", threshold, "set the distance threshold for clustering");
	auto option_output = app.add_option("-o, --output", outputFile, "set the output name of cluster result");
	auto option_input = app.add_option("-i, --input", inputFile, "set the input file, single FASTA genome file (without -l option) or genome list file (with -l option)");
	auto option_presketched = app.add_option("--presketched", folder_path, "clustering by the pre-generated sketch files rather than genomes");
	auto option_sketch = app.add_option(
		"--sketch", sketchFunc,
		"sketch algorithm: minhash, kssd, fastkmv, probminhash, bindash, hll, or setsketch (default: minhash)");
	auto flag_is_fast = app.add_flag("--fast", is_fast, "deprecated alias for --sketch kssd");
	auto flag_inverted_index = app.add_flag("--inverted-index,!--no-inverted-index", use_inverted_index,
		"use inverted index for MinHash Greedy and BinDash/SetSketch Greedy/MST (default on; --dense uses direct statistics for BinDash/SetSketch)");
	app.add_option("--bindash-numa", bindash_numa,
		"BinDash node-local replicas: auto (default: MST automatic, Greedy shared), on, off; respects CPU/memory masks and resource budget")
		->check(CLI::IsMember({"auto", "on", "off"}));
#if defined(GREEDY_CLUST) || (!defined(LEIDEN_CLUST) && !defined(DBSCAN_CLUST))
	auto flag_dense = app.add_flag("--dense", dense, "enable density maps, ANI histogram, and MST noise-removal pass (high memory; default: off)");
#endif

#ifdef GREEDY_CLUST
	auto option_repdb = app.add_option("--db", repdb_path,
		"RepDB file path for representative database operations.\n"
		"  Usage: --fast --db <path> <action> [options]\n"
		"  Actions:\n"
		"    --build   Build RepDB (requires --presketched <folder> or -i <list> -l)\n"
		"    --query   Find top-k nearest reps for input genomes (read-only)\n"
		"    --assign  Assign input genomes to clusters (read-only, threshold-based)\n"
		"    --append  Add new genomes, update RepDB (creates new reps if needed)\n"
		"    --stats   Print RepDB statistics report (no -o needed)\n"
		"  Examples (KSSD mode with --fast):\n"
		"    ./clust-greedy --fast --db rep.db --build --presketched sketch_dir -d 0.05 -o res.cluster\n"
		"    ./clust-greedy --fast --db rep.db --query -i new.fna -o query.tsv --top-k 10\n"
		"    ./clust-greedy --fast --db rep.db --assign -i list.txt -l -o assign.tsv\n"
		"    ./clust-greedy --fast --db rep.db --append list.txt -l -o updated.cluster\n"
		"    ./clust-greedy --fast --db rep.db --stats\n"
		"  Examples (MinHash mode without --fast):\n"
		"    ./clust-greedy --db rep.db --build --presketched sketch_dir -d 0.05 -o res.cluster\n"
		"    ./clust-greedy --db rep.db --query -i new.fna -o query.tsv --top-k 10\n"
		"    ./clust-greedy --db rep.db --stats");
	auto flag_repdb_build = app.add_flag("--build", repdb_build_flag, "Build RepDB from clustering result (use with --db)");
	auto flag_repdb_query = app.add_flag("--query", repdb_query_flag, "Query: return top-k nearest representatives with distances (use with --db, read-only)");
	auto flag_repdb_assign = app.add_flag("--assign", repdb_assign_flag, "Assign: classify genomes into existing clusters or mark as novel (use with --db, read-only)");
	auto flag_repdb_stats = app.add_flag("--stats", repdb_stats_flag, "Print RepDB statistics: reps, compression, cluster distribution, etc. (use with --db)");
	auto option_topk = app.add_option("--top-k", topk, "Number of top matches to return in --query mode (default 5)");
	auto option_drlevel = app.add_option("--drlevel", drlevel, "set the dimension-reduction level for KSSD sketches in [0, 3] (default: 3, sampling: 1/4096)");

	flag_repdb_build->needs(option_repdb);
	flag_repdb_query->needs(option_repdb);
	flag_repdb_assign->needs(option_repdb);
	flag_repdb_stats->needs(option_repdb);
	option_topk->needs(flag_repdb_query);

	flag_repdb_build->excludes(flag_repdb_query)->excludes(flag_repdb_assign)->excludes(flag_repdb_stats);
	flag_repdb_query->excludes(flag_repdb_build)->excludes(flag_repdb_assign)->excludes(flag_repdb_stats);
	flag_repdb_assign->excludes(flag_repdb_build)->excludes(flag_repdb_query)->excludes(flag_repdb_stats);
	flag_repdb_stats->excludes(flag_repdb_build)->excludes(flag_repdb_query)->excludes(flag_repdb_assign);
#endif

#ifdef DBSCAN_CLUST
	// DBSCAN parameters (only for DBSCAN mode)
	double dbscan_eps = 0.05;
	int dbscan_minpts = 5;
	int dbscan_knn = 0;  // k-NN parameter: 0 = disabled, >0 = keep k nearest neighbors per point
	int dbscan_max_posting = 0;  // max posting list size to keep (0 = disabled)
	auto option_dbscan_eps = app.add_option("--eps", dbscan_eps, "DBSCAN epsilon parameter (distance threshold, default 0.05)");
	auto option_dbscan_minpts = app.add_option("--minpts", dbscan_minpts, "DBSCAN minPts parameter (minimum points to form cluster, default 5)");
	auto option_dbscan_knn = app.add_option("--knn", dbscan_knn, "KSSD-only k-NN pre-filtering: keep k nearest neighbors per point (0=disabled)");
	auto option_dbscan_max_posting = app.add_option("--max-posting", dbscan_max_posting, "KSSD-only inverted-index pruning: drop postings larger than this value (0=disabled)");
	auto option_drlevel = app.add_option("--drlevel", drlevel, "set the dimension-reduction level for KSSD sketches in [0, 3] (default: 3, sampling: 1/4096)");
#elif defined(LEIDEN_CLUST)
	double leiden_resolution = 1.0;
	bool use_louvain = false;  // Default: use Leiden (this is clust-leiden!)
	int knn_k = 0;  // k-NN parameter: if > 0, keep only k nearest neighbors per node; if 0, use smart defaults
	string pregraph_path;
	
	// Internal flags (auto-controlled, not exposed as CLI options)
	bool use_edge_parallel = false;
	bool use_warm_start = false;
	bool use_parallel_louvain = false;  // DEPRECATED: old graph-partitioning approach, no longer used
	auto option_leiden_resolution = app.add_option("--resolution", leiden_resolution, "Resolution parameter (higher = more clusters, default 1.0)");
	auto flag_use_louvain = app.add_flag("--louvain", use_louvain, "Use Louvain algorithm (RECOMMENDED: fast & optimized, auto-enables all optimizations: edge-parallel + warm-start + knn=1000)");
	auto option_knn = app.add_option("--knn", knn_k, "k-NN filtering: keep only k nearest neighbors per node (default: 1000 for --louvain, 500 for --leiden; use 0 to disable)");
	auto option_pregraph = app.add_option("--pregraph", pregraph_path, "Cluster from pre-built graph (for fast resolution adjustment)");
	auto option_drlevel = app.add_option("--drlevel", drlevel, "set the dimension-reduction level for KSSD sketches in [0, 3] (default: 3, sampling: 1/4096)");
#elif !defined(GREEDY_CLUST)
	auto option_premsted = app.add_option("--premsted", folder_path, "clustering by the pre-generated mst files rather than genomes for clust-mst");
	app.add_flag("--full-mst", full_mst, "disable default threshold-forest pruning; MinHash/KSSD also save a reusable MST unless --no-save (automatic for tree export, density, threshold analysis and saved representative state)");
	auto flag_newick_tree = app.add_flag("--newick-tree", is_newick_tree, "output the newick tree format file for clust-mst");
	auto flag_phylip_tree = app.add_flag("--phylip-tree", is_phylip_tree, "output a PHYLIP-compatible tree file: tree count followed by the Newick-formatted MST");
	auto flag_nexus_tree = app.add_flag("--nexus-tree", is_nexus_tree, "output the NEXUS tree format file for clust-mst");
	auto flag_linkage_matrix = app.add_flag("--linkage-matrix", is_linkage_matrix, "output the single-linkage linkage matrix for clust-mst");
	auto flag_auto_threshold = app.add_flag("--auto-threshold", is_auto_threshold, "automatically select optimal threshold based on MST edge length distribution");
	auto flag_stability = app.add_flag("--stability", is_stability, "evaluate threshold stability by measuring clustering consistency under small perturbations (works with --auto-threshold or user-specified threshold)");
	auto option_drlevel = app.add_option("--drlevel", drlevel, "set the dimension-reduction level for KSSD sketches in [0, 3] (default: 3, sampling: 1/4096)");
	auto option_dedup_dist = app.add_option("--dedup-dist", dedup_dist, "within each cluster, collapse near-duplicate nodes connected by forest edges with dist <= dedup-dist; output to <output>.dedup");
	auto option_reps_per_cluster = app.add_option("--reps-per-cluster", reps_per_cluster, "select up to k representatives per cluster (after optional dedup); output to <output>.reps");
	auto option_buildDB = app.add_option("--buildDB", buildDB_folder, "build a reusable KSSD sketch+index database into the given folder and exit (clust-mst --fast only)");

	// MST RepDB mode (mirrors the greedy --db workflow, but stores / consumes the
	// MST-medoid inverted-index state produced by --save-rep).
	auto option_repdb = app.add_option("--db", repdb_path,
		"MST RepDB file path for representative database operations.\n"
		"  Usage: [--fast] --db <path> <action> [options]\n"
		"  Actions:\n"
		"    --build   Build MST RepDB (requires --presketched <folder> or -i <list> -l)\n"
		"    --query   Find top-k nearest reps for input genomes (read-only)\n"
		"    --assign  Assign input genomes to clusters (read-only, threshold-based)\n"
		"    --append  Add new genomes, update MST RepDB\n"
		"    --stats   Print MST RepDB statistics report (no -o needed)\n"
		"  Examples (KSSD mode with --fast):\n"
		"    ./clust-mst --fast --db rep.mstdb --build --presketched sketch_dir -d 0.05 -o res.cluster\n"
		"    ./clust-mst --fast --db rep.mstdb --query -i new.fna -o query.tsv --top-k 10\n"
		"    ./clust-mst --fast --db rep.mstdb --assign -i list.txt -l -o assign.tsv\n"
		"    ./clust-mst --fast --db rep.mstdb --append list.txt -l -o updated.cluster\n"
		"    ./clust-mst --fast --db rep.mstdb --stats\n"
		"  Examples (MinHash mode without --fast):\n"
		"    ./clust-mst --db rep.mstdb --build --presketched sketch_dir -d 0.05 -o res.cluster\n"
		"    ./clust-mst --db rep.mstdb --query -i new.fna -o query.tsv --top-k 10\n"
		"    ./clust-mst --db rep.mstdb --stats");
	auto flag_repdb_build = app.add_flag("--build", repdb_build_flag, "Build MST RepDB from clustering result (use with --db)");
	auto flag_repdb_query = app.add_flag("--query", repdb_query_flag, "Query: return top-k nearest representatives with distances (use with --db, read-only)");
	auto flag_repdb_assign = app.add_flag("--assign", repdb_assign_flag, "Assign: classify genomes into existing clusters or mark as novel (use with --db, read-only)");
	auto flag_repdb_stats = app.add_flag("--stats", repdb_stats_flag, "Print MST RepDB statistics: reps, compression, cluster distribution, etc. (use with --db)");
	auto option_topk = app.add_option("--top-k", topk, "Number of top matches to return in --query mode (default 5)");

	flag_repdb_build->needs(option_repdb);
	flag_repdb_query->needs(option_repdb);
	flag_repdb_assign->needs(option_repdb);
	flag_repdb_stats->needs(option_repdb);
	option_topk->needs(flag_repdb_query);

	flag_repdb_build->excludes(flag_repdb_query)->excludes(flag_repdb_assign)->excludes(flag_repdb_stats);
	flag_repdb_query->excludes(flag_repdb_build)->excludes(flag_repdb_assign)->excludes(flag_repdb_stats);
	flag_repdb_assign->excludes(flag_repdb_build)->excludes(flag_repdb_query)->excludes(flag_repdb_stats);
	flag_repdb_stats->excludes(flag_repdb_build)->excludes(flag_repdb_query)->excludes(flag_repdb_assign);
#endif
	auto option_append = app.add_option("--append", inputFile, "append genome file or file list with the pre-generated sketch or MST files");

	option_append->excludes(option_input);

	CLI11_PARSE(app, argc, argv);
	rabbit_numa::setMode(bindash_numa == "off" ? rabbit_numa::Mode::Off :
		bindash_numa == "on" ? rabbit_numa::Mode::On : rabbit_numa::Mode::Auto);
#ifdef GREEDY_CLUST
	// Snapshot copy/update overhead outweighed its faster queries in the full
	// 233-list ablation. Keep the exact optional implementation, not a slower
	// automatic default. "on" still discovers arbitrary permitted NUMA nodes.
	if (bindash_numa == "auto") rabbit_numa::setMode(rabbit_numa::Mode::Off);
#endif
	// Preserve unrestricted searches even through legacy entry points that do
	// not individually receive every tree/analysis flag.
	full_mst = full_mst || is_newick_tree || is_phylip_tree || is_nexus_tree ||
		is_linkage_matrix || is_auto_threshold || is_stability;

	string canonical_sketch = canonicalSketchName(sketchFunc);
	if(canonical_sketch.empty()){
		cerr << "ERROR: invalid --sketch value '" << sketchFunc << "'. Choose one of: "
		     << "minhash, kssd, fastkmv, probminhash, bindash, hll, setsketch" << endl;
		return 1;
	}
	if (*option_presketched && rabbit_bindash::isSketchFolder(folder_path)) {
		if (is_fast || (option_sketch->count() && canonical_sketch != "BinDash")) {
			cerr << "ERROR: --sketch conflicts with the saved BinDash sketch type" << endl;
			return 1;
		}
		canonical_sketch = "BinDash";
	}
	if(is_fast){
		if(option_sketch->count() > 0 && canonical_sketch != "KSSD"){
			cerr << "ERROR: --fast is an alias for --sketch kssd and conflicts with --sketch "
			     << sketchFunc << endl;
			return 1;
		}
		canonical_sketch = "KSSD";
		cerr << "-----WARNING: --fast is deprecated; use --sketch kssd" << endl;
	}
	sketchFunc = canonical_sketch;
	const int selected_sketch_id = sketchFunctionId(sketchFunc);
	if (*option_setsketch_np && selected_sketch_id != SKETCH_SETSKETCH) {
		cerr << "ERROR: --np requires --sketch setsketch" << endl;
		return 1;
	}
	if (selected_sketch_id == SKETCH_SETSKETCH) {
		if (setsketch_np < 10 || setsketch_np > 16 || (*option_sketch_size && sketchSize > 65536)) {
			cerr << "ERROR: SetSketch --np must be in [10, 16] and -s must not exceed 65536" << endl;
			return 1;
		}
		if (!*option_sketch_size) sketchSize = 1 << setsketch_np;
	}
	// BinDash uses groups of 64 bins; make its existing effective default
	// (1000 rounded up to 1024) explicit without changing other estimators.
	if (selected_sketch_id == SKETCH_BINDASH && !*option_sketch_size)
		sketchSize = 1024;
	if ((selected_sketch_id == SKETCH_BINDASH || selected_sketch_id == SKETCH_SETSKETCH) &&
	    (!std::isfinite(threshold) || threshold < 0.0 || threshold > 1.0)) {
		cerr << "ERROR: " << sketchFunc << " distance threshold must be finite and in [0, 1]" << endl;
		return 1;
	}
	is_fast = (selected_sketch_id == SKETCH_KSSD);
	cerr << "-----use sketch algorithm: " << sketchFunc << endl;
	if(is_fast && (drlevel < 0 || drlevel > 3)){
		cerr << "ERROR: invalid drlevel " << drlevel << ", should be in [0, 3]" << endl;
		return 1;
	}
	if(!buildDB_folder.empty() && !is_fast){
		cerr << "ERROR: --buildDB requires --sketch kssd" << endl;
		return 1;
	}

	if(isGenericRabbitSketch(selected_sketch_id)){
		if(*option_containment){
			cerr << "ERROR: --containment is currently supported only by minhash and kssd" << endl;
			return 1;
		}
		if(!repdb_path.empty() || *option_append || save_rep_index){
			cerr << "ERROR: --db, --append, and --save-rep currently support only minhash and kssd" << endl;
			return 1;
		}
		if (*option_presketched && selected_sketch_id != SKETCH_BINDASH) {
			cerr << "ERROR: --presketched currently supports minhash, kssd, and bindash" << endl;
			return 1;
		}
#if defined(DBSCAN_CLUST) || defined(LEIDEN_CLUST)
		if (*option_presketched && selected_sketch_id == SKETCH_BINDASH) {
			cerr << "ERROR: BinDash --presketched currently supports Greedy and MST" << endl;
			return 1;
		}
#endif
		// All RabbitSketch alternatives use a fixed register/sketch budget.
		// Prevent the legacy greedy MinHash tuner from switching to containment.
		isJaccard = true;
	}

	const bool no_dense = !dense;

	// Manual validation: output is required unless we're in --buildDB or --stats mode.
	if(buildDB_folder.empty() && !repdb_stats_flag && option_output->count() == 0){
		cerr << "ERROR: option -o/--output is required (unless --buildDB or --stats is used)" << endl;
		return 1;
	}

	if(threads < 1){
		fprintf(stderr, "-----Invalid thread number %d\n", threads);
		return 1;
	}
	if(option_threads){
		fprintf(stderr, "-----set the thread number %d\n", threads);
	}
	if(*option_min_len){
		fprintf(stderr, "-----set the filter minimum length: %ld\n", minLen);
	}
	if(*option_containment){
		isContainment = true;
		fprintf(stderr, "-----use AAF distance with containment coefficient, the sketch size is in porportion with 1/%d\n", containCompress);
	}
	if(*option_kmer_size){
		isSetKmer = true;
		fprintf(stderr, "-----set kmerSize: %d\n", kmerSize);
	}
	if(*option_sketch_size){
		isJaccard = true;
		fprintf(stderr, "-----set sketchSize:  %d\n", sketchSize);
	}
	if(*option_threshold){
		fprintf(stderr, "-----set threshold:  %g\n", threshold);
	}


#ifdef GREEDY_CLUST
//======clust-greedy======================================================================
	// Greedy clustering is flat (no hierarchy), so tree/linkage output (Newick, PHYLIP, NEXUS, linkage matrix) is not supported.
	// Set default threshold for greedy clustering if not provided
	if (!*option_threshold) {
		threshold = 0.05;  // Default threshold for greedy clustering
		cerr << "-----use default threshold: " << threshold << endl;
	}

	// ===== RepDB mode: --db <path> =====
	if (!repdb_path.empty()) {
		if (is_fast) {
			// KSSD RepDB path
			if (repdb_stats_flag) {
				repdb_stats(repdb_path);
				return 0;
			}
			if (repdb_build_flag) {
				if (*option_presketched) {
					repdb_build_from_sketch(folder_path, repdb_path, outputFile, threshold, threads);
				} else if (*option_input) {
					if (!isSetKmer) { kmerSize = 19; cerr << "-----use default kmerSize: " << kmerSize << endl; }
					repdb_build_from_genome(inputFile, repdb_path, outputFile, sketchByFile, minLen, kmerSize, drlevel, threshold, threads);
				} else {
					cerr << "ERROR: --build requires --presketched <folder> or -i <genome_list> -l" << endl;
					return 1;
				}
				return 0;
			}
			if (repdb_query_flag) {
				if (!*option_input) { cerr << "ERROR: --query requires -i <input_file>" << endl; return 1; }
				repdb_query(repdb_path, inputFile, outputFile, sketchByFile, minLen, topk, threads);
				return 0;
			}
			if (repdb_assign_flag) {
				if (!*option_input) { cerr << "ERROR: --assign requires -i <input_file>" << endl; return 1; }
				repdb_assign(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
			if (*option_append) {
				repdb_append(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
		} else {
			// MinHash RepDB path
			if (repdb_stats_flag) {
				mh_repdb_stats(repdb_path);
				return 0;
			}
			if (repdb_build_flag) {
				if (*option_presketched) {
					mh_repdb_build_from_sketch(folder_path, repdb_path, outputFile, threshold, threads, use_inverted_index);
				} else if (*option_input) {
					if (!isSetKmer) { kmerSize = 21; cerr << "-----use default kmerSize: " << kmerSize << endl; }
					if (!*option_sketch_size) { sketchSize = 1000; }
					mh_repdb_build_from_genome(inputFile, repdb_path, outputFile, sketchByFile, minLen, kmerSize, sketchSize, sketchFunc, isContainment, containCompress, threshold, threads);
				} else {
					cerr << "ERROR: --build requires --presketched <folder> or -i <genome_list> -l" << endl;
					return 1;
				}
				return 0;
			}
			if (repdb_query_flag) {
				if (!*option_input) { cerr << "ERROR: --query requires -i <input_file>" << endl; return 1; }
				mh_repdb_query(repdb_path, inputFile, outputFile, sketchByFile, minLen, topk, threads);
				return 0;
			}
			if (repdb_assign_flag) {
				if (!*option_input) { cerr << "ERROR: --assign requires -i <input_file>" << endl; return 1; }
				mh_repdb_assign(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
			if (*option_append) {
				mh_repdb_append(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
		}
		cerr << "ERROR: --db requires one of: --build, --query, --assign, --append, --stats" << endl;
		return 1;
	}

 if (is_fast && *option_presketched && !*option_append) {
    clust_from_sketch_fast(folder_path, outputFile, false, false, false, false, is_auto_threshold, no_dense, isContainment, threshold, threads, dedup_dist, reps_per_cluster, use_inverted_index, save_rep_index, full_mst);
    return 0;
} 

  
  if(*option_append && !*option_presketched){
		cerr << "ERROR option --append, option --presketched needed" << endl;
		return 1;
	}
	if(*option_append && *option_presketched){
		if(is_fast){
			append_clust_greedy_fast(folder_path, inputFile, outputFile, sketchByFile, minLen, noSave, threshold, threads, save_rep_index);
		} else {
			append_clust_greedy(folder_path, inputFile, outputFile, sketchByFile, minLen, noSave, threshold, threads, save_rep_index);
		}
		return 0;
	}
//======clust-greedy======================================================================
#elif defined(LEIDEN_CLUST)
//======clust-leiden======================================================================
	// Handle algorithm selection
	if (!*option_threshold) {
		threshold = 0.05;  // Default threshold for graph construction
		cerr << "-----use default threshold: " << threshold << endl;
	}
	
	if (*option_leiden_resolution) {
		cerr << "-----Resolution parameter: " << leiden_resolution << endl;
	}
	
	// Simplified Louvain: --louvain auto-enables all optimizations
	if (use_louvain && !use_edge_parallel) {
		// Auto-enable optimizations for --louvain
		use_edge_parallel = true;
		use_warm_start = true;
		
		// Auto-select knn if not specified
		if (knn_k == 0) {
			knn_k = 1000;  // Default k-NN for large datasets
			cerr << "-----Auto-enabled: edge-parallel + warm-start + knn=" << knn_k << endl;
		}
	}
	
	// Smart knn defaults based on expected dataset size
	if (knn_k == 0) {
		// If knn not specified and not using louvain, use conservative defaults
		knn_k = 500;  // Moderate default for Leiden
		cerr << "-----Auto-selecting k-NN: k=" << knn_k << " (use --knn 0 to disable)" << endl;
	}
	
	if (knn_k > 0 && knn_k < 10) {
		cerr << "WARNING: --knn value too small (" << knn_k << "), recommend at least 50. Using 50." << endl;
		knn_k = 50;
	}
	
	// Report algorithm selection
	if (use_louvain) {
		cerr << "-----Algorithm: Louvain (Optimized)" << endl;
		cerr << "  - Edge-parallel construction" << endl;
		if (use_warm_start) {
			cerr << "  - Warm-start initialization" << endl;
		}
		if (knn_k > 0) {
			cerr << "  - k-NN filtering (k=" << knn_k << ")" << endl;
		}
	} else {
		cerr << "-----Algorithm: Leiden" << endl;
		if (knn_k > 0) {
			cerr << "  - k-NN filtering (k=" << knn_k << ")" << endl;
		}
	}
	
	if (*option_pregraph) {
		cerr << "-----Clustering from pre-built graph (fast resolution adjustment)" << endl;
		clust_from_pregraph_leiden(pregraph_path, outputFile, leiden_resolution, !use_louvain, threads);
		return 0;
	}
	
	if (is_fast && *option_presketched && !*option_append) {
		clust_from_sketch_leiden(folder_path, outputFile, threshold, leiden_resolution, !use_louvain, use_parallel_louvain, use_edge_parallel, use_warm_start, knn_k, threads);
		return 0;
	}
	
	if(*option_presketched && !*option_append){
		cerr << "ERROR: clust-leiden requires --fast option" << endl;
		return 1;
	}
	
	if(!isSetKmer){
		kmerSize = 19;
		cerr << "-----use default kmerSize: " << kmerSize << endl;
	}
	
	if(is_fast){
		if(drlevel < 0 || drlevel > 3){
			cerr << "ERROR: invalid drlevel " << drlevel << ", should be in [0, 3]" << endl;
			return 1;
		}
		clust_from_genome_leiden(inputFile, outputFile, folder_path, sketchByFile, kmerSize, drlevel, minLen, noSave, threshold, leiden_resolution, !use_louvain, use_parallel_louvain, use_edge_parallel, use_warm_start, knn_k, threads);
		return 0;
	} else {
		cerr << "ERROR: clust-leiden requires --fast option" << endl;
		return 1;
	}
//======clust-leiden======================================================================
#elif defined(DBSCAN_CLUST)
//======clust-dbscan======================================================================
	cerr << "-----Using DBSCAN clustering" << endl;
	cerr << "-----DBSCAN parameters: eps=" << dbscan_eps << ", minPts=" << dbscan_minpts;
	if(dbscan_knn > 0) {
		cerr << ", knn=" << dbscan_knn;
	}
	if(dbscan_max_posting > 0) {
		cerr << ", max-posting=" << dbscan_max_posting;
	}
	cerr << endl;
	
	if(*option_presketched && !*option_append){
		if(is_fast)
			clust_from_sketch_dbscan(folder_path, outputFile, sketchByFile, dbscan_eps, dbscan_minpts, threads, dbscan_knn, dbscan_max_posting);
		else
			clust_from_sketch_dbscan_generic(folder_path, outputFile, dbscan_eps, dbscan_minpts, threads);
		return 0;
	}
	
	if(*option_append){
		cerr << "ERROR: --append not supported for DBSCAN clustering" << endl;
		return 1;
	}
	
	if(is_fast){
		if(!isSetKmer){
			kmerSize = 19;
			cerr << "-----use default kmerSize: " << kmerSize << endl;
		}
		if(drlevel < 0 || drlevel > 3){
			cerr << "ERROR: invalid drlevel " << drlevel << ", should be in [0, 3]" << endl;
			return 1;
		}
		if(!tune_kssd_parameters(sketchByFile, isSetKmer, inputFile, threads, minLen, isContainment, kmerSize, threshold, drlevel))
			return 1;
		clust_from_genome_dbscan(inputFile, outputFile, folder_path, sketchByFile, kmerSize, drlevel, minLen, noSave, dbscan_eps, dbscan_minpts, threads, dbscan_knn, dbscan_max_posting);
		return 0;
	}

	if(dbscan_knn > 0 || dbscan_max_posting > 0)
		cerr << "-----WARNING: --knn and --max-posting are KSSD-only and are ignored for " << sketchFunc << endl;
	if(!tune_parameters(sketchByFile, isSetKmer, inputFile, threads, minLen,
	                   isContainment, isJaccard, kmerSize, threshold,
	                   containCompress, sketchSize))
		return 1;
	clust_from_genome_dbscan_generic(inputFile, outputFile, folder_path, sketchByFile,
	                                  kmerSize, sketchSize, sketchFunc, isContainment,
	                                  containCompress, minLen, noSave, dbscan_eps,
	                                  dbscan_minpts, threads);
	return 0;
//======clust-dbscan======================================================================
#else
//======clust-mst=========================================================================
	// Set default threshold for MST clustering if not provided
	if (!*option_threshold) {
		threshold = 0.05;  // Default threshold for MST clustering
		cerr << "-----use default threshold: " << threshold << endl;
	}

	// ===== MST RepDB mode: --db <path> =====
	if (!repdb_path.empty()) {
		if (is_fast) {
			// KSSD MST RepDB path.
			if (repdb_stats_flag) {
				mst_repdb_stats_fast(repdb_path);
				return 0;
			}
			if (repdb_build_flag) {
				if (*option_presketched) {
					mst_repdb_build_from_sketch_fast(folder_path, repdb_path, outputFile, no_dense, isContainment, threshold, threads);
				} else if (*option_input) {
					if (!isSetKmer) { kmerSize = 21; cerr << "-----use default kmerSize: " << kmerSize << endl; }
					mst_repdb_build_from_genome_fast(inputFile, repdb_path, outputFile, sketchByFile, minLen, kmerSize, drlevel, no_dense, isContainment, threshold, threads);
				} else {
					cerr << "ERROR: --build requires --presketched <folder> or -i <genome_list> -l" << endl;
					return 1;
				}
				return 0;
			}
			if (repdb_query_flag) {
				if (!*option_input) { cerr << "ERROR: --query requires -i <input_file>" << endl; return 1; }
				mst_repdb_query_fast(repdb_path, inputFile, outputFile, sketchByFile, minLen, topk, threads);
				return 0;
			}
			if (repdb_assign_flag) {
				if (!*option_input) { cerr << "ERROR: --assign requires -i <input_file>" << endl; return 1; }
				mst_repdb_assign_fast(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
			if (*option_append) {
				mst_repdb_append_fast(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
		} else {
			// MinHash MST RepDB path.
			if (repdb_stats_flag) {
				mst_repdb_stats(repdb_path);
				return 0;
			}
			if (repdb_build_flag) {
				if (*option_presketched) {
					mst_repdb_build_from_sketch(folder_path, repdb_path, outputFile, no_dense, threshold, threads);
				} else if (*option_input) {
					if (!isSetKmer) { kmerSize = 21; cerr << "-----use default kmerSize: " << kmerSize << endl; }
					if (!*option_sketch_size) { sketchSize = 1000; }
					mst_repdb_build_from_genome(inputFile, repdb_path, outputFile, sketchByFile, minLen, kmerSize, sketchSize, sketchFunc, isContainment, containCompress, no_dense, threshold, threads);
				} else {
					cerr << "ERROR: --build requires --presketched <folder> or -i <genome_list> -l" << endl;
					return 1;
				}
				return 0;
			}
			if (repdb_query_flag) {
				if (!*option_input) { cerr << "ERROR: --query requires -i <input_file>" << endl; return 1; }
				mst_repdb_query(repdb_path, inputFile, outputFile, sketchByFile, minLen, topk, threads);
				return 0;
			}
			if (repdb_assign_flag) {
				if (!*option_input) { cerr << "ERROR: --assign requires -i <input_file>" << endl; return 1; }
				mst_repdb_assign(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
			if (*option_append) {
				mst_repdb_append(repdb_path, inputFile, outputFile, sketchByFile, minLen, threads);
				return 0;
			}
		}
		cerr << "ERROR: --db requires one of: --build, --query, --assign, --append, --stats" << endl;
		return 1;
	}

	if(is_fast){
		if(!buildDB_folder.empty()){
			if(!sketchByFile){
				cerr << "ERROR: --buildDB currently requires -l/--list (genome file list or cluster output with file paths)" << endl;
				return 1;
			}
			if(option_input->count() == 0){
				cerr << "ERROR: --buildDB requires -i/--input (a genome list or a *.cluster/*.cluster.dedup file)" << endl;
				return 1;
			}
			build_kssd_db_fast(inputFile, buildDB_folder, isSetKmer, isContainment, (int)minLen, kmerSize, drlevel, threads);
			return 0;
		}
		if(*option_premsted && !*option_append){
			clust_from_mst_fast(folder_path, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, no_dense, threshold, threads);
			return 0;
		}
		if(*option_presketched && !*option_append){
			clust_from_sketch_fast(folder_path, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, no_dense, isContainment, threshold, threads, dedup_dist, reps_per_cluster, use_inverted_index, save_rep_index, full_mst);
			return 0;
		}
		if(*option_append && !*option_premsted && !*option_presketched){
			cerr << "ERROR: option --append, option --presketched or --premsted needed" << endl;
			return 1;
		}
		if(*option_append && (*option_presketched || *option_premsted)){
			append_clust_mst_fast(folder_path, inputFile, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, no_dense, sketchByFile, isContainment, minLen, noSave, threshold, threads, save_rep_index, full_mst);
			return 0;
		}
		if(!tune_kssd_parameters(sketchByFile, isSetKmer, inputFile, threads, minLen, isContainment, kmerSize, threshold, drlevel)){
			return 1;
		}
		clust_from_genome_fast(inputFile, outputFile, folder_path, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, no_dense, sketchByFile, isContainment, kmerSize, threshold, drlevel, minLen, noSave, threads, dedup_dist, reps_per_cluster, save_rep_index, full_mst);
		return 0;
	}

	if(*option_premsted && !*option_append){
		clust_from_mst(folder_path, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, no_dense, threshold, threads);
		return 0;
	}
	if(*option_append && !*option_presketched && !*option_premsted){
		cerr << "ERROR option --append, option --presketched or --premsted needed" << endl;
		return 1;
	}
	if(*option_append && (*option_premsted || *option_presketched)){
		append_clust_mst(folder_path, inputFile, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, no_dense, sketchByFile, minLen, noSave, threshold, threads, save_rep_index, full_mst);
		return 0;
	}
//======clust-mst=========================================================================
#endif
	
	if(*option_presketched && !*option_append){
		if (selected_sketch_id == SKETCH_BINDASH) {
			try {
				const auto header = rabbit_bindash::sketchHeader(folder_path);
				if (*option_kmer_size && kmerSize != int(header.k))
					throw std::invalid_argument("-k conflicts with the saved BinDash k-mer size");
				const uint64_t requested_bins = ((uint64_t(std::max(sketchSize, 64)) + 63) / 64) * 64;
				if (*option_sketch_size && requested_bins != header.bins)
					throw std::invalid_argument("-s conflicts with the saved BinDash bin count");
				vector<SketchInfo> sketches;
				bool by_file = false;
				auto prepared = rabbit_bindash::loadSketchFolder(folder_path, sketches, by_file,
				    threads, use_inverted_index && no_dense);
				compute_clusters(sketches, by_file, outputFile, is_newick_tree, is_phylip_tree,
				    is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, no_dense,
				    folder_path, SKETCH_BINDASH, threshold, false, threads, use_inverted_index,
				    false, nullptr, prepared.get(), nullptr, full_mst);
				for (auto& info : sketches) delete info.binDash;
				return 0;
			} catch (const std::exception& e) {
				cerr << "ERROR: " << e.what() << endl;
				return 1;
			}
		}
		clust_from_sketches(folder_path, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_auto_threshold, is_stability, no_dense, threshold, threads, use_inverted_index, save_rep_index, full_mst);
		return 0;
	}

	if(!tune_parameters(sketchByFile, isSetKmer, inputFile, threads, minLen, isContainment, isJaccard, kmerSize, threshold, containCompress, sketchSize)){
		return 1;
	}
  if(is_fast){
  
    clust_from_genome_fast(inputFile, outputFile, folder_path, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, no_dense, sketchByFile, isContainment, kmerSize, threshold, drlevel, minLen, noSave, threads, dedup_dist, reps_per_cluster, save_rep_index, full_mst);
    return 0;

  }
	
	clust_from_genomes(inputFile, outputFile, is_newick_tree, is_phylip_tree, is_nexus_tree, is_linkage_matrix, is_auto_threshold, is_stability, sketchByFile, no_dense, kmerSize, sketchSize, threshold,sketchFunc, isContainment, containCompress, minLen, folder_path, noSave, threads, use_inverted_index, save_rep_index, full_mst);

	return 0;
}//end main
