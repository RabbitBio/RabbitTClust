[![install with conda](
https://anaconda.org/bioconda/rabbittclust/badges/version.svg)](https://anaconda.org/bioconda/rabbittclust)
[![install with conda](
https://anaconda.org/bioconda/rabbittclust/badges/latest_release_date.svg)](https://anaconda.org/bioconda/rabbittclust)
[![install with conda](
https://anaconda.org/bioconda/rabbittclust/badges/platforms.svg)](https://anaconda.org/bioconda/rabbittclust)
[![install with conda](
https://anaconda.org/bioconda/rabbittclust/badges/downloads.svg)](https://anaconda.org/bioconda/rabbittclust)

![RabbitTClust](rabbittclust.png)

# `RabbitTClust v2.4.0`
RabbitTClust is a fast and memory-efficient genome clustering tool based on sketch-based distance estimations.
It enables processing of large-scale datasets by combining dimensionality reduction techniques with streaming and parallelization on modern multi-core platforms.
RabbitTClust supports classical single-linkage hierarchical (clust-mst), greedy incremental clustering (clust-greedy), directed FracMinHash containment graphs (clust-containment), and graph-based clustering (clust-leiden) algorithms for different scenarios.

## Benchmark data
The large-scale bacterial benchmark in this study uses the bacterial collection from [NCBI RefSeq Release 233](https://ncbiinsights.ncbi.nlm.nih.gov/2026/02/19/refseq-release-233/), not the continuously updated RefSeq bacteria directory. The version-pinned, release-wide accession catalog is available in the [NCBI RefSeq archive](https://ftp.ncbi.nlm.nih.gov/refseq/release/release-catalog/archive/RefSeq-release233.catalog.gz); bacterial records are identified by `bacteria` in the RefSeq release-directory field. Do not substitute the live `assembly_summary.txt`, because its contents change as RefSeq is updated.

## Installation
`RabbitTClust v2.4.0` supports 64-bit Linux systems.

The detailed update information for this version, as well as the version history, can be found in the [`version_history`](version_history/history.md) document.

### Install from bioconda 
RabbitTClust is available from [Bioconda](https://anaconda.org/bioconda/rabbittclust).

Ensure that your machine supports at least AVX2 instructions.


### Install from source code
#### Dependencies
* cmake v.3.0 or later
* C++17
* [zlib](https://zlib.net/)
* [igraph](https://igraph.org/) (optional, required for clust-leiden)

#### Compile and install
```bash
git clone --recursive https://github.com/RabbitBio/RabbitTClust.git
cd RabbitTClust
./install.sh
```

This will compile `clust-mst`, `clust-greedy`, and `clust-containment` by default. If igraph is detected, `clust-leiden` will also be compiled.

#### Optional: Install igraph for clust-leiden
The `clust-leiden` module requires the [igraph](https://igraph.org/) library. If igraph is not found during installation, you will see a warning message, but `clust-mst` and `clust-greedy` will still be available.

**Option 1: Install via package manager** (if available)
```bash
# Ubuntu/Debian
sudo apt-get install libigraph-dev

# macOS
brew install igraph
```

**Option 2: Compile from source** (recommended for CentOS/RHEL)
```bash
cd ~
wget https://github.com/igraph/igraph/releases/download/0.10.10/igraph-0.10.10.tar.gz
tar xzf igraph-0.10.10.tar.gz
cd igraph-0.10.10
mkdir build && cd build
cmake .. -DCMAKE_INSTALL_PREFIX=$HOME/local
make -j8 && make install
```

After installing igraph, return to the RabbitTClust directory and run `./install.sh` again to compile `clust-leiden`.
## Usage

### Indexed budget selection and strict refinement

Source builds also provide `clust-budget` for selecting a fixed number of real representatives and `clust-strict` for locally refining clusters under a retained-Sketch diameter bound. Both share RabbitSketch FracMinHash construction/cache support, use complete inverted indexes, and avoid distance matrices. See the [algorithm definitions, commands, outputs, and 233 validation protocol](benchmark/233_indexed/README.md). These targets can be disabled with `-DBUILD_INDEXED_MODES=OFF`.

An experimental `block-graph` target constructs batch incremental homologous block
graphs with positional anchors, bounded edit alignment, within-batch sharing and
lossless contig paths. See the [algorithm, output format, tests and 233 species-labeled benchmark](benchmark/233_block_graph/README.md).
Its input unit is now each FASTA record (`--input-unit record`, default), not
each file; `--batch` counts sequences. Source file/record mappings are retained.
Use `--input-unit file` only to reproduce the former assembly-batch semantics.
`--compact-paths` stores the same graph as lossless interval paths without materializing
every occurrence/edge row; `--expand GRAPH -o NEW_OUTPUT` materializes those rows on demand.
Its positional index adapts MST/greedy's touched/epoch candidate counting, with
deterministic parallel index shards and verified identical-query reuse.
The quality-oriented default uses actual RabbitSketch **BinDash (64 bins)**,
verified batch-local projection, dense gap rescue (scale 8), terminal checks
(64 columns, identity 0.8), substitution consensus of accepted members, and
anchored endpoint search with evidence preservation. Original verified candidates
and their dense-gap search opportunities are retained until joint selection.
Stored representative coordinates and exact sequence reconstruction are retained.
This validated configuration improves Recall/F1 over the previous default;
it is not a claim of highest Precision or 98% recall. See the [current results and explicit ablation switches](benchmark/233_block_graph/README.md#current-default-pipeline-2026-11-27).
`--no-endpoint-search` restores the previous endpoint-disabled profile (and
implicitly disables evidence preservation unless explicitly requested).
`--no-preserve-evidence` selects the earlier endpoint-only ablation.
Context rescue and postcommit recheck remain optional and default-off.
`--sketch kssd` selects the alternative local Sketch backend. Clustering defaults
are unchanged; positional anchors and alignment still verify matches.
It is a research prototype; species labels and lossless reconstruction do not establish local homology accuracy.
`--coalesce GRAPH -o NEW_OUTPUT` is an optional, verified lossless postprocessor:
it merges only universally adjacent oriented blocks and preserves all encoded
position correspondences. `--trace-contigs 16,84` traces selected sequences in
the full construction context without changing matching decisions.
Disable it with `-DBUILD_BLOCK_GRAPH=OFF` if only clustering is needed.

Facility Location uses **all input genomes as candidates by default** (`--candidates 0`). Use `--candidates 4000` to explicitly limit the pool, or `--candidate-list` to supply a fixed pool. With the default full pool, candidate sampling is skipped and `--selection-seed` does not change the selection for a fixed Sketch dataset.

Facility selection uses safe hash-wise gain bounds, adaptive lazy batches, same-round query reuse, identical-Sketch score sharing, and AVX-512 posting counts when supported by the build target. `--progress` reports selection checkpoints; `--eager-init`, `--fixed-lazy-batch`, `--no-query-reuse`, `--no-sketch-dedup`, and `--scalar-counting` support matched verification. See the [optimization study](benchmark/233_methods/FACILITY_OPTIMIZATION_zh.md).

Measured OpenMP and NUMA settings for the dual-socket 233 experiment, including unsuccessful follow-up code optimizations, are documented in the [follow-up performance study](benchmark/233_methods/FACILITY_REFINEMENT_zh.md).

For controlled method studies, `clust-budget --candidate-policy` separates candidate sampling from `--balance`; `--candidate-list` freezes candidates, and `--pool-coverage` measures their coverage ceiling. `clust-strict --order` varies members after the same anchor. See the [proofs, complexity, research boundaries, and examples](benchmark/233_methods/METHODS_zh.md) and [controlled 233 protocol](benchmark/233_methods/PROTOCOL.md).

### Sketch selection

Use `--sketch` to select the sketch implementation. The default remains RabbitTClust's original `minhash` mode.

| `--sketch` value | Implementation and similarity estimator |
| --- | --- |
| `minhash` | Original RabbitTClust MinHash (default) |
| `kssd` | RabbitSketch KSSD; tune sampling with `--drlevel 0..3` |
| `fastkmv` | FastKMV bottom-k sketch |
| `probminhash` | Frequency-weighted ProbMinHash; estimates probability/weighted Jaccard |
| `bindash` | BinDash b-bit sketch |
| `hll` | HyperLogLog joint estimator |
| `setsketch` | SetSketch joint estimator |

All seven choices work with fresh FASTA or genome-list input in `clust-greedy`, `clust-mst`, and `clust-dbscan`. `--fast` remains available as a deprecated alias for `--sketch kssd`. For DBSCAN, KSSD retains its inverted-index accelerator; the other sketches use an exact all-pairs neighborhood search.

`-s/--sketch-size` is the requested sketch/register budget. BinDash rounds it up to a multiple of 64, while HLL and SetSketch round it up to a power of two with a minimum of 1024 registers. Distances are reported on the Mash-distance scale; ProbMinHash first estimates frequency-weighted Jaccard. Containment mode is limited to MinHash and KSSD.

The common CLI defaults are `-k 19`, `-s 1000`, `-d 0.05`, `-m 10000`, and all detected CPUs. The effective sketch defaults are:

| Sketch | Effective default configuration |
| --- | --- |
| MinHash | 1,000 hashes; the legacy automatic tuner may change MinHash parameters when neither `-k` nor `-s` is supplied |
| KSSD | CLI `k=19` is represented as an even `k=20`; `--drlevel 3` (sampling 1/4096); `-s` does not apply |
| FastKMV | 1,000 bottom-k values; seed 42 |
| ProbMinHash | 1,000 registers; frequency-weighted ProbMinHash4; seed 42; unlimited register updates (`max_L=0`); canonical k-mer occurrences sampled at 1/8 before frequency aggregation |
| BinDash | 1,024 bins (16 groups of 64); 16 bits per bin; seed 42 |
| HLL | 1,024 registers (`p=10`); Ertl joint-MLE Jaccard estimator |
| SetSketch | 1,024 registers (`p=10`); base 2, `a=5`; joint-MLE Jaccard estimator |

`--presketched` supports MinHash, KSSD, and native BinDash (Greedy/MST).
Fresh BinDash runs save finalized signatures and genome metadata in the logged
sketch directory unless `-e/--no-save` is set. Reload with
`./clust-mst --sketch bindash --presketched <directory> -d 0.05 -t 64 -o clusters`.
The saved parameters and original IDs are preserved; conflicting explicit `-k`
or `-s` options are rejected. Loading reconstructs the same prepared inverted
index and applies the same NUMA policy as FASTA construction: MST uses automatic
replicas when resource limits permit, while Greedy defaults to shared storage.
Load/index preparation time is logged separately from core clustering time.
Saving BinDash sketches alone does not request an unrestricted MST;
`--full-mst` and tree/statistics options retain their usual behavior.
`--append`, RepDB, and `--save-rep` remain limited to MinHash and KSSD.
FastKMV, ProbMinHash, HLL, and SetSketch run in memory.

BinDash indexed Greedy locates representative keys in bounded tiles of 32 queries
and 16 bins, reusing each bin's directory across queries. Representative lists
keep single IDs inline and grow through contiguous blocks of 4, 8, 16, and 32 IDs.
These layouts apply to both FASTA and saved-sketch input; they preserve distances,
threshold pruning, representative order, and tie handling. Tile/block sizes do
not depend on machine identity or dataset labels.

```bash
# MinHash is the default; these two commands are equivalent.
./clust-greedy -l -i bacteria.list -o minhash.cluster
./clust-greedy --sketch minhash -l -i bacteria.list -o minhash.cluster

# Select another RabbitSketch implementation.
./clust-mst --sketch probminhash -s 1024 -l -i bacteria.list -o probminhash.cluster
./clust-dbscan --sketch setsketch -s 1024 --eps 0.05 --minpts 5 -l -i bacteria.list -o setsketch.cluster
```

### RabbitTree (experimental)

`experimental/phylo/run.py` builds a phylogenetic tree with one FASTA assembly
(all contigs) per leaf. It is separate from RabbitTClust's clustering defaults.
Build the optional adapter with `python experimental/phylo/build_native.py`;
Python dependencies are NumPy, DendroPy, and pybind11 (build only). CCPhylo and
APPLES-2 are external dependencies, with APPLES dependencies available in the
chosen Python environment or via `--apples-pythonpath`.

The default is **component-balanced backbone selection (C)**: construct BinDash
Sketches and their inverted index, find exact connected components at a fixed
distance threshold, and distribute the backbone budget evenly across available
components by water filling. DNJ builds the backbone tree; APPLES-2 places every
remaining sample. Components use direct concurrent unions, not MST edge sorting,
and are canonically numbered so thread scheduling does not change selection.

```bash
# taxa.tsv has unique Newick-safe taxon labels and FASTA paths in taxon/path columns.
python experimental/phylo/run.py --samples taxa.tsv --output tree-output \
  --dnj /path/to/ccphylo --apples-source /path/to/apples --threads 128
```

The tree defaults are `k=19`, 16,384 BinDash bins, hash seed 42, 2,000 backbone
samples, and selection seed 20261202. Use `--backbone-size` for inputs smaller
than 2,000 samples (minimum four).

- `--selection balanced` explicitly selects the default C workflow. Its grouping
  threshold is `--cluster-threshold 0.05`; `--grouping mst` retains the older
  grouping implementation for equivalence checks.
- `--selection farthest` selects D: each new backbone sample maximizes its
  distance to the nearest selected sample. Selection distances are cached and
  reused for DNJ and placement; this option does not build the inverted index.
- `--mode full-dnj` builds directly from all samples, without APPLES placement.
- The legacy `--mode balanced` remains supported; an explicit `--selection`
  overrides the default in either backbone mode.

C is an operational default, not a claim of universally better topology.
Both selectors use only input distances and a fixed selection seed, never
reference taxonomy or reference-tree scores. Exact threshold components refer
to the BinDash estimator; the complete phylogenetic pipeline remains approximate.
Correctness checks can be run with `python experimental/phylo/test_pipeline.py`
after building the adapter (SciPy is an additional test-only dependency).

#### Experimental nucleotide-marker pipeline

`experimental/phylo/marker_pipeline.py` is a separate FASTA-to-tree entry point:
positional DNA seeds propose marker windows, DNA profile searches validate them,
profile alignments map accepted bases to fixed columns, and packed exact
mismatch/comparable-site counts feed p-distance and full DNJ. Every input
assembly remains a leaf. Ambiguous copies/columns remain missing; a sample with
no DNA evidence or disconnected pairwise evidence causes an explicit failure.
Missing pair distances in a connected evidence graph use shortest paths and
are reported separately. Neither reference taxonomy nor a reference tree is
used for inference. Seed prefiltering is heuristic, not exhaustive homology
search.

Build with `python experimental/phylo/build_marker_seed.py`. This entry point
requires Python 3.11+, NumPy, SciPy, DendroPy, pybind11 (build only), a C++17
compiler with OpenMP, zlib, HMMER's DNA tools (`nhmmer`, `hmmalign`), and CCPhylo.
The supplied library is reusable; input FASTAs are searched afresh on each run.
No profile library, genome data, cached hits, or experimental outputs are
bundled with the source.

```bash
# taxa.tsv: tab-separated taxon/path columns, with unique Newick-safe labels.
# --hmmer is the directory containing nhmmer and hmmalign.
python experimental/phylo/marker_pipeline.py --manifest taxa.tsv \
  --library /path/to/fixed-dna-library --hmmer /path/to/hmmer/bin \
  --dnj /path/to/ccphylo --output dna-tree-output --threads 128 \
  --profile-context --uniform-posterior --codon-positions 12
```

The library supplies `profiles.json` with an ordered `profiles` list containing
each `gene` and HMM match-state `columns`, `reference_dna/GENE.fna`, and
`profiles/GENE.hmm`. Phase filtering additionally requires the original
`alignments/GENE.afa`, DNA HMMs built with `MAP yes`, and each profile's
`reference_fasta_sha256`, `alignment_sha256`, and `hmm_sha256`. A
`references.json` file supplies a `references` list; each entry has an
`accession` matching its reference FASTA ID and `selected[GENE]` containing the
original CDS `header` and `length`. CDSs must be complete and already in coding
orientation. Hashes, membership, sequence reconstruction, and coordinates are
validated before deriving phases; partial or ambiguous CDS metadata is rejected.

- `--codon-positions all` is the unchanged default: retain all accepted columns.
- `--codon-positions 12` retains only reliable first/second CDS positions.
- `--codon-positions not3` additionally retains originally accepted columns
  whose phase cannot be assigned. This is an ablation option, not the default.

Phases follow each reference CDS through alignment gaps and the HMM's original
alignment map, never a modulo operation on concatenated columns. At least two
complete references must unanimously support a phase. Constant sites remain;
phase filtering neither fills missing bases nor drops samples. The complete
`markers.fna` is preserved, with the selected alignment, mask and provenance
written separately. `tree.nwk` contains the complete output tree; timing in
`metrics.json` includes fresh library indexing, FASTA search, extraction,
alignment, distance computation, DNJ and leaf validation. Compilation, cache
eviction and final diagnostic exports are outside that timer.

The additional-locus and F81-refinement prototypes are opt-in and disabled by
default. They require `build_locus_extension.py` and `build_marker_refine.py`,
respectively, and cannot currently be combined with phase filtering. They are
not claims of improved tree quality. Build all three optional modules to run
their source-only regression tests:

```bash
cd experimental/phylo
python -m unittest test_marker_phase test_pendant_coverage test_marker_pipeline \
  test_marker_seed test_marker_columns test_dna_distance test_marker_native \
  test_locus_extension test_marker_refine
```

### Directed FracMinHash containment-SCC

`clust-containment` is intended for relationships that a symmetric distance
cannot express. For FracMinHash sets `S_A` and `S_B`, it creates `A -> B` when
`|S_A ∩ S_B| / |S_A|` passes the cutoff. Thus a short or incomplete
assembly can point to a more complete container without forcing the reverse
relationship. Exact full-sketch intersections verify every retained candidate;
the inverted index is used only to recall and sparsify candidates.

```bash
# RefSeq bacterial assembly preset (the CLI defaults shown explicitly).
./clust-containment -l -i bacteria.list -o bacteria.containment.cluster \
  -k 19 --scaled 10000 -d 0.02 -t 64 \
  --candidate-hashes 128 --max-candidates 256 --max-neighbors 64

# Reuse the native FracMinHash cache for another graph threshold.
./clust-containment --load-sketch bacteria.containment.cluster.fmh \
  -o bacteria.containment.d030.cluster -d 0.03 -t 64 -e
```

The distance-form cutoff is `exp(-k*d)`; `--containment-threshold` can set it
directly. The default `d=0.02` is a conservative operating point calibrated on
RefSeq Release 233 assemblies. In fragment-recruitment or MAG screening tasks,
a looser threshold may be appropriate and should be validated for that input.

The main output is the strict strongly connected component clustering at the
requested path. Additional outputs preserve information that ordinary flat
clustering discards:

| Output | Meaning |
| --- | --- |
| `.scc.tsv`, `.members.tsv` | SCC sizes, representatives, membership, degrees, and containment roles |
| `.dag.tsv` | one representative directed relation per pair of SCCs (the acyclic containment hierarchy) |
| `.assignment.tsv` | whether an SCC reaches one unique container sink or multiple ambiguous sinks |
| `.flat.cluster` | optional unique-sink projection; ambiguous SCCs remain separate |
| `.reciprocal.cluster` | components formed only from candidate pairs passing containment in both directions |
| `.mutual.cluster` | components of the actual mutual sparse-neighbor graph |
| `.weak.cluster` | weak components after ignoring direction; useful as a permissive upper bound |
| `.summary.tsv` | graph sizes, component counts, candidate work, and stage timings |
| `.edges.tsv` | all retained directed edges, written only with `--write-edges` |

The strict SCC output is the primary result. The flat, reciprocal, mutual, and
weak projections are diagnostic views and should be selected according to the
downstream task rather than treated as interchangeable clusterings.

```bash
# clust-mst, minimum-spanning-tree-based module for RabbitTClust
Usage: ./clust-mst [OPTIONS]
Options:
  -h,--help                   Print this help message and exit
  -t,--threads INT            set the thread number, default all CPUs of the platform
  -m,--min-length UINT        set the filter minimum length (minLen), genome length less than minLen will be ignore, default 10,000
  -c,--containment INT        use AAF distance with containment coefficient, set the containCompress, the sketch size is in proportion with 1/containCompress  -k,--kmer-size INT          set the kmer size
  -s,--sketch-size INT        set the sketch size for Jaccard Index and Mash distance, default 1000
  -l,--list                   input is genome list, one genome per line
  -e,--no-save                not save the intermediate files, such as sketches or MST
  -d,--threshold FLOAT        set the distance threshold for clustering
  -o,--output TEXT REQUIRED   set the output name of cluster result
  -i,--input TEXT Excludes: --append
                              set the input file, single FASTA genome file (without -l option) or genome list file (with -l option)
  --presketched TEXT          clustering by the pre-generated sketch files rather than genomes
  --sketch TEXT               sketch algorithm: minhash, kssd, fastkmv, probminhash, bindash, hll, or setsketch (default: minhash)
  --premsted TEXT             clustering by the pre-generated mst files rather than genomes for clust-mst
  --newick-tree               output the newick tree format file for clust-mst
  --phylip-tree               output a PHYLIP-compatible tree file: tree count followed by the Newick-formatted MST
  --nexus-tree                output the NEXUS tree format file for clust-mst
  --fast                      deprecated alias for --sketch kssd
  --dense                     optional: enable density/ANI stats and MST noise-removal pass (high memory; default is off)
  --dedup-dist FLOAT          within each cluster, collapse near-duplicate nodes connected by forest edges with dist <= dedup-dist; output to <output>.dedup
  --reps-per-cluster INT      select up to k representatives per cluster (after optional dedup); output to <output>.reps
  --append TEXT Excludes: --input
                              append genome file or file list with the pre-generated sketch or MST files

# clust-greedy, greedy incremental clustering module for RabbitTClust
Usage: ./clust-greedy [OPTIONS]
Options:
  -h,--help                   Print this help message and exit
  -t,--threads INT            set the thread number, default all CPUs of the platform
  -m,--min-length UINT        set the filter minimum length (minLen), genome length less than minLen will be ignore, default 10,000
  -c,--containment INT        use AAF distance with containment coefficient, set the containCompress, the sketch size is in proportion with 1/containCompress  -k,--kmer-size INT          set the kmer size
  -s,--sketch-size INT        set the sketch size for Jaccard Index and Mash distance, default 1000
  -l,--list                   input is genome list, one genome per line
  -e,--no-save                not save the intermediate files, such as sketches or MST
  -d,--threshold FLOAT        set the distance threshold for clustering
  -o,--output TEXT REQUIRED   set the output name of cluster result
  -i,--input TEXT Excludes: --append
                              set the input file, single FASTA genome file (without -l option) or genome list file (with -l option)
  --presketched TEXT          clustering by the pre-generated sketch files rather than genomes
  --sketch TEXT               sketch algorithm: minhash, kssd, fastkmv, probminhash, bindash, hll, or setsketch (default: minhash)
  --append TEXT Excludes: --input
                              append genome file or file list with the pre-generated sketch or MST files
  --save-rep                  save representative inverted index for incremental clustering (note: may slightly affect performance)
  --dense                     optional: enable density/ANI-related MST post-processing (high memory; default is off; KSSD presketched path)

# clust-leiden, graph-based clustering module for RabbitTClust (requires igraph)
Usage: ./clust-leiden [OPTIONS]
Options:
  -h,--help                   Print this help message and exit
  -t,--threads INT            set the thread number, default all CPUs of the platform
  -m,--min-length UINT        set the filter minimum length (minLen), genome length less than minLen will be ignore, default 10,000
  -k,--kmer-size INT          set the kmer size
  -l,--list                   input is genome list, one genome per line
  -e,--no-save                not save the intermediate files, such as sketches
  -d,--threshold FLOAT        set the distance threshold for graph edge construction
  -o,--output TEXT REQUIRED   set the output name of cluster result
  -i,--input TEXT Excludes: --presketched
                              set the input file, single FASTA genome file (without -l option) or genome list file (with -l option)
  --presketched TEXT          clustering by the pre-generated sketch files rather than genomes
  --pregraph TEXT             clustering from pre-built graph (fast resolution adjustment without rebuilding graph)
  --fast                      use the kssd algorithm for sketching and distance computing (required)
  --resolution FLOAT          resolution parameter for clustering (higher = more clusters, default 1.0)
  --louvain                   use Louvain algorithm instead of Leiden (default: Leiden)
  --drlevel INT               set the dimension reduction level for Kssd sketches, default 3 with a dimension reduction of 1/4096
```

## Example:
```bash
# input is a file list, one genome path per line:
./clust-mst -l -i bact_refseq.list -o bact_refseq.mst.clust
./clust-greedy -l -i bact_genbank.list -o bact_genbank.greedy.clust

# input is a single genome file in FASTA format, one genome as a sequence:
./clust-mst -i bacteria.fna -o bacteria.mst.clust
./clust-greedy -i bacteria.fna -o bacteria.greedy.clust

# the sketch size (reciprocal of sampling proportion), kmer size, and distance threshold can be specified by -s (-c), -k, and -d options.
./clust-mst -l -k 21 -s 1000 -d 0.05 -i bact_refseq.list -o bact_refseq.mst.clust
./clust-greedy -l -k 21 -c 1000 -d 0.05 -i bact_genbank.list -o bact_genbank.greedy.clust


# for redundancy detection with clust-greedy, input is a genome file list:
# use -d to specify the distance threshold corresponding to various degrees of redundancy.
./clust-greedy -d 0.001 -l -i bacteria.list -o bacteria.out

# v.2.1.0 or later
# for last running of clust-mst, it generated a folder name in year_month_day_hour-minute-second format, such as 2023_05_06_08-49-15.
# this folder contains the sketch, mst files.
# for generator cluster from exist MST with a distance threshold of 0.045:
./clust-mst -d 0.045 --premsted 2023_05_06_08-49-15/ -o bact_refseq.mst.d.045.clust
# for generator cluster from exist sketches files of clust-mst with a distance threshold of 0.045:
./clust-mst -d 0.045 --presketched 2023_05_06_08-49-15/ -o bact_refseq.mst.d.045.clust

# for generator cluster from exist sketches of clust-greedy with a distance threshold of 0.001:
# folder 2023_05_06_08-49-15 contains the sketch files.
./clust-greedy -d 0.001 --presketched 2023_05_06_09-37-23/ -o bact_genbank.greedy.d.001.clust

# v.2.2.0 or later
# for generator cluster from exist part sketches (presketch_A_dir) and append genome set (genome_B.list) to incrementally clustering 
./clust-mst --presketched 2023_05_06_08-49-15/ -l --append genome_B.list -o append_refseq.mst.clust
./clust-mst --presketched 2023_05_06_09-37-23/ -l --append genome_B.list -o append_genbank.greedy.clust

# v.2.2.1 or later
# output the newick tree format for clust-mst, use the --newick-tree flag.
./clust-mst -l -i bacteria.list --newick-tree -o bacteria.mst.clust 

# v.2.3.0 or later
# use the efficient Kssd sketch strategy for clust-mst, use the --fast flag.
./clust-mst --fast -l -i bacteria.list -o bacteria.fast.mst.clust

# v.2.4.0 or later
# clust-greedy also supports the efficient Kssd sketch strategy with the --fast flag.
./clust-greedy --fast -l -i bacteria.list -o bacteria.fast.greedy.clust

# clust-greedy supports incremental clustering with --presketched and --append
./clust-greedy --fast --presketched 2023_05_06_09-37-23/ -l --append genome_B.list -o append.greedy.clust

# clust-leiden: graph-based clustering with Leiden algorithm (default)
# does not require a strict distance threshold, automatically finds community structure
./clust-leiden --fast -l -i bacteria.list -o bacteria.leiden.clust

# clust-leiden with Louvain algorithm (faster, simpler alternative)
./clust-leiden --fast -l -i bacteria.list -o bacteria.louvain.clust --louvain

# clust-leiden with pre-sketched data and pre-graph
./clust-leiden --fast --presketched 2023_05_06_09-37-23/ -o bacteria.leiden.clust
./clust-leiden --pregraph 2023_05_06_09-37-23 -o bacteria_r20.leiden.clust --resolution 2.0
```


## Output
The output file is in a CD-HIT output format and is slightly different when running with or without `-l` input option.  
When using the `-l` option, the input is expected to be a FASTA file list, with each file representing a genome. Without the `-l` option, the input should be a single FASTA file, with each sequence representing a genome.

#### Output format for a FASTA file list input
With `-l*` option, the tab-delimited values in the lines beginning with tab delimiters are:
* local index in a cluster
* global index of the genome
* genome length
* genome file name (including genome assembly accession number)
* sequence name (first sequence in the genome file)
* sequence comment (remaining part of the line)

**Example:**
```txt
the cluster 0 is:
    0   0   14782125nt  bacteria/GCF_000418325.1_ASM41832v1_genomic.fna     NC_021658.1     Sorangium cellulosum So0157-2, complete sequence
    1   1   14598830nt  bacteria/GCF_004135755.1_ASM413575v1_genomic.fna    NZ_CP012672.1   Sorangium cellulosum strain So ce836 chromosome, complete genome

the cluster 1 is:
    0   2   14557589nt  bacteria/GCF_002950945.1_ASM295094v1_genomic.fna    NZ_CP012673.1   Sorangium cellulosum strain So ce26 chromosome, complete genome

the cluster 2 is:
    0   3   13673866nt  bacteria/GCF_019396345.1_ASM1939634v1_genomic.fna   NZ_JAHKRM010000001.1    Nonomuraea guangzhouensis strain CGMCC 4.7101 NODE_1, whole genome shotgun sequence

......
```

#### Output format for a single FASTA file input
Without `-l` option, the tab-delimited values in the lines beginning with tab delimiters are:
* local index in a cluster
* global index of the genome
* genome length
* sequence name 
* sequence comment (remaining part of this line)

**Example:**
```txt
the cluster 0 is:
    0   0   11030030nt  NZ_GG657755.1   Streptomyces  himastatinicus ATCC 53653 supercont1.2, whole genome shotgun sequence
    1   1   11008137nt  NZ_RIBZ01000339.1   Streptomyces  sp. NEAU-LD23 C2041, whole genome shotgun sequence

the cluster 1 is:
    0   2   11006208nt  NZ_KL647031.1   Nonomuraea  candida strain NRRL B-24552 Doro1_scaffold1, whole genome shotgun sequence
    
the cluster 2 is:
    0   3   10940472nt  NZ_VTHK01000001.1   Amycolatopsis anabasis strain EGI 650086 RDPYD18112716_A.Scaf1, whole genome shotgun sequence

......
```

#### Output the newick tree format (v.2.2.1 or latter)
When the `--newick-tree` option is used, an additional output file will be generated in the Newick tree format with a suffix name of ".newick.tree".

#### Output the PHYLIP-compatible tree format
RabbitTClust2 also provides a PHYLIP-compatible tree file with the
`--phylip-tree` option. The first line specifies the number of trees (`1`),
and the following line contains the same Newick-formatted MST topology and
branch lengths. Every genome is represented as a terminal taxon; a genome at
an internal MST vertex is attached there by a zero-length leaf edge so that
the original pairwise MST path lengths are preserved.

The output suffix is `.phylip.tree`. PHYLIP-safe taxon labels and their
original names are recorded in `.phylip.tree.labels.tsv`; names that exceed
PHYLIP's label limit or contain unsupported characters receive deterministic
unique aliases. Tree output requires a connected MST and fails explicitly
instead of silently omitting disconnected components.


# Bug Report
We highly appreciate all bug reports, comments, and suggestions from our users.  
Please feel free to raise any concerns or feedback with us without hesitation by `issue`. 

## Cite

- Zhang T, Xu X, Yin Z, et al. RabbitTClust2: Fast, Scalable, and Versatile Clustering for Massive Genomic Datasets. In: *2025 IEEE International Conference on Bioinformatics and Biomedicine (BIBM)*. IEEE; 2025:1495-1502. https://doi.org/10.1109/BIBM66473.2025.11356063

- Xu X, Yin Z, Yan L, et al. RabbitTClust: enabling fast clustering analysis of millions of bacteria genomes with MinHash sketches. *Genome Biology*. 2023;24:121. https://doi.org/10.1186/s13059-023-02961-6
