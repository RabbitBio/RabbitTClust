# Batch incremental homologous block graph prototype

`block-graph` constructs a native, lossless block/occurrence/path representation
from assembled DNA. It is an experimental implementation of snapshot queries,
within-batch sharing and deferred block splitting. It does **not** yet establish
biological accuracy equivalent to PanGraph or provide an orthology caller.

See [the implementation and validation findings (Chinese)](RESULTS_zh.md),
including the measured batch/order sensitivity and output fragmentation.

## Current default pipeline (2026-11-27)

The current defaults select the **best validated Recall/F1 combination**, not
the configuration with the highest Precision alone. No new data-specific
thresholds, input sorting or changes to the graph format are introduced here.
Each FASTA record is one input unit, in the supplied order.

```bash
build-block/block-graph -i genomes.list -o /path/to/new-graph -t 8
```

This now enables the following quality settings without extra flags:

```text
--input-unit record --batch 32
--sketch bindash --sketch-k 20 --sketch-bins 64
--sketch-candidates 16 --sketch-postings 256
--batch-matching verified --rescue-anchor-scale 8
--terminal-window 64 --terminal-identity 0.8
--representative-consensus
```

The remaining matching parameters stay at k=19, anchor scale=64, tile scale=1024,
maximum tile=4096, minimum match=128, minimum anchors=3, positional posting cap=64,
candidate chains=8, identity=0.95 and maximum edits=128. Threads remain 8;
`--compact-paths`, `--min-span-tiles`, and post-build coalescing remain opt-in.
BinDash's 64 x 16-bit packed signature is **128 bytes**, excluding index overhead;
explicit `--sketch-bins 4096` still provides an 8 KiB packed signature.

Processing is: working tiles -> BinDash inverted-index candidates -> sparse
anchors and direct local alignment -> dense rescue of uncovered gaps -> verified
batch-local projection -> disjoint interval selection and preserved exclusive
CIGAR slices -> batch commit and index refresh -> lossless block/path export.
Minimum discovery length is checked on the final aligned interval, not just its
exact seed core. Short children of an accepted projection must preserve every
composed homology column under direct verification.

Consensus changes **matching bases only**, using substitution votes from already
accepted members. Indel coordinates and stored actual representative DNA remain
unchanged; matches are re-encoded against that stored DNA for reconstruction.
Prior-batch profiles are immutable during parallel queries. Changed consensus
Sketch signatures and seed caches are refreshed between batches. This improves
Recall/F1 in the completed comparisons, but slightly lowers Precision.

| Public ALF dataset | Earlier native P / R / F1 (%) | Current default P / R / F1 (%) | PanGraph P / R / F1 (%) |
| --- | --- | --- | --- |
| PAM3, development | 99.721 / 91.777 / 95.584 | 99.714 / 94.108 / 96.830 | 99.840 / 99.893 / 99.867 |
| PAM9, held-out before scoring | 99.278 / 65.890 / 79.209 | 99.252 / 70.449 / 82.406 | 99.232 / 96.180 / 97.682 |

PAM labels are simulator parameters, **not measured nucleotide divergence**.
On the fixed real100 panel (all 4,950 sequence pairs), the current configuration
has 98.569% of its correspondence pairs supported by PanGraph, covers 95.026% of
PanGraph pairs, and has Jaccard 93.733%. These are **agreement**, not truth-based
Precision/Recall. The measured build took 12.42 s and 1.441 GiB, versus the earlier
native baseline's 7.85 s and 1.215 GiB in the paired run. Both reconstructed all
100 records exactly. The prior PanGraph run took 6,494 s and 12.229 GiB; this is
not an equal-accuracy speedup claim. **98% recall has not been achieved.**

Results above come from completed, explicitly configured runs, not a new tuning
experiment. Large input datasets, graphs, external tool binaries and local run
directories are not shipped in Git. The source evaluation scripts are included;
the historical sections below describe their original frozen configurations.

For independent ablations, use `--no-representative-consensus`,
`--rescue-anchor-scale 0`, or `--terminal-window 0` explicitly. Invalid combinations
are rejected, not silently weakened. In particular:

```bash
# Positional-only candidate control, with the other quality features retained:
build-block/block-graph -i genomes.list -o /path/to/no-sketch \
  --sketch none --rescue-anchor-scale 0

# Former whole-residual profile (current core fixes still apply):
build-block/block-graph -i genomes.list -o /path/to/legacy-profile \
  --sketch none --batch-matching whole --rescue-anchor-scale 0 \
  --terminal-window 0 --no-representative-consensus
```

`--batch-matching local` also requires `--no-representative-consensus`.
If reducing primary anchor scale to 8 or below, disable rescue or explicitly
choose a smaller positive rescue scale. Frozen benchmark launchers preserve their
historical explicit profiles rather than inheriting these new defaults.

## Frozen generalization ablation (2026-11-27)

`--min-span-tiles` is **optional and default-off**. It coarsens proposed working
cuts using the existing `--min-match`, without a new length threshold. Within a
known-DNA/IUPAC run, retained cuts and the tail are at least `min-match` apart;
short entire runs stay intact. Long spans are balanced below `max-tile`, which
must be at least twice `min-match`. No contig or uncertainty boundary is crossed.
Canonical strand choice controls cut thinning. This affects matching and is
**not** the lossless post-build `--coalesce` operation. Short unmatched residuals
can still become short representatives after matching.

The builder does not consult taxonomic labels, sequence identifiers, PanGraph or
MUMmer to make these decisions. Sketch, anchor, acceptance, terminal and batch
parameters stayed frozen. The completed `generalization_20261127/` experiment
contains the preselection policy, protocol, implementation hashes, all six graph
runs, 17 predefined WGA pair comparisons, tests and a completion hash manifest.
There are 100 development records and two disjoint 64-record holdouts (E. coli
and S. aureus). Assemblies were selected by accession hash; their longest actual
FASTA record was used, not a concatenation or certified complete chromosome.
No simulated/stress accuracy datasets were used. All 456 record reconstructions
passed. See `summary.tsv` and `evaluation.json` for both gains and losses.

The frozen min-span arm reduced held-out block counts by 15.79% and 16.37%, but
increased pooled unique-WGA coverage by only 0.131 and 0.216 percentage points;
three E. coli pairs and one S. aureus pair lost supported correspondence. These
are independent-alignment agreement measurements, **not precision/recall**.
The feature therefore remains optional, without outcome-driven threshold tuning.
The holdouts are now evaluated data, not an untouched final test set.

`generalization_ablation.py prepare/build/evaluate/finalize` implements the frozen
protocol (run `--help`). Evaluation can safely resume already completed WGA
files; all fixed pairs, including zero-alignment pairs, remain in the report.
The pinned local MUMmer source randomizes reference N bases. The opt-in delta
adapter checks known-base errors strictly and ambiguity-bounded error counts,
then excludes non-ACGT position pairs identically from WGA and both graph arms.
This does not eliminate preprocessing effects on the WGA alignment path.

`representative_control.py` and `block-graph-interval-probe` implement a separate,
bounded, read-only member-vs-canonical interval control, not an allele index.
The same query intervals, thresholds and terminal guard are used in both arms.
In the frozen worst-pair diagnosis, changing the target to the original member
recovered 13,644 of 190,512 budget-rejected position pairs (7.16%). That is a
diagnostic potential, not a validated graph merge or an overall recall gain.

## Lossless coalescing and real-pair diagnosis (2026-11-27)

This phase uses only the existing 100 real records, unchanged original order,
BinDash64, batch32, dense rescue8 and terminal64/0.8. No simulated/stress data,
new allele index, boundary snapping or search-parameter changes are involved.

```bash
build-block-recall/block-graph --coalesce /absolute/completed/graph \
  -o /absolute/new/coalesced-graph -t 128
build-block-recall/block-graph --expand /absolute/new/coalesced-graph \
  -o /absolute/new/expanded-graph -t 8
ctest --test-dir build-block-recall \
  -R '^(block-graph-coalescing|block-graph-real-coordinate|block-graph-real-pair-arithmetic)$' \
  --output-on-failure
```

`--coalesce` is separate from building, always verifies reconstruction and refuses
existing destinations or `--no-verify`. It counts every oriented occurrence,
including repeated copies. Only reciprocal, universal adjacency is merged;
path ends, branches, orientation conflicts and deletion-only blocks prevent
unsafe merging. Closed components are conservatively retained. CIGARs and edit
strings are concatenated/reversed, never realigned. The result remains compatible
with the existing native version2 reader, independent audit and `--expand`.

**Physical blocks and storage parents are different.** Packing several physical
blocks into a parent retains explicit cuts, even at branches. This is interval
encoding only, not another homology merge. The gzip column certificate
`coalescing_map.tsv.gz` records every old block's old parent interval and its new
physical block, storage parent interval and orientation. `verify_coalescing.py`
checks a bijection over all columns, then checks every original mapped position's
old column membership. Combined with full sequence reconstruction, this proves
all encoded pair relations unchanged without enumerating every base pair.

Reproduce the complete real100 compaction and independent checks in a fresh dir:

```bash
python3 -B benchmark/233_block_graph/run_coalescing.py \
  --source benchmark/233_block_graph/real_record_20261127/original/graph \
  --dataset benchmark/233_block_graph/external_20261126/single100 \
  --before benchmark/233_block_graph/pangraph_real100_20261127/analysis_native_original \
  --binary build-block-recall/block-graph --threads 128 \
  --output /absolute/new/coalescing-run
```

The completed run is `coalesce_real100_20261127/measured/`. Timing includes graph
reading, topology checks, packing, rewriting and built-in reconstruction; Python
audits have separate timing. Report core graph gzip bytes separately from all
files, because the latter includes the optional column certificate.

The worst original-order real pair is ED1a (`g000016`) vs FORC_028 (`g000084`).
`real_pair_diagnose.py prepare` runs pinned
[MUMmer4.0.1](https://github.com/mummer4/mummer/releases/tag/v4.0.1)
`nucmer --maxmatch -l 20 -c 65 -t 8`, then `delta-filter -1 -i 90`.
`analyze` subtracts exact coordinate-pair sets, validates delta indel coordinates
and error counts against the original sequences, and measures independent WGA
support. `ambiguity` marks positions with multiple distinct WGA partners, not
necessarily wrong homology. `trace` reruns all100 in their original context with
only `--trace-contigs 16,84` added, and requires byte-identical decompressed
blocks/intervals. `real_pair_trace_analysis.py` follows exact residual aliases
and checks snapshot candidates, position hits, chains, attempts and alignment
acceptance. `finalize` archives sources and checks evidence totals.

Artifacts are in `real_pair_diagnose_20261127/`, including command lines,
original-sequence SHA256, MUMmer delta files, per-difference gzip TSVs,
`trace_diagnosis.json`, `wga_ambiguity.json` and `completion.json`. The named
trace IDs refer to **original record IDs**, not query IDs after local dedup.
Tracing all origins retains representative provenance, while expensive search
events are restricted to the selected records (at most32Mb total). Ordinary
`--trace-search` retains its2Mb guard. Tracing does not relax acceptance.

PanGraph is not truth. These are splitting-invariant correspondence differences,
not precision/recall; short difference runs are not necessarily short homologous
regions. The direct-stage partition is evidence for a particular query-to-parent
route, not a causal proof that a missing direct edge loses homology: other graph
members can connect it indirectly. Candidate overlap rejection is recorded
before acceptance, distinct from graph-commit loss. WGA ambiguity and one-to-one
filtering are reported separately, without calling either graph a gold standard.

## Build and run

### Offline query-bridge diagnosis (2026-11-27)

`real_bridge_diagnose.py` is a separate diagnostic, **not a graph repair mode**.
The earlier 63,728 count refers to original coordinate pairs, not candidates.
The experiment collects all658 snapshot-overlap rejected candidates of FORC_028
in the unchanged real100 trace, producing673 conflicts with **previously**
accepted overlapping mappings. It never treats a later acceptance as an earlier
blocker. Dense and sparse phases are tracked separately.

```bash
cmake --build build-block-recall --target block-graph-bridge-probe -j 8
python3 -B benchmark/233_block_graph/real_bridge_diagnose.py prepare \
  --diagnosis benchmark/233_block_graph/real_pair_diagnose_20261127 \
  --output /absolute/new/bridge-diagnostic
python3 -B benchmark/233_block_graph/real_bridge_diagnose.py verify \
  --output /absolute/new/bridge-diagnostic \
  --binary build-block-recall/block-graph-bridge-probe
python3 -B benchmark/233_block_graph/real_bridge_diagnose.py evaluate \
  --output /absolute/new/bridge-diagnostic \
  --native benchmark/233_block_graph/pangraph_real100_20261127/analysis_native_original
python3 -B benchmark/233_block_graph/real_bridge_diagnose.py audit \
  --output /absolute/new/bridge-diagnostic \
  --native benchmark/233_block_graph/pangraph_real100_20261127/analysis_native_original
python3 -B benchmark/233_block_graph/real_bridge_diagnose.py finalize \
  --output /absolute/new/bridge-diagnostic \
  --binary build-block-recall/block-graph-bridge-probe
ctest --test-dir build-block-recall \
  -R '^block-graph-real-bridge-arithmetic$' --output-on-failure
```

Preparation reads only native trace/CIGARs and actual DNA. The C++ helper validates
both source mappings against their DNA, projects their common aligned query
columns into representative intervals, and calls the **same** production
`measuredAlign` and `guardTerminal` routines. Frozen min128, identity0.95,
max-edits128, k19 and terminal64/0.8 are supplied explicitly. Gap-only columns do
not establish a projected pair; relative reverse orientation is preserved.
No PanGraph/MUMmer file is opened until the evaluation phase.

Evaluation adds **one directly verified representative edge at a time** to the
original member-coordinate mappings; no transitive closure or graph mutation is
performed. It reports globally deduplicated added relations, PanGraph-only
recovery, and independent MUMmer support, not biological precision/recall.
The unchecked projection potential is separately labeled and must not be used
as an accepted result. Relative representative orientation, partial overlap and
WGA multi-partner ambiguity are nonexclusive categories; ambiguity is not proof
of a wrong repeat copy.

The completed experiment is `real_bridge_diagnose_20261127/`: `verified.tsv`
contains per-conflict direct alignment outcomes; `evaluation.json` and
`conflict_evaluation.json` contain counts and evidence; `audit.json` independently
checks every projection and accepted coordinate lift by explicit per-base
arithmetic. `completion.json` stores provenance, unchanged baseline hashes and
source snapshots. These results do not claim a completed coordinated graph or
the cost of index construction, conflict handling and graph updates.

### Remaining real-pair differences and snapshot injection (2026-11-27)

`real_remaining_diagnose.py` subtracts the preceding **offline potential** bridge
recovery from PanGraph-only relations, stratifies the remaining exact coordinate
pairs, then probes their unique, long, high-identity subset. This subtraction
does not imply the baseline graph has incorporated any bridge.

```bash
cmake --build build-block-recall --target block-graph -j 8
python3 -B benchmark/233_block_graph/real_remaining_diagnose.py prepare \
  --diagnosis benchmark/233_block_graph/real_pair_diagnose_20261127 \
  --bridge benchmark/233_block_graph/real_bridge_diagnose_20261127 \
  --native benchmark/233_block_graph/pangraph_real100_20261127/analysis_native_original \
  --output /absolute/new/remaining-diagnostic
python3 -B benchmark/233_block_graph/real_remaining_diagnose.py run \
  --output /absolute/new/remaining-diagnostic \
  --source benchmark/233_block_graph/real_record_20261127/original/graph \
  --binary build-block-recall/block-graph
python3 -B benchmark/233_block_graph/real_remaining_diagnose.py evaluate \
  --output /absolute/new/remaining-diagnostic
python3 -B benchmark/233_block_graph/real_remaining_diagnose.py audit \
  --output /absolute/new/remaining-diagnostic
python3 -B benchmark/233_block_graph/real_remaining_diagnose.py finalize \
  --output /absolute/new/remaining-diagnostic \
  --source benchmark/233_block_graph/real_record_20261127/original/graph \
  --binary build-block-recall/block-graph
```

The diagnostic-only `--snapshot-probe requests.tsv` hook runs on the **actual
historical immutable index**, including member-variant seeds, posting caps,
Sketch ranking and dense rescue. Each unmodified shadow query must exactly equal
the real query's selected matches. Forced candidates are added to sparse and
gap-rescue shortlists without changing production matches. Direct intervals use
full supporting MUMmer alignment context, projected through the existing ED1a
member mapping and clipped at actual query-tile/representative boundaries; they
are not just the short difference runs. All existing acceptance rules remain.

Directly aligned intervals are tested by **appending after baseline selections**.
They are not given an invented chain score/rank. Accepted shadow matches exercise
the production `splitOccurrence` routine on copied cut vectors; canonical
coordinate equality and DNA reconstruction are checked. This does not construct
an injected final graph, modify historical representatives, or apply cross-case
transitive merging. Baseline decompressed graph payloads must remain identical.

MUMmer length/identity/uniqueness strata are evidence, not causal truth labels.
The exclusive partition uses any long supporting alignment that satisfies
`1 - errors/max(reference_span, query_span) >= 0.95`; original MUMmer column
identity is retained separately. Exact-position multiplicity uses all unfiltered
NUCmer partners on both sides. Boundary, reverse orientation and long-gap flags
overlap; reverse orientation alone is not an inversion call. A full WGA alignment
exceeding128 edits does not prove a local query exceeds its budget.

Results are in `real_remaining_diagnose_20261127/`: `stratification.json`,
`cases.json`, `injection.json`, `injection_cases.json`, `audit.json`,
`shadow_graph/snapshot_probe*.tsv` and `completion.json`. No stress data or new
production matching policy is introduced.

### Ordinary construction

```bash
cmake -S . -B build-block -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_CONTAINMENT_SCC=OFF -DBUILD_INDEXED_MODES=OFF -DBUILD_TESTING=ON
cmake --build build-block --target block-graph block-graph-test \
  block-graph-tiling-test block-graph-probe block-graph-bridge-probe \
  block-graph-interval-probe block-graph-order-distances -j 8
ctest --test-dir build-block -R block-graph --output-on-failure

build-block/block-graph -i 233.list -o /path/to/new-output \
  --limit 10000 --batch 32 -t 16
```

Input list paths are resolved relative to the working directory, then the list
directory. FASTA and gzip FASTA are accepted. Since 2026-11-27 the default is
`--input-unit record`: **each FASTA record is one independent input unit** and
`--batch 32` means 32 sequences, even when they share a file. File packaging does
not change batching; contigs are never concatenated. `--input-unit file` retains
the historical assembly-batch behavior for reproduction. `--limit` still limits
list entries/files, not records. Both modes retain separate contig IDs,
and lowercase DNA is normalized to uppercase. IUPAC ambiguity runs are separated
and preserved as private intervals: they neither generate anchors nor become
shared blocks merely because their unknown symbols match. Missing or invalid
inputs fail explicitly.
Outputs must be a **new directory**. Existing outputs are never overwritten.
The command processes batches incrementally within a run; loading a completed
graph for a later append run is not implemented.

`sequence_sources.tsv` maps every contig/unit to its source file and zero-based
record ordinal; `input_files.tsv` lists the source files. Duplicate record names
remain distinct by numeric IDs. `format.tsv` declares the unit, and metrics
separate `input_files`, `input_units`, `contigs` and `input_unit_records`.
The legacy `genome` column / `genomes` metric now means **input unit**, not a
biological genome count in record mode. An assembly with 100 contigs supplies
100 units, not 100 biological organisms. Expansion preserves the source mapping.

## Current real-record KSSD ordering experiment

The current application experiment uses real E. coli sequences from `233.list`;
it does **not** run the older simulated stress fixtures below. For order-only
ablation, graph matching stays BinDash64 / verified batch matching / rescue8 /
terminal64 at identity0.8. KSSD sketches each **whole FASTA record**, with k20,
half-subcontext6 and independently tested `drlevel=2` (1/256) and `3` (1/4096).
It is not a switch of the local tile/representative candidate Sketch.

```bash
cmake --build build-block-recall --target block-graph block-graph-kssd-order-distances -j 8
python3 -B benchmark/233_block_graph/real_record_ablation.py \
  --dataset benchmark/233_block_graph/external_20261126/single100 \
  --output /path/to/new-real-record-experiment \
  --binary build-block-recall/block-graph \
  --distance-binary build-block-recall/block-graph-kssd-order-distances \
  --threads 128 --batch 32
```

The arms are original order, dr2/dr3 MST-center DFS, and dr2/dr3 medoid-root
nearest-neighbor traversal. Equal distances use original record IDs as tie-breaks.
The nearest-neighbor traversal is not RabbitTClust's greedy clustering algorithm.
The KSSD helper reuses immutable inverted postings plus per-worker epoch/count/
touched arrays; `--verify` checks against independent library intersections.
The complete matrix is intentionally limited to 512 records and 3 Gbp; do not
use this bounded order control as a tens-of-thousands scalable MST claim.

Runs are sequential. The driver records preparation, guide computation, build,
peak RSS, representative/block counts, gzip size, and independent **full** input
reconstruction. It first checks split-file/multi-record-file equivalence on three
real chromosomes and validates dr2/dr3 intersections and thread determinism.
The existing single100 set contains 100 real single-record assemblies, not 100
independently certified complete chromosomes. There is no homology-coordinate
truth here: reconstruction, fewer blocks, or smaller output do not prove higher
Precision/Recall. Original merged-dataset conversion and the independent audit
are reported separately from ordering + input reordering + graph construction.

### Same-data PanGraph comparison on real records

`pangraph_real100_20261127` uses the exact same `single100/input.fa` and PanGraph
1.4.0 GNU binary, default minimap2/asm10 alignment and neighbor-joining guide,
linear records, 128 jobs, and `--verify`. The previous 900-second terminated run
is not a completed baseline. The new run has a 7200-second guard and 96-GiB guard;
the native runs used a 32-GiB guard. These are protective ceilings, not memory
reservations, and a guard hit must be reported rather than called a completion.

```bash
python3 -B benchmark/233_block_graph/external_benchmark.py run \
  --tool pangraph --binary benchmark/233_block_graph/external_20261126/tools/pangraph-gnu \
  --dataset benchmark/233_block_graph/external_20261126/single100 \
  --output /path/to/new-pangraph-run --threads 128 --timeout 7200 --memory-gib 96
```

`real_graph_compare.py` extracts original-coordinate mappings from native CIGARs
and PanGraph JSON edits. PanGraph reconstruction is independently checked against
all input lengths and SHA256 hashes; native reconstruction also has the separate
full `audit.py` check. The adapter reports block length median/N50, shared/private
blocks, and path visit counts. Native interval paths are analyzed without
materializing the expanded occurrence TSVs; counts are checked against the
builder's expanded-path occurrence count. Neither small blocks nor few blocks
are an accuracy metric.

The `pairs` command preselects 100 real-record pairs (seed20261127), covering all
100 inputs, before the PanGraph result is available. `compare` evaluates exact
encoded base-coordinate pair intersections on those pairs, using interval runs
and including reverse mappings and repeat multiplicities. Splitting blocks or
renaming block IDs does not change the measure. It is **cross-tool agreement**,
not ground-truth Precision/Recall; it is not all 4,950 genome pairs. Consensus
insertions are reconstructed but not implicitly aligned across members in either
tool. This limitation must accompany the result.

`real_graph_all_pairs.py` supplements that fixed sample with **all 4,950 distinct
record pairs**, without changing the coordinate decoder. It holds one pair's
relations at a time, reuses the PanGraph relation across native configurations,
and reports both pooled counts and per-pair min/median/max. This offline analysis
runs after the timed build. The sample remains an independent consistency check:
its 100 per-pair rows must exactly match the exhaustive pass for each configuration.

```bash
python3 -B benchmark/233_block_graph/real_graph_compare.py extract \
  --tool pangraph --graph /path/to/completed/graph.json.gz \
  --dataset benchmark/233_block_graph/external_20261126/single100 \
  --output /path/to/new-pangraph-analysis
# Repeat extract --tool native for each native graph; then:
python3 -B benchmark/233_block_graph/real_graph_compare.py compare \
  --reference /path/to/new-pangraph-analysis --candidates /path/to/native-analysis \
  --pairs /path/to/predeclared-pairs.json --output /path/to/new-agreement
```

`pangraph_real_report.py` collects completed runs into `comparison.json/tsv`.
It separates build time from the native complete guide+reorder+build workflow,
reports actual CPU use as well as configured threads, and refuses to compute
completed comparisons from timeouts. Input conversion and independent audits are
outside both construction timings. Gzip sizes describe different lossless graph
representations, not equivalent output formats or equal homology quality.

For exhaustive results, run `real_graph_all_pairs.py --reference PAN_ANALYSIS
--candidates NATIVE_ANALYSIS ... --output RUN/coordinate_agreement_all`, then
pass `--agreement-directory coordinate_agreement_all --report-stem comparison_all`
to `pangraph_real_report.py`. This keeps the initial sampled report intact and
labels the larger denominator explicitly; neither report is truth accuracy.

`test_real_graph_compare.py` only tests coordinate arithmetic (six tiny checks,
registered as `block-graph-real-coordinate`), not simulated-genome stress data.

For large graphs, opt into lossless compact paths:

```bash
env OMP_PROC_BIND=spread OMP_PLACES=cores OMP_WAIT_POLICY=PASSIVE \
nice -n 10 build-block/block-graph -i 233.list -o /path/to/new-compact \
  --limit 10000 --batch 32 -t 128 --compact-paths

# Only when a consumer needs explicit occurrence and adjacency TSVs:
build-block/block-graph --expand /path/to/new-compact \
  -o /path/to/new-expanded -t 128
```

This does not change matching, block boundaries, CIGARs or contig paths. It avoids
materializing all the repeated small path steps. Expansion needs only the native
graph files, not the original FASTAs, and reproduces the same decompressed output
streams as default construction. Its additional time and disk cost are deferred,
not eliminated. Existing readers expecting occurrence/edge TSVs must use the
expanded form. Default output remains expanded for compatibility.

## Optional dense-anchor rescue (experimental)

`--rescue-anchor-scale 8` retries only uncovered, unambiguous query intervals of
at least `--min-match` bases, after the ordinary search. It requires a Sketch
backend, `--batch-matching local` or `verified`, and a scale smaller than the
primary anchor scale (64 by default). Example:

```bash
env OMP_PROC_BIND=spread OMP_PLACES=cores OMP_WAIT_POLICY=PASSIVE \
nice -n 10 build-block/block-graph -i 233.list -o /path/to/new-rescue \
  --limit 1000 --batch 32 -t 128 --compact-paths \
  --sketch bindash --sketch-bins 64 --batch-matching verified \
  --rescue-anchor-scale 8
```

This does not replace Sketch with dense hashing: each gap first obtains the
usual actual BinDash/KSSD shortlist. Sorted dense seed vectors are cached per
representative, and only shortlisted targets' matching seeds enter a temporary
query-local positional index. The same chain support, candidate limit, minimum
length, edit budget and direct-verification rules then apply. Both snapshot and
batch-local searches use this path. Already accepted query mappings are retained.
An empty Sketch shortlist is not expanded exhaustively by rescue.

Metrics include `rescue_queries`, `rescue_targets`, `rescue_aligned_bases` and
`rescue_cache_bytes`. Aligned bases count work before commit, not final true
homology or distinct input-base coverage. Cache bytes describe the persistent
cache, not peak RSS or all batch-local temporary storage. Index construction and
release are included in full runtime. Default rescue scale is **0 (disabled)**:
the independent seed 8129 improved recall but failed the 99.9% precision target.
See the dated results for all five seeds, including this failure.

## Historical independent assembly-order ablation (not the current workload)

The graph's local candidate Sketch and the assembly-order Sketch are separate
choices. The frozen quality experiment uses **BinDash 64 bins, k=20**, verified
batch matching, rescue scale 8 and terminal window 64 / identity 0.8. No graph
default or matching logic is changed by the order experiment.

`order_ablation.py` reuses the eight original-order batch=1/32 results and runs
MST plus five predeclared random permutations (11, 29, 47, 83, 131), each at both
batch sizes. All input sequences remain unchanged and truth is permuted only
for evaluation. MST construction never receives truth. The complete matrix
contains 112 cases, including 16 reused baselines.

```bash
cmake --build build-block-recall --target block-graph-order-distances -j 4
nice -n 10 python3 -B benchmark/233_block_graph/order_ablation.py run \
  --binary build-block-recall/block-graph-terminal-v1-20261126 \
  --distance-binary build-block-recall/block-graph-order-distances \
  --baseline-root benchmark/233_block_graph/rescue_error_20261126 \
  --output /path/to/new-order-matrix
python3 -B benchmark/233_block_graph/order_report.py /path/to/new-order-matrix
```

The native helper uses actual RabbitSketch BinDash, one sketch per assembly,
separate updates per contig, and explicit `1-jaccard()` distances. It does not
use `distance()`, whose implementation is Mash-log despite the historical
header comment. Deterministic complete-graph Kruskal is rooted at the unweighted
tree center (lowest original ID on ties); DFS visits children by edge weight
then original ID. This is **not** an optimized linear ordering or a phylogeny.
Equal distances are resolved deterministically, not using the quality results.

The helper is intentionally limited to 512 assemblies and materializes an
O(N²) matrix. These 48-sample tests do not benchmark the scalable KSSD/MinHash
inverted-index MST already available in `src/MST.cpp`. KSSD ordering can later
be tested while keeping BinDash graph candidates frozen; neither KSSD nor
similarity-guided processing requires MST specifically.

`summary.tsv` preserves raw runs; `full_summary.tsv` additionally charges the
entire ordering CLI (startup and serialization included) to graph time.
Algorithm-only ordering time, stage RSS, representatives, blocks, gzip payload
size and terminal-check work counts remain separate. Truth-remapping and
evaluator dataset preparation are excluded. Timings on these subsecond shared-
machine fixtures are descriptive, not scalability or speedup evidence. Five
random orders give a useful reference range, not statistical significance.

## Offline truth-assisted diagnosis

```bash
cmake --build build-block --target block-graph-probe -j 8
python -B benchmark/233_block_graph/truth_probe.py \
  --binary build-block/block-graph-probe --dataset /path/to/small-truth-dataset \
  --graph /path/to/expanded-traced-graph --output /path/to/new-audit
```

Use a graph built with `--trace-search`, expanded paths, and the normal diagnostic
configuration (BinDash 64, primary anchor scale 64, verified matching, 128 edit
cap). The standalone probe's fixed defaults must match the configuration being
diagnosed; it does not infer arbitrary options from the graph. Input is limited
to 2 Mb and one contig per assembly. The audit enumerates missing cross-assembly
ancestral-coordinate pairs and tests forced candidate inclusion, isolated target
search, a lifted global chain-attempt cap, denser anchors, truth interval
alignment, and the closest passing nonrepresentative member. It also checks
pre/post-split coordinates and traces actual candidate/committed correspondences.

The replay uses a **prefix of final canonical representatives**, excluding self
and future samples, not an exact historical snapshot or its member-derived seed
index. Recoverable counts are overlapping counterfactual evidence, not achieved
graph recall or a causal decomposition. The mutually exclusive earliest-recovery
labels depend on intervention order. Truth is never supplied to normal graph
construction. Output files include per-case coordinates, responses, quality,
summary, and binary/script/truth hashes. Existing output directories are refused.

## Local terminal-quality check

`--terminal-window 64 --terminal-identity 0.8` is now enabled by default and is
shared by sparse search, dense rescue and projected direct alignment. It requires
`local` or `verified` batch matching. Explicit window **0** disables the guard.
It is not a higher whole-interval similarity threshold.

After the usual alignment succeeds, inspect its first and last 64 alignment
columns. Substitution, insertion and deletion columns each count as one error.
If a flank fails 80% local identity, move that boundary inward to a >=k-bp exact
run whose terminal window passes. Re-align the retained core with the original
minimum length, identity and edit cap, and verify its terminal windows again.
Unretained sequence remains in the ordinary residual/private-path workflow, so
no input bases are discarded. If no acceptable core survives, reject the match.
This guards poor flanks, **not arbitrary internal low-quality segments**, and can
also trim genuinely divergent homologous ends; quality must still be evaluated.

```bash
env OMP_PROC_BIND=spread OMP_PLACES=cores OMP_WAIT_POLICY=PASSIVE \
nice -n 10 build-block/block-graph -i 233.list -o /path/to/new-terminal-check \
  --limit 1000 --batch 32 -t 128 --compact-paths \
  --sketch bindash --sketch-bins 64 --batch-matching verified \
  --rescue-anchor-scale 8 --terminal-window 64 --terminal-identity 0.8
```

`terminal_checked`, `terminal_trimmed`, `terminal_rejected`,
`terminal_removed_query_bases` and the sparse/rescue/projection-specific counters describe
actual attempts, not distinct genomic bases or true homology. The new check is
implemented in `src/block_graph_terminal.h` and reuses the ordinary alignment
engine. No MST ordering, consensus update or allele index is added.

## Auditing added errors from actual traces

Build both the sparse baseline and rescue graph with expanded paths and
`--trace-search` on the same <=2 Mb, one-contig-per-assembly truth fixture, then:

```bash
python -B benchmark/233_block_graph/rescue_error_audit.py \
  --dataset /path/to/truth-dataset --baseline /path/to/traced-baseline \
  --graph /path/to/traced-rescue --output /path/to/new-error-audit
```

The audit compares sets of **original-coordinate pairs**, not block IDs or just
the net change in error count. It also compares each endpoint's canonical
representative position expressed in original input coordinates, to distinguish
new wrong mappings from expansion of already wrong shared groups. It records
length, edit distance, aligned sparse/dense k-mers, anchor span, query/target and
visible-library frequencies, competing chains, structural/repeat boundary labels,
and initial versus projected/committed rescue evidence. Library counts concern
visible canonical sequence occurrences, before posting truncation, not all
historical member-derived seeds. These truth annotations never enter construction.

Rich trace adds `support` and `rank` columns plus `rescue_attempt_*`,
`rescue_projected` and `rescue_committed` stages. Chain rank is ordered by span,
then support; the reported span gap is **not** an alignment likelihood or mapping
quality. The audit's simple filtering-rule tables are offline discrimination
checks, not reconstructed-graph P/R predictions. It does not test reciprocal
search or neighborhood disambiguation. One wrong direct edge may affect many
cross-sample pairs, so direct-edge and final-graph error counts are kept separate.

## Actual BinDash / KSSD candidate backends

`--sketch none --rescue-anchor-scale 0` selects the positional-only control.
The default `--sketch bindash` and optional
`--sketch kssd` call the repository's **actual RabbitSketch implementations** on
local representative/residual sequences. Both construct a separate, sharded
inverted index and gate approximate positional candidates with its shortlist.
They are not aliases for the existing k-mer hash sampler. Exact string dedup
still bypasses approximate screening; positional anchors, alignment acceptance,
batch commit rules and reconstruction checks remain unchanged.

```bash
# Local defaults: 64 bins x 16 bits = 128 bytes packed signature, k=20, seed=42.
build-block/block-graph -i 233.list -o /path/to/new-bindash \
  --limit 1000 --batch 32 -t 128 --compact-paths --sketch bindash

# Local defaults: k=20, half-subcontext=4, reduction=1 (admission 1/16).
build-block/block-graph -i 233.list -o /path/to/new-kssd \
  --limit 1000 --batch 32 -t 128 --compact-paths --sketch kssd
```

BinDash index keys contain the **bin number and 16-bit value**, including
densification; equality is candidate evidence, never a positional match.
KSSD keys are the native reduced tuples. BinDash ranks by bin agreement and
KSSD by sampled-set Jaccard. Queries retain up to `--sketch-candidates 16`
blocks (0 retains all shared-feature candidates), with deterministic ID ties.
The per-feature posting cap is `--sketch-postings 256` (0 is exhaustive).
Counter accumulation uses query-sized epoch/touched storage, not a
representatives-by-workers dense array.

The two backends share `--sketch-k 20`, independently of position-anchor
`-k 19`; KSSD requires an even sketch k. BinDash supports
`--sketch-bins 64..4096` in multiples of 64, default **64**. Explicit 4096 bins
provide 8 KiB packed signatures. These figures exclude the working object,
expanded 64-bit candidate keys and inverted-index postings. Historical benchmark
runners preserve their explicit configurations; their defaults are not the CLI's
new quality profile.
The genome-clustering CLI's 1024-bin default is unchanged.
KSSD supports `--kssd-drlevel 0..3`
and `--kssd-subk 3..6`, with `drlevel+3 <= subk <= sketch-k/2`.
Different half-subcontexts use different shuffle tables; sparse settings are
not claimed to be nested when subcontext changes. One immutable parameter
table is shared by all KSSD workers. Its fingerprint is recorded in `sketch.tsv`.

Empty sketches have no shared candidate. There is **no automatic fallback**;
`--sketch-empty-fallback` explicitly enables a positional-only search for an
empty shortlist and counts those calls. A nonempty but incomplete shortlist
does not trigger it. Genome-scale 1/4096 KSSD sampling can leave short local
intervals empty. Thresholds and caps can also lose matches. Only representative
Sketches are indexed globally in this first implementation, **not member-variant
Sketches**; retaining member-variant positional anchors alone does not guarantee
that those candidates survive Sketch screening. These are quality limitations,
not proven exact filters.

`metrics.tsv` records backend ID (0 none, 1 BinDash, 2 KSSD), setup/index time,
feature postings and capped entries, query features, posting visits, candidate
groups, selected candidates, empty sketches/shortlists, fallbacks and rejected
positional hits. Sketch setup and maintenance are included in total construction
time. New candidates can change later representative choices, so do not infer
homology improvement from more matched bases or fewer blocks.

For paired coordinate-truth checks across seeds and batch sizes:

```bash
python benchmark/233_block_graph/sketch_matrix.py \
  --binary build-block/block-graph --output /path/to/new-sketch-matrix \
  --seeds 7137,61,193 --scale 5 --batches 1,2,4,8,32 --threads 128
```

The default matrix compares no Sketch, 4096-bin BinDash and 1/16 KSSD.
`--tune` adds 64/256/1024-bin BinDash and 1/256, 1/4096 KSSD settings.
The runner fixes the binary hash, preserves individual commands/results and
validates original sequences before scoring. The random seeds share one
structural-event template, not a diverse biological validation panel.

Use `--configs none,bindash64,bindash4096` for a focused, paired signature-size
comparison. A second synthetic template adds independent mutations in every
sample so exact tile reuse does not bypass nearly all candidate screening:

```bash
python benchmark/233_block_graph/sketch_stress.py \
  --output /path/to/new-stress --seed 9173 --count 48
python benchmark/233_block_graph/sketch_matrix.py \
  --binary build-block-recall/block-graph --output /path/to/new-stress-runs \
  --dataset /path/to/new-stress/dataset --batches 1,8,32 --threads 128 \
  --configs none,bindash64,bindash4096
```

Both templates use ancestral-family coordinates, not copy-resolved orthology,
and are not estimates of real population accuracy. `quality_strata.py` splits
coordinate-pair scores into within-first-cohort, within-later-cohort and
cross-cohort relations (`--first-count 32`). It scores graph columns, including
transitive correspondences, not direct alignment coverage. Its independent
small-pair oracle is `python -B benchmark/233_block_graph/test_sketch_diagnostics.py`.

## Algorithm and boundaries of the prototype

1. Split each input into content-defined **working tiles**, using sampled
   canonical k-mers, strand-aware boundaries and a maximum tile size. These are
   computational partitions, not asserted biological block boundaries.
2. All workers query the same immutable index. Exact sequence reuse is verified
   by string equality, including reverse complements. Approximate candidates use
   positional, strand-aware seed chains with bounded predecessor search, followed
   by a unit-edit-distance wavefront alignment. This is our bounded exact edit
   implementation, **not WFA2 or affine-gap alignment**. The edit optimum is exact
   within a selected interval/budget; candidate discovery and endpoints remain
   heuristic.
3. Preserve unmatched intervals. Deduplicate sufficiently long identical
   residuals with full sequence verification; build a temporary index over
   distinct residuals. The explicit `--batch-matching` mode selects:

   - `whole` (former default; ablation): whole-residual comparison, followed by root-only
     commit. Absorbed targets and partial sharing can remain undiscovered.
   - `local` (ablation): reuse the snapshot's positional chaining and local
     alignment search against earlier residuals. Commit partial intervals only
     through target pieces that directly created a representative.
   - `verified` (current default): also follow targets already mapped
     to a canonical representative. Intersect aligned CIGAR spans to propose
     coordinates, then **directly align the original query to that canonical
     representative**. Failed verification leaves the query interval private;
     transitive alignment alone is never accepted. A residual can map to several
     representatives, with all uncovered gaps retained separately.
   Candidate searches read an immutable batch-local index in parallel; commit
   is deterministic in residual first-appearance order. Nonoverlapping query
   intervals are required. Both candidates and cut endpoints remain heuristic.
4. Record occurrences against immutable representative coordinates, preserving
   strand, original coordinates and all substitution/insertion bases in CIGAR
   sidecars. Add only new representatives to the persistent positional index.
   Supplement substitution-variant anchors when their complete k-mer projects to
   contiguous representative coordinates. Variant k-mers crossing indels are not
   covered by this supplementary index.
5. Union requested cut points per touched representative. At finalization, split
   historical occurrences through their actual CIGARs and emit paths/adjacencies,
   or retain the equivalent interval encoding with `--compact-paths`.
   Insertions at an internal cut belong to the right slice; terminal insertions
   belong to the final slice. Deletion-only slices do not appear on a query path.
   Parallel export renders bounded chunks and compresses independent gzip
   members, which are emitted in deterministic order. Standard gzip readers
   transparently concatenate these members.

Both path output modes parallelize interval compression, block output and independent contig
checksums. The exporter bounds buffers by 32,768 intervals or 8 MiB of query
sequence (plus the final record); small CIGAR slices use inline storage. Compact
mode counts logical path steps by intersecting CIGAR runs with cut ranges rather
than allocating each slice. Input normalization/complement use validated IUPAC
lookup tables, and batch-local nested allocations are released in parallel.
After the last batch, the no-longer-needed anchor/exact indexes and query scratch
are released before export; their counters are preserved. Export reuses bounded
input-line buffers (retaining at most 1 KiB per slot), views CIGAR/edit fields
without copying, and parses each CIGAR only once for summary and slicing.

All residuals shorter than `--min-match` remain independent representatives;
short sequence equality alone is not accepted as homology evidence. A split of
an already aligned larger block can nevertheless produce shorter shared blocks.
Repeated occurrences remain distinct in paths, including tandem copies and
reverse-complemented copies. Shared sequence families do not imply resolved
one-to-one repeat-copy ancestry; repeat-context disambiguation remains limited.

Defaults: k=19, expected anchor spacing 64 bp, tile spacing 1,024 bp, maximum tile
4,096 bp, minimum accepted interval 128 bp, at least 3 anchors, at most 8 candidate
alignments per tile, and edit budget `min(128, floor(0.05*max(lengths)))`.
The identity parameter means `1 - unit_edit_distance / max(lengths)`; it is not
ANI. Chaining considers at most 64 predecessors and up to 4 disjoint query
chains per representative/orientation. `--max-postings 64` retains the first 64
distinct positional postings per seed; `0` disables this cap. These controls can
reduce recall and introduce order dependence. Singleton keys are retained.
Unmatched regions are preserved, not classified as absent or species-specific.

### Batch-local quality repair and ablations

Verified matching and 64-bin BinDash are now defaults. Historical batch repair
ablations predate consensus; use `--no-representative-consensus` to reproduce
their profile with current code. These diagnostics use 64 bins:

```bash
build-block-recall/block-graph -i 233.list -o /path/to/new-verified \
  --limit 1000 --batch 32 -t 128 --compact-paths \
  --sketch bindash --sketch-bins 64 --batch-matching verified

python -B benchmark/233_block_graph/sketch_matrix.py \
  --binary build-block-recall/block-graph --output /path/to/new-batch-ablation \
  --dataset /path/to/stress/dataset --batches 1,2,4,8,32 --threads 128 \
  --configs batchwhole,batchlocal,batchverified,batchverified256
```

`batchverified256` changes `--max-edits` to 256; this parameter also controls
the chain's gap-difference tolerance. It retains the 95% proportional identity
requirement. `--stress --seeds 9173,61,193` generates independent
48-sample stress fixtures instead of the simpler eight-sample structural
template. `--orders original,reverse,shuffle` rebuilds one-contig-per-assembly
truth fixtures in the requested input orders, permuting truth with the inputs;
the shuffle seed is fixed to 20261126. Reconstruction is checked independently
before coordinate-pair quality is scored.

On small inputs, `--diagnose-search` rechecks failed capped alignments with the
proportional budget **without accepting the diagnostic result**. It requires
at most 2 Mb of input, `--max-tile <=8192`, and `--identity >=0.9`.
`alignment_cap_confirmed_rejections` counts alignment attempts recovered by
this recheck, not unique truth pairs; zero does not exclude losses before
alignment. `alignment_failed_attempts` includes length-budget rejections, which
are also reported separately. `batch_projection_candidates/accepted/rejected`
count projected interval pieces (rejections include too-short projections).
`batch_nonroot_skipped` counts inherited pieces skipped by local-only/legacy
commit, not distinct missing biological relations.

These changes do **not** implement batch-end representative requery or member
allele retrieval. Snapshot visibility, greedy candidate selection, posting caps,
single representative bias and interval fragmentation still cause batch/order
sensitivity. The extra direct verification in deterministic commit is currently
serial; its time is included in `commit_seconds` and the full build time.

### Inverted-index engineering (MST/greedy adaptation)

The implementation reuses the repository's MST/greedy **epoch + touched
candidate** pattern, but accumulates only candidates active in a query-sized
sparse table. A dense `representatives × workers` counter array would be too
large for millions of blocks. Candidate support is checked before positional
sorting/chaining; whole-residual searches need only counts. Worker-local
chaining buffers persist across queries. The support threshold, candidate order,
alignment budget and posting cap are unchanged. Global genome-length pruning
and dropping singleton keys are **not** valid substitutes for local matching.

Posting lists keep one entry inline and larger lists contiguous, traversed in
the same newest-first order as the original linked representation. Index
updates use 256 independent hash shards, one writer per shard. Seed generation
is parallel, but requests within each shard preserve input order, including
new representative seeds before projected member seeds. Thus the first-posting
cap retains exactly the same entries. Shards use high hash bits because low
bits are biased by the anchor-sampling condition.

Byte-identical, same-orientation query tiles share one search within an
immutable snapshot. Hash matches are checked with full sequence equality;
grouping is sharded and the first occurrence remains the group root. Reuse does
not cross snapshots or apply to the evolving within-batch residual index.
Identical projected variant-seed vectors can also share one index update after
all mappings have been committed; differing private residual IDs prevent reuse.

For small-input diagnostics, `--trace-search` (at most 2 Mb) writes
`trace_batches.tsv` (assembly membership ranges and snapshot representative
counts), `trace_origins.tsv` (query/local/global representative coordinates on
the original Contigs), and `trace_search.tsv` (hit groups, chains, attempted
candidates, successful alignments, exact deduplication, and accepted batch
proposals). Tracing does not change graph construction. Candidate and chain
events are **potential evidence**, not proof of homology; direct-pair absence
must not be treated as a missing transitive relation. The existing interval
stream retains accepted representative-coordinate mappings before final cuts.

For controlled ablations, `--reference-search` restores the sort-all candidate
backend and `--no-query-reuse` disables identical-query/projection sharing. Both
retain the current sharded posting storage. Historical pre-index binaries and
their provenance are needed to measure the entire optimization stack.

`posting_visits`, `alignment_calls`, `index_dedup_entry_checks` and
`sorted_anchor_hits` count actual work, not hypothetical unshared work.
`snapshot_matched_bases`, `exact_tile_bases` and `batch_shared_bases` retain
coverage semantics for every member. `omitted_postings` retains the number of
logical rejected insertion requests, including suppressed identical replays.
`reused_snapshot_queries` and `reused_variant_seed_records` quantify reuse;
`query_group_seconds`, `query_execute_seconds`, and `query_scatter_seconds` are
included in `query_seconds`. New representatives, index staging, projection
coalescing and index updates remain included in `index_seconds`. Reduced work
counters alone do not establish an end-to-end performance gain.
`index_release_seconds` separately records post-build index/scratch release;
it remains included in total time. `search_scratch_capacity_bytes` records the
combined worker capacity before that release, not a zeroed post-release value.

## Native output format

All coordinates are zero-based, half-open. Block reference coordinates always
refer to the stored forward sequence. A minus occurrence is decoded against that
sequence, then reverse-complemented to restore the input orientation.

| File | Meaning |
| --- | --- |
| `manifest.tsv` | Genome ID and absolute source path |
| `contigs.tsv` | Unique contig ID, genome, original name, length, FNV-1a checksum |
| `blocks.fa.gz` | Final representative block sequences and their parent intervals |
| `occurrences.tsv.gz` | Expanded mode only: ordered path steps, with occurrence, contig, start, end, block, strand, CIGAR, edits |
| `edges.tsv.gz` | Expanded mode only: every observed adjacency with occurrence and oriented block IDs; deliberately not aggregated |
| `intervals.tsv.gz` | Lossless paths in immutable parent coordinates; present in both modes |
| `format.tsv` | Version 2 and `path_encoding=intervals` or `expanded`; older output has no format file |
| `batches.tsv` | Per-batch input, representative growth, work counts, timings and peak RSS |
| `metrics.tsv` | Completed-run totals, settings, end-to-end time and verification status |

CIGAR `=` consumes reference/query, `X` consumes both and one stored edit base,
`I` consumes query and one edit base, `D` consumes reference only. The edits field
concatenates all X/I bases in CIGAR order; `.` means none. `blocks.fa.gz` alone
cannot reconstruct variant members; the occurrence sidecar is essential. This
is a native block graph, **not a GFA export**. Contigs are treated as linear;
circular closure is not inferred. Blocks are not guaranteed maximal.

`intervals.tsv.gz` has **no header**. Its nine fields are `contig`, `start`, `end`,
`parent`, `ref_start`, `ref_end`, `strand`, `cigar`, `edits`. Rows are in contig/path
order. Each block FASTA header is `>bID parent=ID range=start:end`; concatenating a
parent's ordered blocks recovers its reference and cut coordinates. These fields
fully specify the expanded paths and all adjacencies, including indels/reversals.
`metrics.tsv:occurrences` always counts **logical expanded** occurrences;
`materialized_occurrences=0` and `compact_paths=1` identify compact output. Do not
interpret its smaller number of physical records as fewer homologous relations.
The `--expand` output also retains `source_metrics.tsv` and records
`expansion_only=1`; its wall time is not a construction measurement.

Verification is enabled by default. Every committed occurrence is decoded and
compared byte-for-byte to the normalized input interval. Final paths are decoded
again, checked for gap-free coverage, and compared with each original contig's
length and FNV-1a checksum. Checksums are integrity diagnostics, not homology
evidence. `--no-verify` is available for explicit ablation only.

## 233 species ground truth and performance selection

```bash
python3 benchmark/233_block_graph/prepare.py \
  --list 233.list --truth /home/bigssd/zt/233_species_groundtruth \
  --output benchmark/233_block_graph/data_20261126

OMP_PROC_BIND=spread OMP_PLACES=cores OMP_WAIT_POLICY=PASSIVE \
python3 benchmark/233_block_graph/run.py \
  --input benchmark/233_block_graph/data_20261126/same_species10000.list \
  --output benchmark/233_block_graph/full_threads_final_20261126 \
  --cases 128:128:32,10000:128:32
```

The ground truth maps assembly accessions to species taxids, not homologous base
coordinates. It matches 194,730 of 195,631 entries in this checkout's `233.list`;
901 missing labels are recorded in `selection.json`. The largest labeled species
is *Escherichia coli* (taxid 562), with 16,703 inputs. The selected 10,000 preserve
their order in `233.list`. Taxonomy selects the evaluation set and is **not read
by the graph constructor**. `first10000.list` also records the original mixed
prefix for separate workload checks. These datasets should not be conflated.

The runner records executable/source/list hashes, exact commands, GNU time
output, phase counters and settings. It checks the completed genome count,
threads, batch, path mode and enabled verification against the requested case
before writing `*.completed.json`. Cases run sequentially on shared hardware;
single trials do not establish statistically stable parallel speedup. Final
export and verification are included in total time. Initial development runs
under `runs/` have earlier algorithms and are not controlled ablations.
`performance_20261126` contains the earlier 1/16-thread and 1,000-genome runs;
its queue was stopped after 1,000 genomes to switch to parallel export and the
user-requested 128 threads. The intermediate `full_threads_20261126` 10,000-genome
attempt was stopped before completion when the ambiguity-sharing issue was
identified; it is not a validated result. The final 10,000-genome result belongs
to `full_threads_final_20261126`, after the ambiguity fix and parallel compression.
Versions must be distinguished when comparing timings. Each full-thread case
records its own executable and source hashes.
During the final 10,000-genome run, all of its 128 worker threads were changed
to nice 10 after the user reported competing tasks. The user subsequently also
requested attention to performance: targeted export optimizations and sequential
equivalence/timing checks are recorded separately. Elapsed times remain
shared-machine observations, not statistical speedup or scalability results.

For an independent exported-graph check against original FASTA:

```bash
python3 benchmark/233_block_graph/audit.py \
  benchmark/233_block_graph/full_threads_final_20261126/n10000_t128_b32 --genomes 8
```

Unit tests compare 4,100 sequence pairs with an independent quadratic edit-distance
oracle, including longer repetitive intervals. Integration tests decode exported graphs independently, test indels,
shared insertions, tandem copies, inversions, partial reverse matches, IUPAC,
duplicate names, gzip, thread determinism, differing batch sizes and reversed/
shuffled input orders. They compare compact/default/materialized outputs, cross
the export buffer boundary, reject truncated gzip, and check 400 randomized
CIGAR/cut/strand expansions against a separate per-base Python slicing oracle.
Candidate retrieval is differentially checked against `--reference-search` and
query reuse against `--no-query-reuse`. Posting caps 1/2/8/64 and different
minimum supports are tested across parallel and single-worker construction;
all four decompressed graph streams and logical posting counters must agree.
Unit tests also exercise sparse-epoch overflow/rehashing and inline/heap posting
list moves through flat-map rehashes.
Their coordinate truth measures alignment-column pair precision, recall, F1 and
a shared-base coverage diagnostic; it does not require recovering an entire
truth block as one node. In the current
fixture, pair recall ranges from 68.64% to 95.94% as the batch size changes;
at batch 3, changing input order changes recall from 78.96% to 85.61%/93.77%.
This sensitivity is a known algorithmic limitation, not hidden by reconstruction
success. These small synthetic measurements are not a substitute
for a broader real-genome homology benchmark or a PanGraph comparison.

Counter interpretation: `alignment_input_bases` sums both sequences of every
attempt, including failed candidates; it is not the number of unique bases
aligned. `omitted_postings` counts capped insertion attempts in the persistent
index, not distinct discarded keys and not temporary-index omissions.
`snapshot_matched_bases` includes residual exact reuse of old representatives;
some of these bases can also appear in `batch_shared_bases`, so these two counters
must not be added to claim a disjoint coverage partition.

## External baselines

`external_benchmark.py` prepares identical input sets and runs one tool per
invocation. It distinguishes assembly count from FASTA-record/path count,
preserves every contig, uses unique `sample#1#contig` names, and records the
original header, length and sequence SHA256. Never concatenate contigs or silently
drop short sequences. A `--single-contig-metadata` subset is explicitly labelled
single-record, not certified complete chromosomes, and is separate from the
fixed-prefix scaling experiment.

```sh
python -B benchmark/233_block_graph/external_benchmark.py prepare \
  --input benchmark/233_block_graph/data_20261126/same_species10000.list \
  --count 100 --output /absolute/new/data100
nice -n 10 python -B benchmark/233_block_graph/external_benchmark.py run \
  --tool pangraph --binary /absolute/pinned/pangraph \
  --dataset /absolute/new/data100 --output /absolute/new/pangraph100 \
  --threads 128 --timeout 900 --memory-gib 96
```

Use `--tool native --binary build-block/block-graph` for the current compact
native graph (or `--full-paths` for expanded TSV output). Use
`--tool pggb --binary /absolute/isolated/environment/bin/pggb --sparse auto` for
PGGB's own mapping-sparsification heuristic. PGGB retains normalization, but
disables optional visualization/VCF reporting; `-n` is the assembly/haplotype
count, not the number of contigs. Identity is set to 95%; other real-data mapping
and smoothing settings remain the installed tool defaults. PanGraph uses linear
paths, its default aligner/tree/thresholds, and `--verify`.

Input conversion and PGGB FASTA indexing are measured separately and added to
the tools that require them. GNU time captures construction including output;
runner wall time and a sampled process-tree RSS sum are also recorded. GNU time
maximum child RSS and sampled concurrent RSS are different measurements.
Installation, hashing/provenance, and independent homology-quality audits are
outside build time. Native and PanGraph perform reconstruction verification
during construction. PGGB's added `external_reconstruct.py` streams all GFA paths
through ODGI and checks their original sequence digests; its separately measured
verification time is added to the verified total. It is not a homology test.
Native export timing comes from its own counters; external-tool export is
included in total runtime but is not artificially estimated separately.
Graph bytes and the entire working-directory bytes are both recorded because
PGGB retains additional indexes/intermediates. Native interval graphs, compressed
PanGraph JSON and PGGB GFA are **not identical output representations**.

Every run has a new directory, command, binary hash, tool version, dataset hash,
thread environment, limits, stdout/stderr, and success/failure/timeout status.
Conda package records are captured for isolated PGGB environments. The supervisor
only stops its own new process group. A timeout/memory limit never becomes a
completed build or an inferred speedup. Run cases sequentially on shared hardware.
Native uses OpenMP spread/core placement; external hybrid-thread tools use
`OMP_PROC_BIND=false` with `OMP_PLACES`, `GOMP_CPU_AFFINITY` and `KMP_AFFINITY`
unset. Loading libgomp with binding enabled pins its initial thread, and later
ordinary C++ worker threads can inherit that single-CPU mask. The exploratory
bound PGGB runs are retained but automatically excluded from performance claims.

For quality, generate the deterministic substitution/indel/inversion/repeat
fixture with `external_benchmark.py synthetic --output /absolute/new/quality`.
Its default eight sequences are exactly the biological portion of the native
integration fixture. `--edge-cases` separately includes 15 bp IUPAC and 4 bp
records for compatibility testing. Native `--synthetic-parameters` reproduces
the existing fine-grained integration-test parameters; also run **without** this
flag to measure the actual performance configuration's quality.
`synthetic --scale 20` lengthens ancestral blocks and structural coordinates
twentyfold (keeping the novel insertion at 3 bp) to avoid drawing conclusions
only from records shorter than external mapping defaults. The seed and scale
are saved with the dataset. The base-resolution evaluator has an explicit input-
size limit and counts cross-assembly pairs from sparse per-column multiplicities
without enumerating pairs. The same counts within ancestral-coordinate groups
give exact true positives; duplicate input-column assignments are rejected.
Two hundred randomized small cases agree with explicit pair-set enumeration,
and a 20.25-million-pair repeat case does not materialize those pairs.

`external_quality.py` independently reconstructs native expanded paths, PanGraph
JSON edits, or PGGB GFA paths, then scores unique cross-assembly original-base
pairs against ancestral-family coordinates. This does not depend on block IDs
or segmentation. Repeated copies share family ancestry: it is **not a
copy-resolved orthology or copy-mismerge benchmark**. Family-specific recall
exposes failures in novel shared X sequence instead of averaging them into core
sequence. The strict MAF adapter verifies source intervals, sequence, column
width and whole-input coverage; it refuses malformed exports rather than
repairing them using ground truth. With `--maf`, PGGB scoring uses these verified
alignment columns. Without MAF, PGGB scoring concerns only identical shared GFA
node bases and must not be equated with full homology recall across allele
branches. Native/PanGraph consensus insertion columns are not inferred either.

`test_external.py` covers reverse-complemented paths, substitutions, indels,
duplicate repeat visits, split-invariant scoring, malformed MAF/overlap rejection,
input-name conversion, process failure and timeout handling. It is also registered
as `block-graph-external-adapters` in CTest. `external_report.py RUN_ROOT --output
NEW.json` collates successful and incomplete attempts while retaining these
limitations. Native resume-and-append construction is not implemented, so this
harness does not claim an incremental-update comparison.

Pinned initial tools: [PanGraph 1.4.0](https://github.com/neherlab/pangraph/releases/tag/1.4.0)
(official Linux GNU binary for main comparisons; the earlier MUSL trial is
retained separately; both release SHA256 values checked) and
[PGGB 0.7.4](https://github.com/pangenome/pggb/releases/tag/v0.7.4)
(isolated Bioconda environment; exact package lock in the run artifacts).
CLI semantics are checked against the installed `--help` and the
[PanGraph reference](https://docs.pangraph.org/reference) /
[PGGB source](https://github.com/pangenome/pggb/blob/v0.7.4/pggb).
