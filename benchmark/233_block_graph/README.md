# Batch incremental homologous block graph prototype

`block-graph` constructs a native, lossless block/occurrence/path representation
from assembled DNA. It is an experimental implementation of snapshot queries,
within-batch sharing and deferred block splitting. It does **not** yet establish
biological accuracy equivalent to PanGraph or provide an orthology caller.

See [the implementation and validation findings (Chinese)](RESULTS_zh.md),
including the measured batch/order sensitivity and output fragmentation.

## Current default pipeline (2026-11-27)

The current defaults select the **validated evidence-preserving profile**,
improving Recall/F1 over the previous default, not maximizing Precision alone. No new data-specific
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
--endpoint-search --preserve-evidence
```

The remaining matching parameters stay at k=19, anchor scale=64, tile scale=1024,
maximum tile=4096, minimum match=128, minimum anchors=3, positional posting cap=64,
candidate chains=8, identity=0.95 and maximum edits=128. Threads remain 8;
`--compact-paths`, `--min-span-tiles`, `--context-rescue`,
`--postcommit-recheck`, and post-build coalescing remain opt-in.
Dense posting allocation stays `--rescue-postings shared`.
BinDash's 64 x 16-bit packed signature is **128 bytes**, excluding index overhead;
explicit `--sketch-bins 4096` still provides an 8 KiB packed signature.

Processing is: working tiles -> BinDash inverted-index candidates -> sparse
anchors and direct local alignment -> anchored endpoint alternatives while
preserving the original verified candidates -> dense rescue scheduled from
original sparse coverage -> joint candidate collection -> verified batch-local
projection -> disjoint interval selection and preserved exclusive CIGAR slices
-> batch commit and index refresh -> lossless block/path export.
Evidence preservation prevents provisional endpoint expansion from cancelling
the original dense-gap searches; it does not permanently lock old mappings or
guarantee that every original correspondence survives final selection.
Minimum discovery length is checked on the final aligned interval, not just its
exact seed core. Short children of an accepted projection must preserve every
composed homology column under direct verification.

Consensus changes **matching bases only**, using substitution votes from already
accepted members. Indel coordinates and stored actual representative DNA remain
unchanged; matches are re-encoded against that stored DNA for reconstruction.
Prior-batch profiles are immutable during parallel queries. Changed consensus
Sketch signatures and seed caches are refreshed between batches. This improves
Recall/F1 in the completed comparisons, but slightly lowers Precision.

| Public ALF dataset | Earlier native P / R / F1 (%) | Previous default P / R / F1 (%) | Current default profile P / R / F1 (%) | PanGraph P / R / F1 (%) |
| --- | --- | --- | --- | --- |
| PAM3, development | 99.721 / 91.777 / 95.584 | 99.714 / 94.108 / 96.830 | 99.675 / 94.803 / 97.178 | 99.840 / 99.893 / 99.867 |
| PAM9, originally held-out before first scoring | 99.278 / 65.890 / 79.209 | 99.252 / 70.449 / 82.406 | 99.107 / 72.806 / 83.945 | 99.232 / 96.180 / 97.682 |

PAM labels are simulator parameters, **not measured nucleotide divergence**.
Both ALF datasets have now informed development; these results are not fresh
independent final validation. On the fixed real100 panel (all 4,950 sequence
pairs), the selected profile has 98.443% of its correspondence pairs supported
by PanGraph, covers 95.437% of PanGraph pairs, and has Jaccard 94.018%. These are
**agreement**, not truth-based Precision/Recall. Its measured four-thread build
took 27.52 s and 1.131 GiB, versus the previous default's 22.15 s and 1.116 GiB
in the same frozen evidence experiment. Both reconstructed all 100 records
exactly. The prior PanGraph run took 6,494 s and 12.229 GiB; this is not an
equal-accuracy speedup claim. **98% recall has not been achieved.**

These frozen construction timings use `--compact-paths`, as recorded in their
protocols; ordinary CLI invocation still materializes occurrence/edge exports.
Compact versus expanded output does not change the encoded correspondences,
but their export time and output size should not be mixed in performance tables.

For provenance, the earlier consensus-default comparison reported 12.42 s /
1.441 GiB against the earlier native baseline's 7.85 s / 1.215 GiB, with exact
reconstruction of all 100 records. Those are separate historical runs of the
endpoint-disabled profiles, not timings for the current default.

Results above come from completed, explicitly configured runs, not a new tuning
experiment. Large input datasets, graphs, external tool binaries and local run
directories are not shipped in Git. The source evaluation scripts are included;
the historical sections below describe their original frozen configurations.
The [evidence-preservation experiment](#preserve-evidence-before-endpoint-selection-2026-11-27)
reports the full before/after results, lost as well as added correspondences,
and the frozen pre-promotion binary hash. Promoting that selected profile does
not change its thresholds, Sketch settings, graph format or input order.

The default and its two opt-outs are:

- No extra flags: endpoint search and evidence preservation are both enabled.
- `--no-preserve-evidence`: endpoint-only search, without the evidence-flow repair.
- `--no-endpoint-search`: the previous endpoint-disabled profile; preservation
  is also disabled when no preservation flag was explicitly supplied.

An explicit contradictory request, `--no-endpoint-search --preserve-evidence`,
is rejected. Use `--no-endpoint-search --no-preserve-evidence` to spell out the
previous profile fully. Context rescue and postcommit recheck are not promoted.

### Default-promotion release checks

The promoted build passed all **20 block-graph CTests**, including ordinary
defaults versus the fully explicit profile, 1/4-thread equivalence, exact
reconstruction, tracing, opt-outs and contradictory-option rejection.
The release executable SHA256 is
`dbd3e3a6d661b31f76cd31fcafcad5c20afde72e369e0d1006f69f2664f12fad`.

`default_release_check.py` additionally completed nine builds: ordinary defaults,
`--no-endpoint-search`, and `--no-preserve-evidence` on each existing PAM3, PAM9
and real100 input. Every decoded block/interval-path SHA256 matches the previously
scored preserved, old-default or endpoint-only graph respectively. The frozen
graphs used compact output; the new ordinary invocations materialize occurrences
and edges, which are independently decoded to reconstruct every input record in
every arm (including all 100 real records / 478,917,863 bp). CTest separately
checks equality of all four exports for equivalent explicit/default invocations.

This validates default migration, not a new accuracy measurement. The existing
quality scores above apply through exact canonical-output equivalence; no new
PanGraph run or parameter selection was performed. Local generated artifact:
`default_release_20261127/complete.json`; large artifacts are not included in Git.

```bash
ctest --test-dir build-block-recall -R block-graph --output-on-failure -j 4
python3 -B benchmark/233_block_graph/default_release_check.py \
  --binary build-block-recall/block-graph \
  --experiment /path/to/completed-evidence-pam3 \
  --experiment /path/to/completed-evidence-pam9 \
  --experiment /path/to/completed-evidence-real100 \
  --output /path/to/new-release-check
```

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
  --terminal-window 0 --no-representative-consensus \
  --no-endpoint-search --no-preserve-evidence
```

`--batch-matching local` also requires `--no-representative-consensus`.
If reducing primary anchor scale to 8 or below, disable rescue or explicitly
choose a smaller positive rescue scale. Frozen benchmark launchers preserve their
historical explicit profiles rather than inheriting these new defaults.

## Optional post-local-commit recovery

`--postcommit-recheck` enables one bounded recovery round; it is **off by
default** (`--no-postcommit-recheck` explicitly disables it). It requires verified
within-batch matching. Sketch, anchor, minimum-length, edit and terminal
acceptance settings are unchanged. It is not a graph-wide representative merge.

The trigger uses construction state only: a provisional local candidate covered
part of an interval, but local commit left that interval in a newly created
private representative. The first implementation further requires that root to
have exactly one actual occurrence in the batch. Exact-deduplicated occurrences
and roots supporting other placements are protected. Queries shorter than the
existing minimum match or containing ambiguous DNA are not rescued by lowering
thresholds.

All query roots are excluded from the target pool. Existing snapshot indexes
(including member seeds) are reused; only stable new targets get temporary
indexes. The old and new pools each use the existing per-search candidate budget,
so this **adds computation**, not a free second use of the same budget. New
targets retain the provisional distinct-residual substitution consensus from
local commit during this read-only round. An overlapping failed direct projection
suppresses that entire target for the query if its matching consensus has not
changed; this conservative rule can itself miss alternative loci on that target.

After normal sparse search, dense gap rescue and direct verification, accepted
parts replace only the private query placement. Unverified tails remain private.
Superseded new representatives are retired before persistent index updates;
only this batch's IDs are compacted. Historical IDs, already established shared
placements and previously written paths are never edited. Ordinary occurrence
voting, variant seeds, cuts and path output then run once. Trace output keeps
retired provisional origins under a separate batch-qualified namespace.

`metrics.tsv` reports eligibility, protected shared roots, suppressed failed
targets, recovered query span, retired roots, private tails, alignment work and
phase/index time under `postcommit_*`. Recovered query span includes complete
accepted query intervals: it is **not** a count of newly correct homology pairs.
Temporary index metadata still scales with the total representative count even
though historical sequences are not rescanned; assess memory before large runs.

`postcommit_ablation.py` compares a frozen released binary, disabled candidate
and enabled candidate on an existing prepared public ALF dataset. It checks exact
disabled equivalence, reconstruction, coordinate P/R/F1, full build cost and
optional 1/4-thread identity. It never generates data, uses truth during graph
construction, or automatically tunes parameters. PAM3/PAM9 have already been
observed and must not be called untouched validation.

```bash
python3 -B benchmark/233_block_graph/postcommit_ablation.py \
  --baseline-binary /path/to/frozen/released-block-graph \
  --dataset /path/to/prepared-public-ALF/dataset \
  --output /path/to/new-recheck-ablation --threads 4 --thread-check
```

This feature does not implement cross-tile context or shared insertion columns.
In particular, a query-only halo cannot expose target representatives omitted
from the indexes for being shorter than `min-match`. Target context must come
from one observed member's continuous path, not concatenated graph branches.

### Frozen recheck ablation (2026-11-27)

The candidate binary SHA-256 is
`855f0b205b521ffd24c63139b623ee49094e9d6c0a9f690e9a5bc9b20f8a0b8e`.
Construction was frozen before scoring: the released best profile, BinDash 64
bins, substitution consensus, batch 32, and four threads; only the recovery
switch differs. No new simulation, input reselection, threshold scan, or
truth-assisted construction was used. Compact paths are enabled in all arms.

| Existing public case | Recovery | Precision (%) | Recall (%) | F1 (%) | Full build (s) | Peak RSS (GiB) |
|---|---|---:|---:|---:|---:|---:|
| ALF PAM3 | off | 99.714250 | 94.108250 | 96.830178 | 1.90 | 0.1785 |
| ALF PAM3 | on | 99.712927 | 94.222024 | 96.889743 | 1.94 | 0.1807 |
| ALF PAM9 | off | 99.252052 | 70.448760 | 82.406017 | 2.39 | 0.2221 |
| ALF PAM9 | on | 99.251767 | 70.619791 | 82.522809 | 2.44 | 0.2248 |

PAM3 recovered 41 private roots / 14,016 query bases in the new phase, using
154 extra alignment calls; PAM9 recovered 115 roots / 31,735 query bases using
936 calls. Read-only interval-set differencing found 75,194 / 110,974 added
correct pairs and 1,044 / 969 added false pairs respectively, with **zero removed
pairs** in either case. Added-only precision is 98.6306% / 99.1344%, lower than
the aggregate precision. These are final graph-wide differences, including any
downstream query/consensus effects, not just the directly rechecked placements.
Neither case establishes that the main recall deficit is resolved.

The disabled candidate is graph-payload-identical to the released binary on
both cases. Enabled one- and four-thread payloads are identical, and all arms
passed independent complete reconstruction. The full block-graph regression
suite passes 16/16 tests, including private-root retirement, reverse placement,
unmatched tails, protection of shared roots, and failed-target suppression.
Timings are single sequential runs on a shared host, not a speedup significance
claim. These previously observed cases are development evidence, not untouched
validation; this small conservative improvement does not justify a default
change or a claim of 98% recall. Raw protocols, quality, metrics and payload
hashes are in the local generated `postcommit_pam3_20261127/` and
`postcommit_pam9_20261127/` directories.

`postcommit_pair_delta.py` computes added/removed correct and false position
pairs from the frozen coordinate exports without per-base expansion. It checks
every pair and the totals against the original quality reports. Its four
interval-arithmetic self-tests cover overlapping intervals, opposite-slope
crossings, duplicates and trillion-base spans. Output is in
`postcommit_pam3_delta_20261127/` and `postcommit_pam9_delta_20261127/`; construction
never reads these files.

`postcommit_real_ablation.py` reuses the same frozen binaries for the fixed
100-record real dataset, checks released/disabled equivalence against the
previous best graph, reconstructs every record in every arm, and compares all
4,950 record pairs with the existing PanGraph graph. Such real-data values are
**cross-tool agreement**, not ground-truth Precision/Recall.

```bash
python3 -B benchmark/233_block_graph/postcommit_real_ablation.py \
  --experiment /path/to/completed-recheck-ablation \
  --output /path/to/new-real100-ablation --threads 4 \
  --baseline-analysis benchmark/233_block_graph/consensus_real100_20261127/candidate_analysis
```

The fixed real100 experiment completed all 4,950 pair comparisons. All three
arms reconstructed all 100 records / 478,917,863 bases; the disabled payload
also matches the previously published best graph exactly. Results (percentages
below are agreement, not accuracy):

| Real100 metric | Recovery off | Recovery on |
|---|---:|---:|
| Correspondences supported by PanGraph (%) | 98.568738 | 98.565892 |
| PanGraph correspondences covered (%) | 95.026171 | 95.057087 |
| Position-pair Jaccard (%) | 93.732824 | 93.760329 |
| Full construction, 4 threads (s) | 21.60 | 21.92 |
| Peak RSS (GiB) | 1.0862 | 1.0916 |

The phase rechecked 437 private roots / 198,266 query bases, recovered 186 roots
/ 56,061 bases, protected 423 shared roots, and made 1,090 additional alignment
calls. Recovery itself took 0.352 s, including 0.183 s for temporary indexes.
Whole-build timing includes this phase and export. Independent reconstruction
took 6.83 / 6.90 s off/on; enabled coordinate extraction took 15.82 s and the
two-candidate exhaustive agreement calculation took 173.10 s, separately from
construction. Raw performance, full pair counts, input hashes and completion
checks are in `postcommit_real100_20261127/`.

Across these three previously observed datasets the gain is small, with a
slight precision/support decrease. **Keep recovery optional and default-off.**
The results test only singleton recovery with conservative failed-target
suppression; they do not exclude useful broader recovery designs. No independent
holdout claim, cross-tile-context result or insertion-column result is made.

## Optional historical member-context rescue

`--context-rescue` is default-off (`--no-context-rescue`). It is a separate
ablation from `--postcommit-recheck`; the frozen context experiments explicitly
disable postcommit recovery. It requires verified matching and
`max-tile >= 3 * min-match`. Existing BinDash, anchor, identity, edit and terminal
settings do not change. No external alignments, sequence labels or truth enter
construction.

After the ordinary historical-snapshot query, but before making local residuals,
uncovered short gaps and tile-edge gaps receive occurrence-specific context.
The flank is `min(2 * min-match, max-tile / 3)`. Long edge gaps expose only one
flank-length core at each affected edge; internal long gaps are not rescanned.
Each query window is at most three flanks long. Context comes from consecutive
work tasks of the same original record, stops at non-ACGT characters, and is
never shared using the tile-only identical-query cache.

Two target pools are searched with the existing Sketch/anchor/direct-alignment
pipeline, including dense rescue:

1. Historical representatives: crop a directly verified long parent's CIGAR
   back to the uncovered core, preserving its columns rather than independently
   accepting a short-string match.
2. Historical observed-member contexts: align against actual contiguous member
   DNA, project through its stored member-to-representative CIGARs, then directly
   verify the canonical child and require agreement with every composed parent
   column. Insertion-only projections cannot invent a canonical column.

Only previously uncovered query positions can change. Existing paths and
historical representative IDs are untouched. After each batch's final mapping,
store the first actual member window at each distinct oriented path junction;
the key includes both representative IDs, endpoint coordinates and directions.
Ordinary contiguous cuts within the same representative are skipped. Each
stored window contains up to one flank on each side, plus its true path mapping.
No arbitrary consensus branches are concatenated. Old context DNA/mappings stay
immutable even if a representative's substitution consensus later changes;
canonical direct verification still uses the current matching profile.

This version is **historical-only**: the first batch cannot benefit, and it does
not resolve within-batch context visibility. One witness per junction can miss
alternative member alleles. Total storage scales with distinct junctions; there
is no fixed total capacity cap. `context_stored_bases` counts DNA only, not path
projections, Sketch/postings or dense caches. Assess full RSS before large runs.
The extra target pool also adds search budget; this is not a constant-work
substitution for normal querying.

`context_*` metrics report query/capture time, indexed DNA/windows, candidate
parents, projected/rejected children, extra alignment work and recovered query
span. Neither recovered span nor exact halo span is a count of newly correct
position pairs. Exact halo work is recorded separately from `exact_tile_bases`.
The existing detailed trace and snapshot probe cover the original query stages,
not the complete new context search; do not use them alone for its attribution.

`context_ablation.py` freezes the binaries, source, data and full profile before
scoring. It compares released-equivalent baseline, candidate off/on, complete
reconstruction and thread identity. A one-batch dataset is a required no-effect
control. `--batch 4` on existing public ALF data is explicitly a mechanism-
exposure ablation, **not** a result for the default batch-32 profile.
`context_real_ablation.py` requires the frozen batch-32 protocol and compares the
same real100 input against the existing PanGraph graph across all 4,950 pairs.
Neither script generates simulations, reselects inputs or tunes thresholds.

### Frozen context results (2026-11-27)

Candidate SHA-256:
`e529f2c1d97ced0ccef5006be94d97d1ce3da007f21c9ab0ed6c258c3fa1087d`.
Only context rescue changes within each pair; consensus remains on and
postcommit recovery remains off. All 17 block-graph regression tests pass,
including reverse/indel context projection, unknown/record boundaries,
insertion-only rejection, same-core/different-flank isolation and halo work
accounting. ALF arms reconstruct completely and enabled one/four-thread graph
payloads match. Candidate-off matches the frozen baseline in every case.

| Existing public case | Batch | Recovery | Precision (%) | Recall (%) | F1 (%) | Build, 4 threads (s) | RSS (GiB) |
|---|---:|---|---:|---:|---:|---:|---:|
| PAM3 | 32 | off | 99.714250 | 94.108250 | 96.830178 | 1.88 | 0.1787 |
| PAM3 | 32 | on | 99.714250 | 94.108250 | 96.830178 | 1.97 | 0.2049 |
| PAM3 | 4 | off | 99.708887 | 93.641127 | 96.579797 | 0.97 | 0.1087 |
| PAM3 | 4 | on | 99.706781 | 94.632784 | 97.103544 | 1.18 | 0.1250 |
| PAM9 | 4 | off | 99.247732 | 69.790008 | 81.952114 | 1.32 | 0.1164 |
| PAM9 | 4 | on | 99.234757 | 71.208600 | 82.917495 | 1.73 | 0.1542 |

PAM3 has ten records, so batch 32 is the declared **no-effect control**: zero
context queries and identical on/off graph payloads. Capturing an unused bank
still costs time/memory. The two batch-4 results expose the historical-context
mechanism and show +0.9917 / +1.4186 percentage points of recall, together with
small precision losses. They are not evidence for the default batch size and
must not be compared across batches as if context were the only difference.
PAM3 block count changes from 8,372 to 6,584; PAM9 from 16,463 to 14,717. Smaller
graphs alone do not establish correctness. Single-run timings on a shared host
are descriptive, not significant performance estimates. Both cases are
previously observed development data, not untouched validation.

The corresponding generated experiment directories are
`context_pam3_b32_20261127/`, `context_pam3_b4_20261127/`, and
`context_pam9_b4_20261127/`. Each contains a frozen protocol/binary/source copy,
all build/evaluation results and equivalence checks. All 93 live source hashes
were rechecked against each protocol after the ALF runs, and arm-specific
`context_rescue`/`postcommit_recheck` metrics were verified; analysis sources did
not change during evaluation.

Exact position-pair set differences (not just net count changes) are available
in `context_pam3_b4_delta_20261127/pair_delta.json` and
`context_pam9_b4_delta_20261127/pair_delta.json`:

| Case, batch 4 | Added correct | Added false | Removed correct | Removed false | Added-pair precision (%) |
|---|---:|---:|---:|---:|---:|
| PAM3 | 664,167 | 3,341 | 8,772 | 103 | 99.4995 |
| PAM9 | 982,080 | 13,621 | 61,622 | 557 | 98.6320 |

Both cases have 39 of 45 record pairs with a net increase in correct pairs and
six unchanged, but this does **not** mean monotonic addition of homology:
some previously correct position pairs disappear. Context changes which
residuals become new representatives, and therefore later construction. The
direct context operation preserves already accepted maps; the final on/off
graphs need not contain nested correspondence sets.

### Real100 context ablation

`context_real100_20261127/` uses the same 100 real records (478,917,863 bp),
default batch 32 and four threads. All three arms reconstruct all records
exactly, and candidate-off matches the frozen baseline graph payload.
The existing PanGraph graph is reused, not rerun. Comparisons cover all 4,950
distinct record pairs and are **cross-tool agreement, not precision/recall**.

| Measure | Context off | Context on |
|---|---:|---:|
| Candidate correspondence supported by PanGraph (%) | 98.568738 | 98.543248 |
| PanGraph correspondence covered (%) | 95.026171 | 95.596786 |
| Correspondence Jaccard (%) | 93.732824 | 94.264643 |
| Worst-pair PanGraph coverage (%) | 84.773948 | 85.927399 |
| Blocks | 134,352 | 83,018 |
| Block N50 (bp) | 459 | 620 |
| Path visits | 2,492,081 | 2,708,353 |
| Build time (s) | 21.74 | 26.24 |
| Peak RSS (GiB) | 1.0914 | 1.3345 |
| Graph directory including metrics (bytes) | 25,809,887 | 24,217,059 |

PanGraph coverage increases by 0.5706 percentage points; support decreases by
0.0255 points. Of 4,950 record pairs, 4,454 gain common position pairs, 496 are
unchanged and none have a net common-pair loss. This is not a ground-truth or
set-inclusion claim. Blocks decrease 38.21%, but path visits increase 8.68%:
block count alone is not a complete measure of representation cost. Output
decreases 6.17%, while this single shared-host run adds 20.70% time and 22.27%
RSS. Full independent reconstruction costs a separate 6.82/6.86 s. Coordinate
extraction costs 16.27 s and exhaustive comparison costs 173.10 s; these are
evaluation overhead, not construction time.

The enabled run stores 104,812 historical windows (53,627,598 DNA bases) and
performs 74,303 context queries plus 816,512 extra alignment calls. The bank is
not globally capacity-bounded; the real100 RSS result is not a large-scale
memory guarantee. The mechanism is implemented and tested, but public ALF
precision losses, incomplete within-batch visibility and lack of independent
validation justify keeping `--context-rescue` **optional and default-off**.
No claim of 98% recall or unchanged accuracy is made.

## Anchored endpoint search: historical standalone ablation

Endpoint search requires local or verified matching. It was default-off when
the standalone experiments below were run. The current default combines it
with [evidence preservation](#preserve-evidence-before-endpoint-selection-2026-11-27);
use `--endpoint-search --no-preserve-evidence` to reproduce the standalone
feature profile with the current code, or `--no-endpoint-search` to disable both.
This historical ablation changes endpoint proposals only: BinDash,
anchor sampling, chain ordering, identity, edit cap, minimum length and terminal
quality thresholds remain fixed. It runs in both ordinary sparse search and
the existing dense residual search. Context rescue and postcommit recheck are
explicitly disabled in the standalone endpoint experiments.

The old search tries maximal balanced extension, then the exact-extended anchor
core. When the first alignment fails, the optional fallback:

1. Keeps any original core that passes the existing alignment and terminal rules
   as an incumbent; unsuccessful new proposals do not erase it.
2. Verifies the core within the maximal resource budget, solely for discovery.
   A short core is not accepted on its own. The final interval must still pass
   the unchanged proportional edit limit, absolute cap and minimum length.
3. Discovers bounded prefix endpoints independently in both flanks, reversing
   characters (not complementing) on the left. Unit-edit wavefront discovery
   can cross a temporary identity failure; it does not assume monotonicity.
4. Keeps one deterministic far-reaching balanced endpoint per edit layer plus
   zero extension, combines both sides, and retains at most `candidates`
   geometrically distinct proposals per failed chain. This is a heuristic,
   **not** an exhaustive frontier or an optimal local-alignment guarantee.
5. Runs the existing direct aligner and terminal guard on each competitive
   proposal. The resulting CIGAR must preserve the original chain's first and
   last exact k-mer position pairs, even after terminal realignment. It does not
   claim to verify every internal seed: `Chain` stores only its endpoints.
6. Replaces an incumbent only with greater query coverage, no smaller minimum
   query/reference span, and no lower exact-column-minus-edit score. Bounds that
   cannot beat the incumbent even without clipping are skipped before alignment.

Whole-record matching does not use this fallback. A maximal alignment that
passes global acceptance but later fails the terminal guard does not trigger it
in this version. Changed endpoint choices may change later representatives and
position-pair sets; an improved interval score is not a monotonic-homology claim.

Discovery is bounded by the current `max_edits` and full query/target length
proportional budget; it never raises the final acceptance budget. With edit
budget D and candidate cap C, each chain can create O(D²) endpoint combinations,
with O(C) retained-list work per combination. Up to C new verifications per
failed chain means up to O(C²) candidate verifications per search overall,
plus core discovery and terminal realignment. Wavefront matching work and direct
alignment costs are additional; this is not a constant-work optimization.
`endpoint_*` counters expose searches, core calls, wavefront states/base
comparisons, admissible proposals, budget truncations, verifications, anchor
rejections and recovered chain candidates. These are not newly correct
position-pair counts. `alignment_calls` includes discovery-core alignments;
prefix discovery has no traceback and is accounted separately.

`endpoint_ablation.py` fixes batch 32 on the existing public PAM3/PAM9 datasets,
requires baseline/off equivalence, full reconstruction and enabled 1/4-thread
identity, and executes copied frozen scoring source. `endpoint_real_ablation.py`
uses the same real100 records, batch 32, four threads, and all 4,950 PanGraph
record-pair comparisons. Inputs, source, binaries and parameters are frozen
before scoring; neither harness generates a new biological dataset or scans
thresholds. These are observed development datasets, not untouched validation.

### Frozen endpoint results (2026-11-27)

Candidate SHA-256:
`425f0896b5e7c2f5a4a46f30d4e3dc722266ec6d8439879df061adaa44c6820f`.
The frozen baseline is the previous context-capable binary with both optional
features off, SHA-256
`e529f2c1d97ced0ccef5006be94d97d1ce3da007f21c9ab0ed6c258c3fa1087d`.
All 18 block-graph tests passed after rebuilding that frozen implementation.
Eight endpoint-specific mechanical groups cover prefix reachability/budgets,
nonmonotonic identity, shifted-anchor rejection, independent left/right ends,
asymmetric I/D, short cores, incumbent preservation and reverse search geometry.
Its integration checks covered default-off equivalence, enabled thread/trace identity,
and reconstruction with the other optional mechanisms combined. No combined
biological quality gain is claimed from that integration check.

| Existing public case, batch 32 | Endpoint search | Precision (%) | Recall (%) | F1 (%) | Build, 4 threads (s) | RSS (GiB) |
|---|---|---:|---:|---:|---:|---:|
| PAM3 | off | 99.714250 | 94.108250 | 96.830178 | 1.93 | 0.1802 |
| PAM3 | on | 99.665867 | 94.621849 | 97.078383 | 2.67 | 0.1798 |
| PAM9 | off | 99.252052 | 70.448760 | 82.406017 | 2.39 | 0.2246 |
| PAM9 | on | 99.091586 | 72.432558 | 83.690341 | 3.73 | 0.2218 |

These are all default-batch-32 results, unlike the earlier batch-4 context
mechanism exposure. Both candidate-off payloads match their frozen baselines;
all ALF arms reconstruct every input record and enabled 1/4-thread payloads
match. Scoring runs from the frozen source tree, including its imports and
independent reconstruction script, with before/after hash checks. PAM3 has
97 construction/test/analysis source files frozen and 66 live analysis helper
files checked; PAM9 uses the same source version. The generated directories
are `endpoint_pam3_b32_20261127/` and `endpoint_pam9_b32_20261127/`.

Recall increases by 0.5136 and 1.9838 percentage points, but precision decreases
by 0.0484 and 0.1605 points. Net true-pair changes are +339,442 / +1,287,194;
net false-pair changes are +31,418 / +86,381. These net differences are not
added/removed-set counts. Blocks change from 7,028 to 6,533 and 12,948 to
11,726, respectively; construction costs increase 38.34% and 56.07% in these
single shared-host timings. PAM3/PAM9 perform 6,298/20,974 endpoint searches,
28,156/46,635 new candidate verifications and approximately 53.5/139.2 million
wavefront states. These costs and precision losses are material, not zero-cost
recovery. This does not establish 98% recall or unchanged accuracy.

Exact position-pair differences, computed after construction and reproducing
all 45 per-record-pair quality counts, show why net recall alone is insufficient:

| Case | Added correct | Added false | Removed correct | Removed false | Added-pair precision (%) |
|---|---:|---:|---:|---:|---:|
| PAM3 | 563,721 | 35,883 | 224,279 | 4,465 | 94.015550 |
| PAM9 | 2,113,554 | 105,173 | 826,360 | 18,792 | 95.259759 |

Artifacts are `endpoint_pam3_delta_20261127/pair_delta.json` and
`endpoint_pam9_delta_20261127/pair_delta.json`. These are final graph set changes,
including downstream representative/consensus effects, not an attribution of
every new error to the direct endpoint search itself. The new correspondence
precision is substantially below the pooled precision, and some old correct
correspondence is replaced. The decision at this stage was to keep standalone
endpoint search experimental and default-off; the later default promotion
includes the evidence-flow repair rather than this standalone profile.

An algorithmic limitation, not yet an error attribution: proposal ranking favors
coverage while acceptance and score improvement apply to the whole alignment.
A long high-quality core or the other flank can compensate for a weak flank;
the terminal window checks only its end and anchor preservation only fixes two
k-mers. For example, the substitution-only geometry `200=2000=120X80=` has
95% global identity, 120 edits and a good last 64-column window, even though
the right flank alone has 40% identity. This illustrates the acceptance rules,
not an observed biological error. Choosing each flank's best `+1/-1` score
would prevent negative-score cross-flank compensation but still would not imply
95% local identity. The share of observed errors caused by this mechanism,
internal realignment, changed competition or downstream propagation remains
unmeasured; no outcome-driven threshold change is made in this experiment.

### Real100 endpoint ablation

`endpoint_real100_20261127/` reuses the same 100 real records and existing
PanGraph graph, with batch 32, four threads, context/postcommit off and all
4,950 distinct record pairs. All three native arms reconstruct all 100 records
exactly; candidate-off matches the old graph payload. This measures cross-tool
agreement, **not biological precision/recall**.

| Measure | Endpoint off | Endpoint on |
|---|---:|---:|
| Candidate correspondence supported by PanGraph (%) | 98.568738 | 98.473403 |
| PanGraph correspondence covered (%) | 95.026171 | 95.216300 |
| Correspondence Jaccard (%) | 93.732824 | 93.831254 |
| Worst-pair PanGraph coverage (%) | 84.773948 | 81.421219 |
| Median-pair Jaccard (%) | 94.197921 | 94.197326 |
| Blocks | 134,352 | 131,703 |
| Block N50 (bp) | 459 | 480 |
| Path visits | 2,492,081 | 2,501,241 |
| Build time (s) | 21.53 | 26.79 |
| Peak RSS (GiB) | 1.1120 | 1.1015 |
| Graph directory including metrics (bytes) | 25,810,124 | 25,803,257 |

Pooled PanGraph coverage increases 0.1901 percentage points but support falls
0.0953 points. Common-pair counts increase in 3,752 record pairs and decrease
in 1,198; the worst-pair coverage falls by 3.3527 points. Pooled improvement
therefore does not establish consistent improvement. Output size is essentially
unchanged, while single-run construction takes 24.43% longer; the small RSS
difference is not evidence of a memory optimization.

The enabled run performs 95,765 endpoint searches, 220,720 candidate
verifications, 2,252 final-anchor rejections and approximately 555.7 million
wavefront states. Total alignment calls rise from 740,749 to 1,223,637,
including core discovery and terminal refinements. Independent reconstruction
costs a separate 6.82/6.89 s; coordinate extraction takes 16.27 s and exhaustive
comparison 173.64 s. Inputs, frozen sources and binaries pass their final hash
checks. No PanGraph run was repeated or new biological test data generated.

Together with the ALF added/removed results, these standalone results were
insufficient to replace the default workflow at this stage. The feature was
kept isolated and default-off while target-local dense posting isolation was
tested next, without increasing the endpoint budget. The subsequent
evidence-preservation section records the repair selected for the current
default; neither experiment retunes thresholds or establishes 98% recall.

### Additional general mechanisms identified by source audit

The endpoint mechanism above is implemented. The remaining
mechanisms below are unimplemented hypotheses, not claimed accuracy improvements:

| Mechanism | Current limitation | Controlled comparison |
|---|---|---|
| Target-local dense fallback | `rescueGaps()` puts all shortlisted targets into one capped transient posting list; early repetitive targets can hide later targets | Keep BinDash/global caps fixed, isolate only affected target-local fallback and bound repeat pairing |
| Coverage-diverse chain budget | Multiple overlapping long chains can consume the pre-alignment budget; post-alignment interval selection cannot recover an untested chain | Keep total alignment attempts fixed, distribute them across query-coverage components |
| Bounded seed gaps | Hash sampling has no maximum local seed-free interval | Compare only as an independent positional-seed ablation with measured seed density/memory, not as a BinDash replacement |

Anchored extension and primary/secondary chain organization have precedent in
the [Minimap2 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6137996/);
[WFA2](https://github.com/Marco-Sola-Lab/WFA2-lib) exposes ends-free/extension
alignment forms. They provide implementation references, not evidence of gains
for this builder. Current hash sampling is already context-free, so a syncmer
experiment must not claim to fix a minimizer-specific flanking-context problem
that this sampler does not have. Shared insertion columns and affine-gap
acceptance remain separate larger changes; swapping an aligner while retaining
the old unit-edit rejection rule does not remove that rule's limitations.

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

### Dense posting capacity isolation (2026-11-27)

`--rescue-postings shared|target|expanded` changes only the transient dense
gap index. `shared` (unchanged default) caps each seed at P total positions;
`target` caps each (seed,target) at P positions; `expanded` caps each seed at
P*T positions, where T is the deduplicated, visible, allowed shortlist size.
P is `--max-postings`; P=0 remains unlimited in every mode. All modes retain
one combined search with the same chain ranking, candidate budget, alignment
and terminal acceptance. Neither the Sketch shortlist nor the global sparse
index is enlarged. `expanded` is a capacity-envelope control, **not equal work**.

`dense_postings_*` records offered, retained and counterfactual retained
positions on the same query; `dense_anchors_*` is the potential query-position
times target-position product. Actual dense visits, hits, groups, alignment
calls and input bases are reported separately. An exact-match shortcut can
avoid visiting a constructed index. `dense_targets_competed/hidden` counts
target-gap encounters, not unique representatives. Capacity trace rows use
`support` for postings and `rank` for potential anchors (the `keys` row instead
counts retained distinct keys); these are not accepted homology assertions.

`posting_ablation.py` freezes sources, binaries, inputs and flags, then checks
old-binary/shared payload equivalence, target 1/4-thread equivalence, complete
reconstruction, full coordinate-pair quality and four-way correct/false
additions/removals. The decision criterion is each truth dataset's **final
Precision >=99%, then net Recall**, not the precision of added pairs alone.
`posting_real_ablation.py` reuses these binaries on the same 100 real records
and all 4,950 pairs against existing PanGraph. This is agreement, not truth.

`posting_snapshot_audit.py` samples fixed midpoint ranks from the entire
shared-final missed truth set and the shared-correct pairs absent from a
specified final contrast. Its natural shared/target/expanded replays start
with the same sparse matches and immutable representative snapshot. A separate
`endpoints_on` replay runs full endpoint-enabled search on that same snapshot.
None of these shadow results enters the graph; normal replay and exported
payloads must match the baseline. Forced-target/direct-interval interventions
remain diagnostic only. Sample counts are positions, not independent events
or exhaustive causal attribution: absence of one direct route does not rule
out indirect routes, and selected/split proposals are still precommit evidence.

Frozen candidate SHA256:
`d32d251081dccadeb4e12151bb2ec6df1d0740168046a619d2a9ee714480967f`.
The old baseline is
`425f0896b5e7c2f5a4a46f30d4e3dc722266ec6d8439879df061adaa44c6820f`.
All 19 block-graph CTests pass, including mechanical capacity fixtures and
default/explicit/1-versus-4-thread integration checks. No new biological
simulation or parameter sweep was used. Existing public ALF datasets are
development diagnostics, not held-out final validation.

| Existing ALF dataset | Final P (all three modes) | Final R | F1 | Shared / target / expanded seconds |
|---|---:|---:|---:|---:|
| PAM3 | 99.714250% | 94.108250% | 96.830178% | 1.90 / 1.89 / 1.89 |
| PAM9 | 99.252052% | 70.448760% | 82.406017% | 2.39 / 2.39 / 2.39 |

Both final truth Precisions exceed 99%, but **there is no Recall gain**.
Offered/retained dense postings are respectively 94,555/94,555 and
175,425/175,425: no capacity truncation occurred. The four final coordinate-set
changes (added correct, added false, removed correct, removed false) are all
zero for target and expanded against shared, on both datasets. Dense alignment
calls are unchanged at 4,982 and 13,795. Old-binary/shared payloads match;
target 1/4-thread payloads match; every input reconstructs exactly.
Artifacts: `posting_pam3_b32_20261127/` and `posting_pam9_b32_20261127/`, including
`pair_delta.json`, per-arm quality and work, frozen source and SHA manifests.

The real100 run likewise retains all 1,552,166 offered dense postings in every
mode. Potential anchors are 1,588,424; actual dense hits 1,557,408; dense
alignment calls 89,879; total alignment calls 740,749, identical across modes.
All three graph payloads equal the old baseline and all 100 records reconstruct
exactly. Shared/target/expanded construction takes 21.74/21.50/21.81 s and
1.118/1.119/1.120 GiB, versus old baseline 21.45 s, 1.109 GiB. These are single
runs, not evidence of a speed difference. Artifact: `posting_real100_20261127/`.
The completed independent all-4,950-pair analysis also agrees exactly across
the three modes: PanGraph support 98.568738%, PanGraph coverage 95.026171%,
Jaccard 93.732824%; 134,352 blocks and block N50 459 bp. These are cross-tool
agreement values, never absolute Precision/Recall. Construction timing excludes
the separate offline comparison (239.24 s for all three candidates together).

Thus capacity starvation is **not a recall bottleneck in these tested inputs
at the frozen P=64 and shortlist settings**. Keep the mode optional and shared
as default; do not lower P or enlarge the shortlist merely to manufacture a
positive ablation. This says nothing about untested highly repetitive inputs.

The two frozen snapshot audits each sample 128 missed truth positions and
128 previously correct positions lost by the prior endpoint-enabled final
graph. Three natural capacity modes agree exactly and restore no truncated
target. On the missed strata, endpoint-enabled shadow search changes selected
direct routes from 41 to 51 (PAM3) and 14 to 18 (PAM9), without losing a sampled
old direct route. These are diagnostic sample counts, not final recall gains.

On the final-loss strata, 73/66 samples have a direct route in shared shadow
search. Endpoint-enabled shadow retains 69/62, loses 4/4, and separately gains
5/8 previously absent direct routes. Trace inspection of the eight lost direct
routes shows six where expanded sparse proposals suppress a dense gap covering
the position, one where a 129 bp gap becomes 126 bp (below the unchanged 128 bp
minimum), and one where a correct dense alignment is rejected by overlap
selection. The 131 retained direct routes are nevertheless absent from the
prior endpoint final graph: discovery alone is not final retention. This
requires further projection/selection/commit tracing, not an assumption that
all losses arise from candidate discovery or a proven implementation bug.

The gap example (`p183`, PAM3) retains an exact `129=` mapping at query
`[1495,1624)` without endpoints. A separate endpoint proposal advances coverage
to 1498; the remaining 126 bp is never searched. Do not tune `min_match` to this
case. A general follow-up is to preserve pre-extension verified candidates and
their gap-search opportunities, then let old and extended evidence compete
after collection. Preserve old CIGARs themselves: a longer realignment can
change internal columns. Such a change is **not implemented in this ablation**;
it must still pass whole-graph precision and net-recall evaluation, and must
not permanently lock old mappings.

Artifacts: `posting_snapshot_pam3_20261127/`,
`posting_snapshot_pam9_20261127/`, and
`posting_snapshot_loss_evidence_20261127.json`. All trace and shadow graphs have
the unchanged shared payload, with input/binary/source checks. Eight sampled
direct-route losses must not be extrapolated to the entire final loss set.

### Preserve evidence before endpoint selection (2026-11-27)

`--endpoint-search --preserve-evidence` adds an evidence-flow repair. This
combination is now the default; both switches were opt-in in the frozen
experiments below. `--preserve-evidence` requires endpoint search and
local/verified batch matching; it is not another sensitivity knob.
`--no-preserve-evidence` selects endpoint-only behavior, while
`--no-endpoint-search` disables both unless preservation was explicitly
requested (that contradictory combination is rejected).
The frozen **pre-promotion** experimental binary SHA256 is
`8b92013d2983be5cc4d470cb8d19eb17886319b49067385f5eec51d70055e797`.

The original terminal-guarded candidate is copied, including its CIGAR and
stored-reference edits, before endpoint search can replace it. Sparse coverage
from those original candidates defines the dense-gap schedule. Dense search
collects its original and extended alternatives without early overlap pruning.
Exact duplicate payloads are removed; different CIGARs at the same coordinates
remain distinct. Historical matches are jointly selected after collection;
within-batch proposals remain alternatives until canonical projection, direct
validation and the existing final interval selector. A stronger new candidate
can still replace an old one: this is not permanent locking of old mappings.
No new graph representation, global matching pass, acceptance threshold, seed
density, Sketch parameter, or dataset-dependent trigger is introduced.

The guarantee concerns sparse-to-dense search opportunities on a given query
snapshot. It does not promise monotone final coordinate sets, undo later
consensus changes, or preserve every outer context-halo task. Context rescue
and postcommit recheck remain disabled in this isolated biological ablation.
Mechanical integration tests additionally exercise their combined execution.

`evidence_original_candidates` counts copied pre-extension candidates;
`evidence_gap_queries/bases` records the stable-gap schedule;
`evidence_joint_candidates/duplicate_candidates` describes collection and exact
deduplication, not accepted homology. All 20 block-graph CTests pass, including
old/new CIGAR reconstruction, both orientations, matching-consensus versus
stored-reference encoding, the 129-to-126 bp scheduling discontinuity, late
weighted selection, explicit opt-out and 1/4-thread equivalence.

`evidence_ablation.py` freezes six arms: old default, new opt-out, old endpoint,
new endpoint opt-out, preserved evidence, and preserved evidence with one
thread. Both opt-out payloads exactly equal their old-binary counterparts.
Preserved 1/4-thread payloads match, and every arm independently reconstructs
every input record. Inputs, source, executable and evaluation scripts are
hashed; truth is used only by the offline evaluator. Existing ALF inputs remain
development diagnostics, not new independent final validation.

| Dataset / workflow | Final P | Final R | F1 | Build seconds (4 threads) | Peak GiB |
|---|---:|---:|---:|---:|---:|
| PAM3 / old default | 99.714250% | 94.108250% | 96.830178% | 1.92 | 0.184 |
| PAM3 / old endpoint | 99.665867% | 94.621849% | 97.078383% | 2.67 | 0.182 |
| PAM3 / preserved | 99.674587% | 94.803075% | 97.177817% | 2.76 | 0.185 |
| PAM9 / old default | 99.252052% | 70.448760% | 82.406017% | 2.49 | 0.228 |
| PAM9 / old endpoint | 99.091586% | 72.432558% | 83.690341% | 3.80 | 0.225 |
| PAM9 / preserved | 99.107236% | 72.806094% | 83.944750% | 3.93 | 0.230 |

Compared with old endpoint search, preservation improves Recall by 0.181226
and 0.373536 percentage points and slightly improves final Precision in both
datasets. Compared with the old default, Recall gains are 0.694825 and
2.357335 points. Both final Precisions exceed 99%, but PAM9 Recall remains far
below the desired 98%; this repair is useful, not a solution to the entire
recall gap. Single timings are not significance estimates.

Exact final original-coordinate set changes (deduplicated position pairs):

| Dataset / reference | Added correct | Added false | Removed correct | Removed false | Net correct |
|---|---:|---:|---:|---:|---:|
| PAM3 / old default | 609,901 | 29,937 | 150,685 | 3,617 | +459,216 |
| PAM3 / old endpoint | 208,391 | 7,308 | 88,617 | 12,406 | +119,774 |
| PAM9 / old default | 2,065,655 | 90,876 | 536,091 | 9,801 | +1,529,564 |
| PAM9 / old endpoint | 554,915 | 24,300 | 312,545 | 29,606 | +242,370 |

The baseline sparse-to-dense opportunities are actually restored: offered
dense postings return from old endpoint's 89,561/155,864 to the old default's
94,555/175,425 on PAM3/PAM9. Dense hits likewise return to 93,676/175,039.
Extra endpoint and direct-validation work remains: total alignment calls are
164,649/238,683 versus old endpoint's 156,384/220,018. This is not a new capacity
benefit. Artifacts: `evidence_pam3_b32_20261127/` and
`evidence_pam9_b32_20261127/`, including `pair_delta.json` and `complete.json`.

`evidence_stage_audit.py` follows exactly the previous 69+62 fixed sampled
positions through actual endpoint-enabled construction. Each source proposal
and target-map piece has a lineage ID. `commit_source` addresses the local
library; projected/validated/committed rows address canonical representatives.
Trace `query` owns the event; the explicit `coordinate_query` column identifies
the sequence to which its qb/qe and CIGAR refer (notably for `commit_target`).
The original pair is relocated by original-sequence coordinates, not a stale
representative ID. Traced payloads must equal the separately evaluated graph.

| Fixed sampled-pair outcome | PAM3 old / preserved | PAM9 old / preserved | Total old / preserved |
|---|---:|---:|---:|
| Present in final graph | 0 / 29 | 0 / 20 | 0 / 49 |
| Correct validation then overlap rejection | 50 / 28 | 41 / 28 | 91 / 56 |
| Direct revalidation loses the pair | 18 / 11 | 21 / 14 | 39 / 25 |
| Target base has no canonical column | 1 / 1 | 0 / 0 | 1 / 1 |
| Unexplained submission/output loss | 0 / 0 | 0 / 0 | 0 / 0 |

The old 39 revalidation cases comprise 37 failed direct alignments, one changed
or trimmed correct column, and one short-projection column-agreement rejection.
No pair in this cohort remains unclassified. Each direct route receives its
first failure; a pair with several routes is assigned the furthest surviving
route. Route counts must not be added as independent position pairs. These
131 sampled positions do not estimate whole-genome loss fractions, and this
audit does not exhaust all possible indirect paths. Keeping more proposals
recovers 49 final pairs in this fixed cohort, but substantial selection and
direct-acceptance limitations remain. No identity or edit-cap tuning was done.
Artifacts: `evidence_stage_{old,preserved}_{pam3,pam9}_20261127/`.

Read-only inspection of these actual trace graphs also checks the eight fixed
direct-search losses from the earlier snapshot audit. All eight original
dense-gap windows and correct precommit routes are restored (including the
exact old `129=` CIGAR); seven original pairs occur in the new final graph.
PAM9 `p130` still loses its final pair after direct validation, at the final
overlap selector (candidate 2, target piece 1, canonical column R333:23). Thus the
seven premature-rescue-cancellation cases are mechanically addressed, without
claiming that all restored evidence survives later decisions.

For the fixed 131-pair cohort, every failed direct-alignment route has a
proportional 5% budget at most 128: all 17/20 old PAM3/PAM9 failed-alignment
pairs, and all 10/13 remaining preserved pairs. The absolute 128 edit cap is
therefore nonbinding on these specific attempts. They fail the current
proportional-budget alignment of the projected intervals; this does not prove
those intervals are optimal, that lowering identity is safe, or that the cap
never limits other missed truth. The two other revalidation outcomes concern
changed columns/short-projection agreement. Artifact with input hashes and
per-route lengths/budgets: `evidence_opportunity_audit_20261127.json`.

The same frozen binaries were then evaluated on the unchanged 100 real records
(478,917,863 bp), with all 4,950 pairs against the existing PanGraph graph.
This is cross-tool **agreement**, not truth Precision/Recall; PanGraph was not
rebuilt. Every arm independently reconstructs all 100 records; both opt-out
payload checks also pass. Artifact: `evidence_real100_20261127/completion.json`.

| Workflow | PanGraph support | PanGraph coverage | Jaccard | Build seconds / GiB | Blocks / N50 bp |
|---|---:|---:|---:|---:|---:|
| Old default | 98.568738% | 95.026171% | 93.732824% | 22.15 / 1.116 | 134,352 / 459 |
| Old endpoint | 98.473403% | 95.216300% | 93.831254% | 27.13 / 1.115 | 131,703 / 480 |
| Preserved | 98.443451% | 95.436774% | 94.018034% | 27.52 / 1.131 | 134,098 / 477 |

Relative to old endpoint search, coverage increases 0.220474 percentage points
and Jaccard increases 0.186781 points, while support decreases 0.029951 points.
Coverage improves for 4,667 pairs but decreases for 283; the largest decline is
0.604194 points. Against old default, 4,888 pairs improve and 62 decline; the
largest decline is 5.940005 points. These comparisons do not identify which
tool is biologically correct, and aggregate gains must not hide these losses.
The preserved graph has 2,665,309 path visits versus old endpoint's 2,501,241;
preserving evidence does not guarantee lower fragmentation.

Construction includes export. Independent reconstruction takes about 7.1 s per
arm; coordinate extraction takes about 16-17 s per unique graph, and the
three-way all-pair comparison takes 248.6 s separately. These are single runs
on a shared machine, not a scalability or statistical speedup claim. The
selected endpoint-plus-preservation profile is now enabled by default, with
the opt-outs above retained. The measured benefit is positive but modest,
final truth Recall is still insufficient, and final-pair preservation is not
uniform. This default choice does not establish independent generalization or
fulfil the 98% Recall target; context rescue and postcommit recheck stay off.
