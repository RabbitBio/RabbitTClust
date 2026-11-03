# RefSeq 233 method evaluation

The experiment protocol is in [PROTOCOL.md](PROTOCOL.md). Production RabbitTClust sources are unchanged; these scripts implement the evaluation and experimental methods.

Completed results: **105 successful final measured jobs, 176 metric configurations**, plus two archived failed medoid attempts. Read the [Chinese report](../../../experiments/RabbitTClust_233_20261102/reports/REPORT_zh.md) or [measured conclusions](../../../experiments/RabbitTClust_233_20261102/reports/CONCLUSIONS_zh.md). The report includes 7 figures in PNG/PDF, raw metrics, parameter selection, seed stability, taxonomy-class diagnostics and resource records. Two native CTest cases and five Python correctness/API checks pass; `reports/integrity.json` records artifact validation.

Input: repository `233.list`, with the species/genus truth files under `/home/bigssd/zt/ref`. There are 208,753 inputs, 40,573 species, 3,488 annotated genera and 993 inputs without genus annotations. All inputs remain in clustering; missing genus labels are excluded only from genus scoring and genus-based parameter selection.

Artifacts and isolated Python environment:

```
/home/user_home/tongz/Finish/experiments/RabbitTClust_233_20261102/
```

The `data` directory contains the input audit, absolute-path manifest, native FracMinHash cache and derived comparison arrays. `runs` holds predictions, commands, resource records and console output. `reports` holds metrics and summaries; `figures` holds plots. `third_party` records the upstream pSCAN and BanditPAM source snapshots.

Main workflow, run from the RabbitTClust directory using the experiment environment's Python:

1. `prepare.py`: input and taxonomy audit, reproducible genus split.
2. Build native executables into the experiment's `build` directory, and compile `distance_kernel.cpp` into `build/libdistance233.so`. Run native CTest checks and `test_validation.py`.
3. `run_native.py`: native all-input baselines and the shared candidate graph.
4. `export_shared.py`: validate cache ordering and export comparison arrays and symmetric graph.
5. `run_followups.py`: wait for the native queue, run cached threshold sensitivity, then `run_graph.py` for full graph-method comparisons.
6. `run_extended.py`: wait for graph comparisons, then run graph recall, representative-budget experiments, local strict clustering and complete-distance subset experiments.
7. `run_final_tasks.py`: wait for the extended queue, repeat calibration-selected Leiden/Louvain settings with additional seeds and measure native input-size/thread sensitivity.
8. `common.py`: refresh completed native metrics. `analyze.py` generates selection tables, classwise diagnostics, stability and figures. `report.py` writes `reports/REPORT_zh.md`. `verify_artifacts.py` checks terminal jobs, label lengths, accession coverage, metric ranges and unchanged truth/list hashes, and records final source/environment digests.

The final optional `audit_strict.py` run (job `strict_parent_audit`) compares the native Greedy parent groups and strict refinement in the same retained-Sketch space. It found 99,908 parent violating pairs and zero after refinement, without changing any labels. Re-run aggregation after this audit to include its resources and diagnostic table.

`finalize.py` waits for the final sensitivity queue, retries any sample-medoids runs invalidated by the upstream loss-reporting/parallel API checks, and executes aggregation, source tests and artifact verification. Initial failed observations remain archived. The final medoid optimizer is serial; retained-set distance evaluation and all-genome assignment use the parallel C++ kernel.

Measured heavy jobs run serially. Controllers may wait in the background; their state is visible in `logs/followups.log` and `logs/extended.log`. Completed jobs are reused. A failed rerun's logs are archived under its `attempts` directory.

Primary metric definitions and missing/noise handling are in `common.py`. DBSCAN's output serializes noise as singleton clusters; the parser uses the declared non-noise cluster count to recover the actual noise mask. The all-input score assigns each noise object its own singleton, and assigned-only scores are also retained.

`distance_kernel.cpp` compares the actual retained hash sets exported from RabbitSketch's FracMinHash implementation. Its results are validated against Python set Jaccard, and no numerical embedding of hash identifiers is used. Farthest-first uses Jaccard distance; Mash-transformed errors are additional descriptive outputs, not a basis for claiming a metric approximation bound.

Subset and local Complete-linkage results are distinguished from global full-data clustering. SLPA hard partitions are diagnostic projections of memberships. pSCAN roles and SLPA overlap do not have independent biological truth in these taxonomy files. See the protocol for additional limits and version details.

## Build and environment

Run from the repository directory. The following uses task-specific variables and leaves the source tree free of build products:

```bash
RTC233_ROOT=/home/user_home/tongz/Finish/experiments/RabbitTClust_233_20261102
RTC233_PY="$RTC233_ROOT/venv/bin/python"
cmake -S . -B "$RTC233_ROOT/build/greedy" -DCMAKE_BUILD_TYPE=Release -DUSE_GREEDY=ON -DUSE_DBSCAN=OFF -DUSE_DEBUG=OFF -DUSE_RABBITFX=OFF -DBUILD_TESTING=ON
cmake --build "$RTC233_ROOT/build/greedy" -j 12
cmake -S . -B "$RTC233_ROOT/build/mst" -DCMAKE_BUILD_TYPE=Release -DUSE_GREEDY=OFF -DUSE_DBSCAN=OFF -DUSE_DEBUG=OFF -DUSE_RABBITFX=OFF
cmake --build "$RTC233_ROOT/build/mst" -j 12
cmake -S . -B "$RTC233_ROOT/build/dbscan" -DCMAKE_BUILD_TYPE=Release -DUSE_GREEDY=OFF -DUSE_DBSCAN=ON -DUSE_DEBUG=OFF -DUSE_RABBITFX=OFF
cmake --build "$RTC233_ROOT/build/dbscan" -j 12
g++ -O3 -std=c++17 -march=native -fopenmp -shared -fPIC benchmark/233_evaluation/distance_kernel.cpp -o "$RTC233_ROOT/build/libdistance233.so"
ctest --test-dir "$RTC233_ROOT/build/greedy" --output-on-failure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$RTC233_PY" benchmark/233_evaluation/test_validation.py
```

The experiment venv fixes NumPy/pandas/SciPy/scikit-learn ABI conflicts in the shared Conda environment. Exact package and upstream repository versions are in `reports/reproducibility.json`; installed wheels include NumPy 1.26.4, pandas 2.2.3, SciPy 1.14.1, scikit-learn 1.6.1, matplotlib 3.9.4, numba 0.61.2, igraph 1.0.0, BanditPAM 6.0.2 and markov-clustering 0.0.6.dev0. pSCAN is the compiled official C++ implementation under `third_party/pSCAN`.

Final aggregation (after all queues finish):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$RTC233_PY" benchmark/233_evaluation/common.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$RTC233_PY" benchmark/233_evaluation/analyze.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$RTC233_PY" benchmark/233_evaluation/report.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$RTC233_PY" benchmark/233_evaluation/verify_artifacts.py
```

Controllers skip successful jobs. To reproduce from scratch, use a separate artifact root by changing the explicit ROOT constants in `common.py`, `run_native.py`, `prepare.py`, and `export_shared.py`; do not delete existing observations. Output `.labels.npy` rows follow `data/manifest.tsv`, except subset labels follow the corresponding `runs/subset_*/ids.npy` selection. A job may produce several parameter outputs; use `source_job` to avoid counting shared resources multiple times.
