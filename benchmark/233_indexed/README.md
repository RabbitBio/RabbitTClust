# 倒排索引代表选择与局部严格聚类

这两个原生命令共用 RabbitSketch FracMinHash 构建与缓存格式 `RTCFMH01`。算法、审计和本目录的实验脚本均不分配距离矩阵。233 输入及真值沿用 `../233_evaluation`，新结果写入仓库外的 `../experiments/RabbitTClust_233_indexed_20261103`（相对于仓库根目录）。

## 构建和运行

```bash
cmake -S . -B build-indexed -DCMAKE_BUILD_TYPE=Release -DUSE_DEBUG=OFF
cmake --build build-indexed -j12 --target clust-budget clust-strict indexed-clustering-test
ctest --test-dir build-indexed -R indexed-clustering-test --output-on-failure

# 从全部输入基因组中选择 200 个真实代表；同时保存共享 Sketch。
build-indexed/clust-budget -l -i 233.list -K 200 \
  -k 20 --scaled 10000 -t 64 --save-sketch 233.fmh -o budget200

# 可选：显式限制为 4000 个候选，再从中选择 200 个代表。
build-indexed/clust-budget --load-sketch 233.fmh -K 200 --candidates 4000 \
  --candidate-policy uniform --selection-seed 42 -t 64 -o budget200_m4000

# 对低频的、由序列关系定义的粗簇增加权重；不读取 taxonomy。
build-indexed/clust-budget --load-sketch 233.fmh -K 200 \
  --balance 0.5 --selection-seed 42 -t 64 -o budget200_balanced

# 自动构建 Greedy 父簇，然后保证每个输出簇的 Sketch 直径 <= 0.05。
build-indexed/clust-strict --load-sketch 233.fmh -d 0.05 \
  --parent-distance 0.05 -t 64 -o strict005

# 也可直接细分已有的 RabbitTClust Greedy/MST 输出。
build-indexed/clust-strict --load-sketch 233.fmh \
  --parents existing.clusters -d 0.05 -t 64 -o strict_existing
```

`--parents` 要求全部输入恰好出现一次，文件路径或序列名与 Sketch 缓存匹配。缓存加载时以缓存头中的 k、scaled、哈希种子和对象类型为准。默认 k=20、scaled=10000、哈希种子=42、最小长度=10000；空 Sketch 会报错，不能无声当作距离为零。`-l` 表示每个 FASTA 文件是一个对象，不带 `-l` 表示文件中的每条序列是一个对象。

## 预算选择的含义

默认 `--method facility` 以真实输入对象为候选，在候选池中做惰性贪心选择，最大化：

\[
\sum_{i=1}^{N} w_i\max_{r\in R} J(S_i,S_r),\qquad |R|=K.
\]

`J` 是实际保留哈希集合的 Jaccard，相当于最小化加权平均 Jaccard 距离。每次增益在**全体 N 个对象**上计算。默认全部输入均可成为代表，等价于 `--candidates 0`；不抽样，固定 Sketch 下不受 `--selection-seed` 影响。显式 `--candidates M`（M>0）才将候选池限制为 min(M,N)，有效候选数必须不小于 K；`--candidate-list` 优先于该限制。它不是完整 PAM 交换优化，也不声称得到全局最优解。未共享任何保留哈希的相似度为零，不是稀疏图里的“未知边”。

`--balance α` 的权重为 `(1-α)+α N/(G |parent(i)|)`；父簇由同一 Sketch 的 Greedy 定义，G 是父簇数。α=0 表示按输入数量加权。在默认全候选模式中，α 只改变目标权重。只有限制候选数量且使用 `--candidate-policy auto` 时，α>0 才同时决定粗簇候选采样比例；此时不能把全部差异归因于权重。显式候选策略可分离这两个因素，见 [方法说明](../233_methods/METHODS_zh.md)。输出的平均距离、覆盖率和分类多样性需要一起看。α 不直接利用物种/属标签。

`--method farthest` 实现保留集合 Jaccard 距离上的最远点选择；`--method random` 是相同预算的随机对照。两者也通过完整倒排表维护全量最近代表距离。预算模式始终给每个对象一个归属，但不承诺所有对象距代表小于某个阈值；零重叠对象也会有一个任意的等距归属。选出的 K 个对象各自保留自己的组，保证输出 K 个非空代表组。

Facility Location 默认使用哈希聚合上界延迟首次精确评分，以1、4、16、64、128的自适应批量刷新候选，并复用同轮已计算的代表查询。完全相同的候选 Sketch 共享评分；支持 AVX-512 的构建使用向量化完整倒排计数。`--lazy-batch` 控制最大批量，`--progress` 显示进度；`--eager-init`、`--fixed-lazy-batch`、`--no-query-reuse`、`--scalar-counting`、`--no-sketch-dedup` 用于配对核查。详见 [优化说明](../233_methods/FACILITY_OPTIMIZATION_zh.md)。

## 局部严格一致性的含义

`clust-strict` 是固定父簇内、确定性顺序的 first-fit 直径约束细分，**不是全局 complete linkage**。不跨父簇合并，也不承诺最少簇数或最优层次树。

Mash 阈值 τ 换算为 `Jmin=exp(-kτ)/(2-exp(-kτ))`。最终每个输出簇内所有成员的实际保留集合 Jaccard 至少为 Jmin。这是 **Sketch 空间的确定性约束**，不是对真实 ANI 的保证；只将 Jaccard 变换成 Mash 标度进行输出，三角证明使用的是集合 Jaccard 距离。

代码采用三层检查：

1. 代表半径给出 `d(x,r)+max_y d(y,r)` 上界，能证明安全时接受。
2. 每簇分成最多 64 个成员的块。设公共哈希交集为 I，成员最大 Sketch 大小为 M，则任一块成员 y 都满足 `J(x,y) >= |Sx∩I|/(|Sx|+M-|Sx∩I|)`。这个下界达到 Jmin 时整块通过。
3. 对未获证明的块，通过该块的完整倒排表计算精确交集计数；遇到首个不合格成员即拒绝。不会把未检索到的成员当作合格成员。

这些证书只跳过已证明安全的检查。`--no-certificates` 用于核对关闭证书后的相同划分；代表顺序可能因整簇证书捷径而变化。`--no-size-pruning` 提供大小界剪枝对照。

## 复用的计算优化

复用 MST/Greedy 的完整倒排计数、线程私有的 epoch/count/touched 数组、只访问命中候选、大小界和最小公共哈希数过滤、Jaccard 比较代替反复求 log。额外使用固定候选的惰性增益上界、确定性批量 Greedy、局部倒排分块、代表半径和公共哈希证书。无需修改现有 KSSD MST/Greedy 路径，也不把 KSSD 的哈希索引与 FracMinHash 缓存混用。

完整预算索引的空间与哈希数/倒排项数成正比；每线程有 O(N) 的计数工作区。严格模式的临时结构按父簇/块组织。最坏情况下仍可能执行大量成对检查；不能把这些剪枝说成任意数据上都有近线性保证。

## 输出与复现实验

本目录保存的是此前候选池为 4000 的实验协议和结果；`run.py` 显式固定该数量。当前程序默认已改为全候选，复现历史实验时须保留其候选数量参数，不能把旧计时当作全候选性能。

`-o prefix` 生成 RabbitTClust 标准分组文件；并生成 `.members.tsv`、`.representatives.list`、`.representatives.tsv`、`.summary.tsv`。预算模式另有 `.candidates.tsv` 和逐轮 `.gains.tsv`，Facility Location 还输出 `.progress.tsv` 阶段计数；严格模式另有 `.parents` 和 `.witnesses.tsv`。witness 是不满足阈值的具体成员对，每个父簇最多保存 16 个，仅用于案例定位，不能从其条数估计总违规数。

`summary.tsv` 记录倒排访问量、精确检查量、剪枝计数和各阶段耗时。峰值 RSS 和命令墙钟时间由实验 runner 的 GNU time 独立记录。代表输出第一行就是该组实际选中的代表。

倒排访问/证书计数针对预算选择或严格细分阶段，自动 Greedy 父簇的成本另外计入 `parent_seconds`。这些计数是实际操作次数，可能包含重复访问，不能视作全库不同成员对的数量。

```bash
# 使用前一阶段的隔离 Python 环境，避免系统 NumPy ABI 冲突。
PY=../experiments/RabbitTClust_233_20261102/venv/bin/python
$PY benchmark/233_indexed/test_cli.py
$PY benchmark/233_indexed/run.py smoke
$PY benchmark/233_indexed/run.py full
$PY benchmark/233_indexed/run.py budget
$PY benchmark/233_indexed/run.py strict
$PY benchmark/233_indexed/run.py ablation
$PY benchmark/233_indexed/score.py
$PY benchmark/233_indexed/audit.py strict strict_cached_d005
$PY benchmark/233_indexed/audit.py budget budget_cached_k200_a0_s42
$PY benchmark/233_indexed/cases.py prepare
$PY benchmark/233_indexed/cases.py run
$PY benchmark/233_indexed/bridge_mapping.py
$PY benchmark/233_indexed/audit.py legacy_complete old_local_complete
$PY benchmark/233_indexed/audit.py budget budget_cached_k200_a05_s42
$PY benchmark/233_indexed/audit.py budget budget_cached_k1000_a0_s42
$PY benchmark/233_indexed/audit.py strict strict_cached_d003
$PY benchmark/233_indexed/audit.py strict strict_cached_d008
$PY benchmark/233_indexed/audit.py strict strict_kssd_parents
$PY benchmark/233_indexed/report.py
$PY benchmark/233_indexed/verify.py
```

重任务应串行运行。`audit.py` 用独立双指针交集代码穷举父簇成员对和全部代表分配，不建立距离矩阵。标签只在 `score.py` 和案例注释中读取。FastANI 面板先固定再计算，输出两个方向的 ANI 与 query alignment fraction；无输出保留为缺失值。其含义依据 [FastANI 官方说明](https://github.com/ParBLiSS/FastANI)。
