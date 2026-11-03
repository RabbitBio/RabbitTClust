# 第5章：四类任务、方法证明与创新边界

本章依托 RabbitSketch 的集合 Sketch 构建与比较能力，在 RabbitTClust 应用层研究不同输出约束下的计算组织。三章研究主线仍是 RabbitSketch 核心库、RabbitBin 分桶应用、RabbitTClust 聚类应用。新增两种模式不单独扩成第四个研究章。

## 1. 四种任务及其名称

| 模式 | 输入与目标 | 不自动保证的性质 |
| --- | --- | --- |
| 原 Greedy | 给定距离阈值，快速将对象分配给合适代表 | 固定代表数、任意非代表成员对满足阈值 |
| 原 MST | 保存单链接层次结构，用于多阈值切分和增量维护 | 簇直径受阈值约束 |
| 新预算模式 | 固定 K，在候选池 C 内用惰性贪心优化 Facility Location | 最差覆盖最优、所有稀有分类群必被保留 |
| 新严格模式 | 父簇内 First-Fit，将成员划分成满足全部成对阈值的子簇 | 全局最少簇数、与 Complete-linkage 相同、顺序无关 |

建议论文名为“面向固定代表预算的 Sketch 次模优化方法”和“面向严格一致性要求的 Sketch 局部直径约束方法”。实现中仍明确写出 Facility Location / lazy greedy 与 First-Fit，避免把经典方法换名后当作发明。

## 2. 预算代表选择的数学对象

令 X 为全部 N 个基因组，S_x 为经过相同哈希、缩放参数保留的非空哈希集合，C⊆X 为冻结的候选代表池，w_x≥0 为选择前固定的权重。定义

\[
J(x,r)=\frac{|S_x\cap S_r|}{|S_x\cup S_r|},\quad
b_x(R)=\max_{r\in R}J(x,r),\quad b_x(\varnothing)=0,
\]

\[
F(R)=\sum_{x\in X}w_x b_x(R),\qquad R\subseteq C,\quad |R|\le K.
\]

当前默认 **C=X**：全部输入均可成为代表，等价于 `--candidates 0`。只有显式限制候选数量或提供 `--candidate-list` 时才缩小候选集合。无论候选数量多少，增益始终在全体 X 上计算。

默认 w_x=1；可选无标签父簇均衡权重为

\[
w_x=1-\alpha+\alpha\frac{N}{G|P(x)|},\quad 0\le\alpha\le1.
\]

P(x) 是 Sketch Greedy 父簇，G 是父簇数量，权重和 W=N。它均衡的是算法父簇，不能称为真实物种均衡。父簇是预先固定的，因此不会破坏以下次模性质。分类真值只用于结果评价。

### 命题1：单调性、次模性与候选池内的近似保证

添加候选 c 的边际增益为

\[
\Delta(c\mid R)=\sum_x w_x\max(0,J(x,c)-b_x(R)).
\]

各项非负，故 F 单调。若 A⊆B，则 b_x(A)≤b_x(B)，逐项得到 Δ(c|A)≥Δ(c|B)，故 F 次模，且 F(∅)=0。每步选最大真实边际增益的经典贪心满足

\[
F(R_K)\ge\left[1-\left(1-\frac1K\right)^K\right]\mathrm{OPT}(C,K)
\ge(1-1/e)\mathrm{OPT}(C,K).
\]

这是经典基数约束定理，比较对象为**同一候选池**上的最优 K 子集。当前默认 C=X，因此比较对象为全体输入上的最优 K 子集，但贪心结果仍不保证达到该最优值；显式限制候选后，保证相应限定于缩小的候选池。[Nemhauser、Wolsey、Fisher，1978](https://link.springer.com/article/10.1007/BF01588971)

惰性队列存储旧边际增益；次模性使其成为当前增益的上界。实现并行刷新一批候选，但仅在堆顶的时间戳等于当前轮次时选择，保持上述贪心语义。这类加速源于既有研究。[Minoux，Accelerated greedy algorithms](https://link.springer.com/chapter/10.1007/BFb0006528) 该论证针对精确算术；代码使用 double，并通过独立集合运算和多线程/批大小消融验证，没有宣称机器浮点计算的形式化认证。

Facility Location 及缓存最近代表、惰性求值已有用于蛋白序列代表选择的研究，不属于本工作的原始算法贡献。[Libbrecht、Bilmes、Noble，2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5835207/)

### 命题2：平均距离与候选覆盖上限

对 d_J=1-J，有

\[
\frac1W\sum_xw_x\min_{r\in R}d_J(x,r)=1-\frac{F(R)}W.
\]

因此最大化 F 等价于最小化加权平均最近代表 **Jaccard 距离**。不等价于平均 Mash 距离最小，也不意味着真实 ANI 或进化距离最优。

初始化每个候选增益时，额外累计每对象的最大候选相似度

\[
u_x=\max_{c\in C}J(x,c).
\]

任何 R⊆C 都满足 b_x(R)≤u_x，故 F(R)≤F(C)=Σw_xu_x。如果 u_x<j_τ，那么无论如何选 K 个候选，x 都无法在该阈值下被覆盖。这个量把“候选池已丢失的覆盖”和“预算/选择后尚未覆盖”区分开；F(C) 是宽松上限，不是 OPT(C,K)。

实现复用原有 M 次初始化查询，将每线程的 O(N) 最大值数组做归约，**不增加倒排查询次数，不保存 M×N 相似度**。`--pool-coverage` 显式开启诊断，实际耗时与内存开销在实验中报告。

可选的标准误差推导：若候选池在保留集合的 d_J 度量下构成 ε 覆盖，即每个 x 存在 c∈C 使 d_J(x,c)≤ε，则将全体最优解中的代表逐一映射到 C，利用三角不等式得 OPT(C,K)≥OPT(X,K)−Wε。该结果只是常规度量推论；当零交集导致 ε=1 时几乎不给有效信息，不作为大规模数据质量的强保证或新定理贡献。

### 候选生成与权重必须分开实验

默认全候选直接使用全部输入 ID，跳过随机抽样；固定 Sketch 下，`--selection-seed` 和候选抽样策略不改变结果。以下抽样策略仅在 `0<M<N` 且未提供固定候选列表时生效。

| 参数 | 明确语义 |
| --- | --- |
| `--candidates 0`（默认） | 全部 N 个输入均为候选 |
| `--candidates M`（M>0） | 候选数为 min(M,N)，不得少于 K |
| `--candidate-policy uniform` | 对全部对象均匀无放回抽样 |
| `mixed --candidate-mix .5` | 先从打乱的父簇中各抽一个随机成员，最多占 M 的一半；其余均匀补齐 |
| `stratified` | 尽量从不同父簇各抽一个随机成员；超过父簇数后均匀补齐 |
| `representatives` | 尽量取不同父簇的原 Greedy 代表；其余均匀补齐 |
| `--candidate-list paths.list` | 冻结候选集合，用于权重的配对实验 |
| `--balance alpha` | 定义目标权重；全候选、固定候选或显式候选策略下不改变候选池 |
| `--candidate-policy auto` | 限制候选时兼容旧行为：alpha 同时决定混合候选比例；不适合用于分离两种效应 |

这些是对照策略，尚不构成新的候选算法。下一步是否提出新策略，应由候选上限、稀有群体损失和计算量的实测结果决定。

## 3. 局部 First-Fit 的约束与安全证明

给定父簇划分 P 和阈值 τ，输出的每个簇 C_i 必须包含于某个父簇，并满足

\[
\forall x,y\in C_i:\quad J(x,y)\ge j_\tau.
\]

实现使用 Mash 形式的单调变换 D(J)=−ln(2J/(1+J))/k，并在零交集等极端情形将结果截断至1。对 0≤τ<1，阈值等价于

\[
j_\tau=\frac{e^{-k\tau}}{2-e^{-k\tau}},\qquad \delta_\tau=1-j_\tau.
\]

Mash 的公式是距离估计模型；这里把它应用到相同参数的保留集合 Jaccard。它并不把估计值变成真实 ANI。[Mash 官方距离说明](https://mash.readthedocs.io/en/latest/distances.html)

**度量空间固定为保留集合的 d_J=1−J。** 三角不等式在这个空间成立；没有直接假设 Mash 非线性变换后的距离也满足相同的界。[Kosub，Jaccard 三角不等式证明](https://arxiv.org/abs/1612.02696)

### 命题3：代表半径证书

对已形成簇 C，取实际中心 r∈C，保存精确半径 ρ_C=max_{y∈C}d_J(r,y)。若

\[
d_J(x,r)+\rho_C\le\delta_\tau,
\]

则对任意 y∈C，d_J(x,y)≤d_J(x,r)+d_J(r,y)≤δ_τ，允许直接加入 x。整父簇满足 2ρ≤δ_τ 时同理可直接保留。

代码对加法界使用保守的 1e−13 裕量，边界情况退回检查；外部读入父簇时不信任文件中的代表半径。证书不改变 First-Fit 的尝试顺序。

### 命题4：分块交集证书

每个子簇划成最多64个成员的块 B。保存

\[
I_B=\bigcap_{y\in B}S_y,\quad M_B=\max_{y\in B}|S_y|,
\quad c=|S_x\cap I_B|.
\]

因为 I_B⊆S_y，所以 |S_x∩S_y|≥c，且 |S_y|≤M_B。分式对交集大小单调递增、对成员大小单调递减，于是

\[
J(x,y)\ge\frac{c}{|S_x|+M_B-c}\quad\text{对全部 }y\in B.
\]

下界达到 j_τ 时，一次集合交集便可认证整块成员；否则查询该块的完整倒排表，恢复真实交集计数，逐成员核查。一旦某对失败立即停止尝试当前簇。若所有块都通过，则加入第一个兼容簇；否则新建簇。

块交集是精确集合交集，不是 Bloom filter 或近似签名，也不假设该块成员共享同样数量的哈希。共同核心可能很小或为空，此时证书自然失效并退回完整核查。

### 大小界与正确性归纳

对 a=|S_x|、b=|S_y|，J≤min(a,b)/max(a,b)。大小上界小于 j_τ 时可安全拒绝；对具体交集计数 c，条件等价于 c(1+j_τ)≥j_τ(a+b)。

初始单成员簇显然满足约束。每次加入只在半径/块证书成立或全部必要真实成员对检查通过时发生，归纳得到全部输出簇满足约束。倒排表完整保留全部哈希 posting；没有共同 posting 的两个保留集合交集为零，不能把有截断的候选图当作同样的证明依据。

以上证明针对精确算术中的指定保留集合空间。实现使用double，半径证书采用保守裕量，并用独立双精度核查验证输出；尚未进行有向舍入或形式化机器精度证明。它不自动证明原始完整 k-mer 集合、ANI、组装完整度或污染度满足条件。独立 FastANI 核查是补充生物学证据，与 Sketch 约束证明分开报告。

### 顺序与父簇造成的限制

四种 `--order` 均保留同一选定 anchor 为首成员，仅改变后续顺序：anchor 相似度降序、输入 ID、Sketch 大小降序、随机。结果仍依赖 anchor 选择、处理顺序和父簇。一个父簇拆出两个相互兼容子簇，或两个父簇之间存在兼容成员，也不会在此模式中重新合并。因此只声称局部可行划分，不声称最少簇数或全局 Complete-linkage 等价。

## 4. 按实际实现说明复杂度

令 H=Σ|S_x|，U 为不同保留哈希数，M=|C|，T 为线程数，P(c)=Σ_{h∈S_c}df(h) 为查询 c 访问的 posting 总数。

**预算模式。** 完整 CSR 倒排索引的期望构建工作量 O(H+U)，一次查询约 O(|S_c|+P(c)+touched(c))。除构建候选父簇的成本外，总选择工作量由 M 次初始化、Q 次惰性刷新、K 次接受更新及堆操作组成：

\[
O\!\left(H+U+T_{\rm parents}+T_{\rm candidates}
+\sum_{c\in\text{queried}}[|S_c|+P(c)+touched(c)]
+(M+Q+K)\log M\right).
\]

这里 T_parents、T_candidates 表示相应工作量，而非线程数。最坏 Q 可达 O(KM)，惰性刷新没有无条件近线性保证。索引、输入和线程工作区的空间为 O(H+U+TN+M)；候选上限诊断再增加同阶 O(TN) 临时空间，不是 M×N 距离表。

大小剪枝在当前实现中发生于 posting 遍历内部，减少计数更新和部分除法，**不跳过整条 posting 列表**。必须同时报告 posting visits、size skips 与耗时；前轮233单次消融中关掉预算大小剪枝反而更快，不能以跳过次数替代真实加速证据。

**严格模式。** 另计父簇 Greedy 阶段。对大小 n_p 的父簇，anchor 查询、排序和局部索引在检查前发生。即使采用证书，最坏仍可能核查 O(Σ_p n_p²) 成员对；用最大 Sketch 大小 ℓ 表示时，保守工作量可写成 O(Σ_p n_p²ℓ)，另加父簇阶段与索引/排序成本。局部完整索引、块索引及共同核心按保留哈希量组织，不存 n_p² 距离。并行按父簇调度，单个大父簇可能限制64线程收益。

证书贡献应由“相同输出下省下多少真实成员核查、访问多少 posting、实际时间减少多少”证明，而非宣称线性复杂度。

## 5. 已有证据、新增验证与尚缺证据

前轮完整233实验记录在 [完整报告](../../../experiments/RabbitTClust_233_indexed_20261103/reports/REPORT_zh.md) 和 [桥接案例](../../../experiments/RabbitTClust_233_indexed_20261103/reports/Bifidobacterium_case_zh.md)。其中严格模式消除了45,134个 Sketch 超阈值父簇成员对，但同时拆开1,252,717个原本满足阈值的成员对；这个代价必须与零违例一起报告，不能只展示前者。

新增验证按 [预先固定的协议](PROTOCOL.md) 执行，结果见 [方法补充报告](../../../experiments/RabbitTClust_233_methods_20261103/reports/REPORT_zh.md)。新测试只回答候选/权重可分离、候选覆盖上限、顺序敏感性和局部父簇限制，不把内部同数据消融称为外部泛化验证。

| 可采用的贡献表述 | 当前依据 | 仍需谨慎的范围 |
| --- | --- | --- |
| 将固定预算目标接入完整 Sketch 倒排计算，避免距离矩阵 | 全体目标的直接 oracle、运行/内存及增益计数 | 不能声称发明 Facility Location 或首次选代表 |
| 复用初始化查询测量候选池覆盖上限，定位候选遗漏 | 数学上界、独立集合 oracle、逐对象输出 | 诊断机制的原创性需进一步相关工作检索 |
| 将半径与块交集证书结合局部倒排表，实现严格 First-Fit 核查 | 安全证明、关闭证书一致性、全量成对审计 | 不声称发明 Jaccard 界，也不保证最少簇或真实 ANI |
| 区分普通代表分配与全部成员对一致性，发现异常关系候选 | 233分裂案例和双向 FastANI/覆盖片段证据 | 不据此直接断言污染、重组或组装错误 |

能否上升为独立方法创新，要由更全面的相关工作比较、不同数据发布/对象上的验证和实质技术差异共同支持；已经跑通的模式和正确的证明不能代替新颖性审查。

### 与已有方法的比较应具体到计算对象

- **已有序列代表次模优化。** Repset已将Facility Location用于蛋白代表选择，并支持不同目标。应比较序列对象、相似度定义和增益计算路径，不将“生物序列＋次模选择”作为空白领域。[原始论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5835207/)
- **已有稀疏/分阶段次模优化。** MultGreed研究降低函数求值与存储代价的替代目标，包含近邻图思路；submodlib提供dense/sparse/clustered Facility Location。因而“不用密集矩阵”本身不足以断言首次。当前实现的可核查区别是：在冻结候选池上用完整哈希倒排表恢复需要的真实交集，保留全体对象的原始Sketch目标，不通过删去非近邻相似度来定义替代目标。是否具有更优时间—内存折中仍需相同目标下的对照。[Wei等，2014](https://proceedings.mlr.press/v32/wei14.html)、[submodlib官方说明](https://submodlib.readthedocs.io/en/latest/functions/facilityLocation.html)
- **已有大规模代表基因组工具。** skDER围绕ANI/AF约束去冗余，CiDDER围绕编码基因内容覆盖选择代表。论文应承认这些任务已有工具，并明确固定K、保留集合Jaccard及本实现的约束范围；没有本轮实测就不声称优于它们。[Salamzade等，2025](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.001438)

这是一轮针对性相关工作核查，不是系统综述，也没有据此认定块交集证书组合或候选诊断为全球首创。

## 6. 可复现实验入口

```bash
# 默认从全部输入中选择 200 个代表
./clust-budget --load-sketch full.fmh -K 200 -t 64 -o budget_all

# 独立控制候选池与目标权重，记录候选覆盖上限
./clust-budget --load-sketch full.fmh -K 200 --candidates 4000 \
  --candidate-policy mixed --candidate-mix .5 --balance 0 \
  --pool-coverage -t 64 -o budget

# 冻结候选路径后只改变权重
./clust-budget --load-sketch full.fmh -K 200 --candidate-list candidates.list \
  --balance .5 --pool-coverage -t 64 -o weighted

# 固定父簇和 anchor，改变后续顺序
./clust-strict --load-sketch full.fmh --parents baseline.parents \
  -d .05 --order random --order-seed 42 -t 64 -o strict_random
```

默认候选数已从 4000 改为全部输入。复现此前的受限候选实验须显式指定 `--candidates 4000`；历史实验数据和对应二进制保持原样。研究候选抽样时建议使用显式策略，避免 `auto` 的历史耦合。输出的 `.pool_coverage.tsv` 按 node_id 给出候选最大 J 与已选代表最大 J；每任务同时保留参数、源文件和二进制摘要、时间及峰值内存。
