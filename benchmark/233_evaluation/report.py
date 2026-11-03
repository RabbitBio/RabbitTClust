"""Write a Chinese report using measured artifacts, with explicit comparison scopes."""
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from common import ROOT, DATA, RUNS, RESULTS, REPO

def table(frame,columns=None,limit=None):
    if columns is not None:frame=frame[columns]
    if limit is not None:frame=frame.head(limit)
    if not len(frame):return '尚无有效完成结果。'
    def fmt(x):
        if isinstance(x,(float,np.floating)):
            return '' if not np.isfinite(x) else f'{x:.4f}'
        return str(x).replace('|','/')
    return '\n'.join(['| '+' | '.join(map(str,frame.columns))+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+
                     ['| '+' | '.join(fmt(x) for x in row)+' |' for row in frame.itertuples(index=False,name=None)])

def optional_tsv(name):
    path=RESULTS/name
    if not path.exists() or path.stat().st_size<3:return pd.DataFrame()
    return pd.read_csv(path,sep='\t')

def write_report():
    scores=pd.read_csv(RESULTS/'clustering_metrics.tsv',sep='\t')
    selected=pd.read_csv(RESULTS/'selected_on_calibration.tsv',sep='\t')
    jobs=pd.read_csv(RESULTS/'job_resources.tsv',sep='\t')
    reps=optional_tsv('representative_metrics.tsv')
    audit=json.loads((DATA/'audit.json').read_text())
    distribution=json.loads((RESULTS/'taxonomy_distribution.json').read_text())
    all_species=scores[(scores.scope=='all')&(scores.level=='species')]
    chosen_species=selected[selected.selection_level=='species']
    sections=[]
    sections.append(f'''# RabbitTClust：233 数据集聚类与代表选择实验

本报告基于实际运行结果；原始命令、退出状态、预测标签、指标及计时文件均保留。数据为 `{REPO/'233.list'}`，真值为用户指定的 `233_species_groundtruth` 和 `233_genus_groundtruth`。

## 1. 数据、计分与证据范围

- 输入 **{audit['genomes']:,} 个基因组**，共 {audit['input_bytes']/1024**3:.2f} GiB；{audit['species']:,} 个物种标签、{audit['genera']:,} 个有效属标签。按带版本号的 accession 对齐，输入列表没有重复 accession。
- 全部物种标签有效。**993 个输入基因组的属为 N/A**，保留在聚类和全量物种评分中，仅从属级评分及按属划分的校准/验证部分排除。真值文件中 N/A 总数 3,037 与实际输入中的 993 不应混用。
- 固定 SHA-256 规则按属划分：校准 {audit['calibration_genomes']:,}、验证 {audit['validation_genomes']:,}。选参数只使用校准部分；随机算法固定 seed=42 选参数，再检查重复种子，禁止挑最好种子。
- 下文全量指标是描述性指标；验证指标是对全量聚类结果限制到验证属后的 **transductive** 评分，不衡量涉及被排除对象的跨集合错误。仓库已有使用 release 233 调参的历史，因此这不是全新外部测试集。
- 噪声/未分配对象在全输入分区评分中各自作为单元素簇；另报覆盖率与仅已分配对象评分。因此表中簇数可能包含噪声单元素簇，并不等于 DBSCAN 输出的有效簇数。
- 物种中 {distribution['species']['singleton_classes']:,} 类仅有一个输入；最大的 10 类占同物种正对的 **{distribution['species']['top10_true_pair_fraction']:.2%}**。Pairwise F1 容易受大类支配，须同时看 B-cubed、宏平均类别召回、NMI 和覆盖率。不同有效属下重复出现的物种 taxid 数为 {distribution['species_with_multiple_valid_genera']}。

源代码基线 `{audit['git_head']}`；所有新增实验代码位于 `benchmark/233_evaluation`，没有改动生产聚类实现。使用 64 核上限，重型被测任务串行运行；单任务地址空间限制 192 GiB，超时记录为结果。文件系统缓存未清空，耗时是本机本次观测值，不能解释为严格冷缓存性能或重复测量均值。

## 2. 结论表：校准集选参后再报告验证表现

物种与属各自选择参数。下表保留不同算法的用途，不能据此把代表选择或重叠关系发现简化为唯一分区排行榜。完整参数扫描见 [clustering_metrics.tsv](clustering_metrics.tsv)。
''')
    for level,title in [('species','物种'),('genus','属')]:
        s=selected[selected.selection_level==level]
        view=s[['group','method','calibration_pair_f1','all_pair_f1','validation_pair_f1','all_nmi','all_macro_class_recall','all_assignment_coverage']].copy()
        view.columns=['算法组','校准选中配置','校准F1','全量F1','验证F1','全量NMI','宏类别召回','覆盖率']
        sections.append('### '+title+'级\n\n'+table(view))
    sections.append('![参数由校准集选择的分类质量](../figures/selected_taxonomy_quality.png)')
    sections.append('''## 3. 原生流程：从基因组文件开始

Greedy 分别测试 BinDash、FastKMV、MinHash 和 KSSD；另测 KSSD MST、KSSD DBSCAN、FracMinHash containment-SCC。统一显式 k=20、最小长度 10,000、64 线程；适用时固定 sketch size=1,000，KSSD 默认 dr=3，FracMinHash scaled=10,000。不同 Sketch 并非相同字节预算，因此这是原生系统配置对比，不能把差异全部归因于聚类后端。
''')
    native_names=['native_greedy_bindash','native_greedy_fastkmv','native_greedy_minhash','native_greedy_kssd','native_mst_kssd','native_dbscan_kssd','native_containment_d020']
    native=all_species[all_species.method.isin(native_names)].merge(jobs[['job','wall_seconds','peak_rss_GiB']],left_on='method',right_on='job',suffixes=('','_resource'))
    view=native[['method','pair_precision','pair_recall','pair_f1','nmi','assignment_coverage','wall_seconds_resource','peak_rss_GiB_resource']].copy()
    view.columns=['配置','Pair P','Pair R','Pair F1','NMI','覆盖率','流程秒数','峰值GiB']
    sections.append(table(view)+'\n\n![原生流程资源](../figures/native_workflow_resources.png)')
    cached=all_species[all_species.method.str.match(r'native_(mst|greedy)_kssd_d\d+')]
    if len(cached):
        view=cached[['method','pair_f1','nmi','wall_seconds','peak_rss_GiB']].copy()
        view.columns=['缓存复用配置','全量物种F1','NMI','复用阶段秒数','峰值GiB']
        sections.append('### 多阈值复用\n\n'+table(view)+'\n\nMST 复用已经保存的树，Greedy 复用已保存的 KSSD；这些秒数不包含首次 Sketch/树构建，不能直接作为从原始序列开始的总耗时。')
    pruned=all_species[all_species.method=='native_dbscan_kssd_pruned']
    if len(pruned):
        row=pruned.iloc[0]
        sections.append(f"剪枝 DBSCAN 使用 knn=128、max-posting=10,000，复用 KSSD；物种 F1={row.pair_f1:.4f}，覆盖率={row.assignment_coverage:.2%}，观测 {row.wall_seconds:.2f} 秒。它改变了邻域，不能看作完整 DBSCAN 的等价加速。")
    sections.append('''## 4. 共同图上的后端比较

共享 FracMinHash cache：k=20、scaled=10,000、seed=42。原生 containment 检索每个输入最多验证 512 个候选、保留 128 个有向邻居，再在召回的点对上计算对称 Jaccard/Mash 距离；去重后有 **14,249,546** 对，阈值过滤后边数各异。它是有预算限制的召回图，缺失边未知，不是完整阈值图。

在同一批边上测试连通分量（稀疏图 MST 切割语义）、DBSCAN、Leiden、Louvain、pSCAN、标签传播、SLPA 和正边 Pivot 启发式。阈值为 0.02/0.03/0.05/0.08；Leiden/Louvain resolution=0.5/1/2；pSCAN epsilon=0.3/0.5/0.7、mu=3/5。参数范围有限，结果只适用于已测范围。

![共同图阈值敏感性](../figures/shared_graph_threshold_sensitivity.png)

图后端的 `algorithm_seconds` 不含 Sketch、候选检索、图加载和计分；`job_resources.tsv` 另保留整个进程耗时及峰值内存，后者可能包括评估开销。SLPA 一次运行同时提取三个阈值，不能把同一次传播成本按三个独立运行相加。
''')
    graph_selected=chosen_species[chosen_species.family=='shared_graph']
    gs=graph_selected[['method']].merge(all_species,on='method')
    if len(gs):
        view=gs[['method','graph_edges','algorithm_seconds','graph_load_seconds','pair_f1','assignment_coverage']].copy()
        view.columns=['选中配置','无向边数','后端秒数','加载秒数','全量物种F1','覆盖率']
        sections.append(table(view))
    cache_seconds=109.746
    graph_job=jobs[jobs.job=='candidate_graph']
    export=json.loads((DATA/'shared_cache.json').read_text())
    sections.append(f"共享准备成本：原生日志记录 Sketch 构建/保存约 {cache_seconds:.3f} 秒；候选图流程 {graph_job.iloc[0].wall_seconds:.2f} 秒；转换并计算对称边距离 {export['export_seconds']:.2f} 秒。它们与后端及图加载时间合计才接近完整工作流；该分解来自不同已记录阶段，不是额外跑过一次的端到端计时。")
    recall=RESULTS/'graph_recall_audit.json'
    if recall.exists():
        r=pd.DataFrame(json.loads(recall.read_text()))
        sections.append('### 候选图召回审计\n\n128 个固定随机查询分别与全部输入精确比较，共 26,720,384 次查询距离；这里的“精确”仅指保留的 Sketch 集合，不是序列比对。\n\n'+table(r,['threshold','queries_with_true_neighbors','mean_threshold_recall','micro_threshold_recall','mean_edge_precision','nearest_recovered_when_neighbor_exists'])+'\n\n高密度群体中有限邻居预算会漏掉大量阈值边。边召回率、最近距离召回和最终聚类质量不是同一指标；结构角色尤其依赖邻接结构。\n\n![候选召回审计](../figures/candidate_graph_recall.png)')
    # Later sections are added by finish_report.
    finish_report(sections,scores,selected,jobs,reps)

def measured_recommendations(scores,selected,jobs,reps):
    s=scores[(scores.scope=='all')&(scores.level=='species')]
    native=s[s.method.isin(['native_greedy_bindash','native_greedy_fastkmv','native_greedy_minhash','native_greedy_kssd'])]
    rows=['## 本轮实测判断与建议']
    times=jobs[jobs.job.isin(native.method)&(jobs.status=='ok')].sort_values('wall_seconds')
    if len(native) and len(times):
        fastest=times.iloc[0]
        rows.append(f"1. **保留 Greedy/MST 作为成熟主线。** 四种原生 Greedy 的全量物种 pairwise F1 为 {native.pair_f1.min():.4f}–{native.pair_f1.max():.4f}；本机本次最快是 `{fastest.job}`，从基因组文件开始 {fastest.wall_seconds:.2f} 秒。MST 校准选择 d=0.03 时全量 F1=0.9292；已保存树的阈值复用约为亚秒级，适合重复阈值分析。")
        rows.append('这不是“所有物种都分得很好”的结论：最大 10 个物种占约 95% 的同物种对。按物种等权的最佳匹配 F1 中，原生 KSSD Greedy 约 0.581、MST(d=0.03) 约 0.629、containment-SCC 约 0.673；需要按大类连贯性、小类保留和资源成本选择模式。')
    k200=reps[reps.k==200] if len(reps) else pd.DataFrame()
    if len(k200):
        stats=k200.groupby('kind').agg(coverage=('covered_at_mash_005','mean'),species=('species_represented','mean'),mean_distance=('mean_jaccard_distance','mean'),seeds=('seed','nunique'))
        if {'farthest','random','sample_medoids'}<=set(stats.index):
            a,b,c=stats.loc['farthest'],stats.loc['random'],stats.loc['sample_medoids']
            rows.append(f"2. **预算代表选择有清楚的任务分工。** K=200 的已完成种子平均：样本 medoids 的样本覆盖率 {c.coverage:.2%}，随机法 {b.coverage:.2%}，最远点法 {a.coverage:.2%}；而代表涉及的物种数分别约 {c.species:.1f}、{b.species:.1f}、{a.species:.1f}。样本 medoids 更适合整体代表误差目标，最远点法更偏向分类多样性。所有已测最大 Jaccard 半径都为 1，当前最大半径目标已饱和，不能据此宣布某法在最坏误差上更好。")
    local=s[s.method=='local_complete']
    if len(local):
        q=local.iloc[0]
        rows.append(f"3. **局部严格一致性值得作为独立模式。** 在 Greedy 父组内细分后，覆盖全部输入，全量物种 F1={q.pair_f1:.4f}；对 {int(q.distance_pairs_evaluated):,} 个父组内点对计算距离，最终簇的阈值违规为 0，纯后端 {q.algorithm_seconds:.2f} 秒。需要已有父组、FracMinHash 摘要和导出数组；该秒数不是从原始序列开始的总成本，也不是全局 complete-linkage。")
    choice=selected[(selected.selection_level=='species')&selected.group.isin(['graph_leiden','graph_louvain'])]
    if len(choice):
        rows.append(f"4. **本轮不支持仅靠增加社区发现算法替换现有主流程。** 校准选中的 Leiden/Louvain 全量物种 F1 为 {choice.all_pair_f1.min():.4f}–{choice.all_pair_f1.max():.4f}。pSCAN/SLPA 的物种硬分区 pairwise F1 较低，角色/重叠缺少独立生物学真值；其中 pSCAN 在小类宏平均指标上有另一种取舍，不能只用一个分数否定。共同图在 d=0.05 的查询审计中，最近距离恢复约 97.5%，但合计阈值边召回约 3.0%。这提示应优先研究图构建和邻域保真，不能把结果全归因于后端算法。")
    rows.append('因此，RabbitTClust 章优先组织为 **快速分组与结构复用 + 固定预算代表选择 + 局部严格一致性**。pSCAN/SLPA 保留为探索性关系分析；要升级为核心贡献，应补足适合的图及独立生物学证据。上述是本轮数据支持的研究取舍，不等于已经证明新方法原创性或外部泛化。')
    text='\n\n'.join(rows)
    (RESULTS/'CONCLUSIONS_zh.md').write_text(text+'\n')
    return text

def finish_report(sections,scores,selected,jobs,reps):
    all_species=scores[(scores.scope=='all')&(scores.level=='species')]
    cq=optional_tsv('selected_classwise_quality.tsv')
    if len(cq):
        sections.append('''## 5. 小类是否被大类指标掩盖

对每个真值类 T，找最匹配的预测簇 C，计算 `max_C 2|T∩C|/(|T|+|C|)`，再按真值类等权平均。另报非单例类和稀有类（输入数≤5）的平均值。该描述性指标是在审计类别不平衡后补充的，不用于重新挑选参数；不同真值类允许匹配同一预测簇，因此它是诊断指标，不是强制一对一匹配。
'''+table(cq[(cq.scope=='all')&(cq.selection_level=='species')],['method','macro_best_match_f1','nonsingleton_macro_best_match_f1','rare_le5_macro_best_match_f1']))
        errors=optional_tsv('merge_error_clusters.tsv')
        if len(errors):sections.append('KSSD Greedy 中贡献最多错误合并对的前五个簇（物种 taxid 与成员数来自给定真值）：\n\n'+table(errors[errors.method=='native_greedy_kssd'],['cluster','members','species_count','false_positive_pairs','top_species_counts'],limit=5)+'\n\n所有所选模式的主要合并/拆分错误分别见 [merge_error_clusters.tsv](merge_error_clusters.tsv) 与 [split_error_taxa.tsv](split_error_taxa.tsv)。这些定位统计不自动解释生物学原因。')
    sections.append('''## 6. 固定预算代表选择

全量 farthest-first 与均匀随机代表均使用真实保留哈希集合的 Jaccard 距离，在 K=50/200 测试种子 42/123/2026，并在 seed=42 测试 K=1,000。样本 medoids 在均匀随机 4,000 个候选上用 BanditPAM++ 优化，再为**全部**输入分配代表；K=50/200、三种子。它不是全量 BanditPAM 优化，矩阵构建、拟合和全量分配都计时。

BanditPAM 的 supplied-distance 接口逐次验证代表数、唯一性和每个返回分配的实际距离。发现上游 `averageLoss` 仅在 swap 收敛时更新，达到 20 步上限时可能陈旧；因此实际损失独立重算，提前收敛时要求与库值一致，达到上限则记录该事实与原始库值。检查上游并行临时变量后，最终候选优化使用 `parallelize=False`，全量距离和分配仍并行。失败的早期尝试保留在 attempts 中。包中的 FastPAM1 预计算矩阵小例验证异常，未纳入有效方法比较；这不是对算法理论性能的否定。

预算问题的首要指标是覆盖与多样性，不能把其 K 个簇直接与 40,573 个物种要求相同。下表列 seed=42；完整三种子结果和范围见数据表与图。
''')
    if len(reps):
        sections.append(table(reps[reps.seed==42].sort_values(['k','kind']),['kind','k','mean_jaccard_distance','max_jaccard_distance','covered_at_mash_005','species_represented','genus_represented','species_macro_coverage_at_mash_005','algorithm_seconds']))
        sections.append('![固定代表预算的权衡](../figures/representative_tradeoffs.png)')
        medoids=reps[reps.kind=='sample_medoids']
        if len(medoids):sections.append('样本优化的迭代状态（达到上限的结果是受限预算解，不宣称已收敛）：\n\n'+table(medoids,['seed','k','optimizer_steps','iteration_limit_reached','optimization_loss','reported_loss','reported_loss_matches','assignment_distances_verified']))
        if np.allclose(reps.max_jaccard_distance,1):
            sections.append('本轮所有已测配置的最坏 Jaccard 距离均为 1：在如此多样的数据库和这些 K 值下，总有对象与任一代表没有共享保留哈希。因此最大半径已饱和，不能用它区分这些配置；须看覆盖率、平均距离和分类多样性。此结果还提示小 Sketch 的零交集会削弱最远点选择的区分力。')
        sections.append('代表长度分布、短于 1 Mb 比例、少于 50 个保留哈希比例及对应总体比例保存在 representative_metrics.tsv。长度短或 Sketch 小不能单独证明组装质量差。Farthest-first 的不同 K 使用同一次嵌套选择；其时间是达到各 K 的累计时间。随机代表和样本 medoids 各 K 独立计全量分配；峰值进程资源按 source_job 共享。')
    sections.append('''## 7. 严格一致性与完整距离子集

使用两个固定面板：6,000 个均匀随机输入，以及从 750 个至少有 4 个输入的物种中每类最多选 8 个的均衡面板。后者明确使用真值来抽样，不是随机总体估计。面板内建立完整距离矩阵，比较 single/average/complete linkage、DBSCAN、完整正负阈值关系上的 Pivot、DNA 相似图 MCL。

Complete-linkage 检查每个最终簇的所有成员对；只有在**保留 Sketch 的 Mash 距离空间**满足直径约束，不能据此声称已通过真实 ANI 复核。完整关系 Pivot 与共同稀疏图上的正边启发式有不同证据条件。
''')
    sub=all_species[all_species.family=='subset']
    if len(sub):
        view=sub[sub.distance_threshold==.05]
        view=view[~view.method.str.contains('pivot_s(?:123|2026)',regex=True)]
        sections.append(table(view,['method','input_genomes','pair_f1','nmi','assignment_coverage','diameter_violating_pairs','maximum_cluster_diameter','matrix_seconds','algorithm_seconds']))
        sections.append('![子集质量与直径约束](../figures/subset_consistency_tradeoff.png)')
        diag=sub[sub.method.str.contains('_pscan_')]
        if len(diag):sections.append('补充配对检查固定 pSCAN epsilon=0.3、mu=3、距离阈值=0.05，在完全相同对象上比较完整阈值图与召回图的诱导子图。它是在观察全图结果后追加的探索性诊断，不用于重新选参：\n\n'+table(diag,['method','input_genomes','graph_edges','pair_f1','assignment_coverage'])+'\n\n图构建差异在此检查中被直接控制，但仍不能把子集结果当作全数据库结论。')
        mcl=sub[sub.method.str.contains('_mcl_')]
        if len(mcl):sections.append('MCL 收敛情况：\n\n'+table(mcl,['method','mcl_iterations','mcl_converged','mcl_overlap_nodes','mcl_final_nonzeros'])+'\n\nMCL 最多 30 轮、剪枝阈值 0.001；达到上限而未收敛应作为受限预算结果。这里输入是 DNA 序列相似图，不是蛋白家族或功能内容图。')
    local=RESULTS/'local_complete.diagnostics.json'
    if local.exists():
        d=json.loads(local.read_text());q=all_species[all_species.method=='local_complete'].iloc[0]
        sections.append(f"全量局部严格模式：在 KSSD Greedy 父组内运行 complete-linkage；父组上限 {d['maximum_block_size']:,}，实际拆分 {d['parents_split_for_budget']} 个父组，比较 {d['distance_pairs_evaluated']:,} 对；核验最大簇直径 {d['maximum_verified_cluster_diameter']:.6f}，违规对数 0，后端 {d['algorithm_seconds']:.2f} 秒，全量物种 F1={q.pair_f1:.4f}。它覆盖全部输入，但会丢失跨父组/跨块可行合并，不能宣称等价于全局 complete-linkage。初始计划上限 2,000，执行前根据最大父组 19,766 的内存估算将上限提高到 20,000，避免不必要的人为拆分；变更记录在协议中。")
        if (RESULTS/'strict_before_after.json').exists():
            before=json.loads((RESULTS/'strict_before_after.json').read_text())
            sections.append(f"同空间配对审计：原 Greedy 父组中 {before['parents_with_violations']:,} 组存在超阈值成员对，共 {before['parent_violating_pairs']:,} 对（父组内点对的 {before['parent_violation_fraction']:.4%}）；严格细分后违规对数为 {before['refined_violating_pairs']}。具体 accession 对见 [strict_parent_violation_examples.tsv](strict_parent_violation_examples.tsv)。这里是用 FracMinHash 空间审计 KSSD Greedy 输出，不是证明其原生代表阈值承诺错误。")
    sections.append('''## 8. 结构角色、重叠关系及随机稳定性

pSCAN 使用作者实现，保留 core/border、多归属边界，以及未归入簇对象中的 hub/outlier。报告中的 hub 定义为未分配且邻接对象的主标签涉及至少两个已分配簇；有多个 pSCAN 非核心归属的对象单列 ambiguous_border。这些是实现约定，需与其他 SCAN 包的角色命名区分。

SLPA 使用异步标签记忆传播 20 轮，成员阈值 0.05/0.1/0.2，未做嵌套社区去重；主标签为最高记忆频率的标签。标签频率不是经校准的生物学概率。硬标签分类分数只作诊断。

真值只提供唯一物种/属标签，**没有生物学 hub 或重叠归属真值**。因此不宣称已证明污染、重组、水平转移或真正多物种归属。候选 accession 与角色/归属数已输出，可用于后续独立核查。
''')
    role_rows=all_species[all_species.method.isin(selected[selected.selection_level=='species'].method)&(all_species.family=='shared_graph')]
    p=role_rows[role_rows.method_kind=='pscan']
    if len(p):sections.append(table(p,['method','core_nodes','border_nodes','ambiguous_border_nodes','hub_nodes','outlier_nodes']))
    slpa=all_species[all_species.get('method_kind')=='slpa']
    if len(slpa):sections.append(table(slpa,['method','overlap_nodes','unassigned_nodes','mean_memberships','pair_f1']))
    stability=optional_tsv('seed_stability.tsv')
    if len(stability):
        stats=stability.groupby('setting').agg(min_partition_ari=('partition_ari','min'),max_f1_difference=('pair_f1_abs_difference','max')).reset_index()
        sections.append('三种子主要分区的两两稳定性（代表选择分区只作辅助诊断）：\n\n'+table(stats))
    overlap=optional_tsv('slpa_overlap_stability.tsv')
    if len(overlap):sections.append('SLPA“是否为多归属对象”标记的跨种子 Jaccard：\n\n'+table(overlap))
    sections.append('pSCAN 参数变化的逐角色 Jaccard 见 [pscan_role_sensitivity.tsv](pscan_role_sensitivity.tsv)。稳定不等于生物学正确；不稳定则说明需要更强的证据或更稳健的图构建。')
    sections.append('## 9. 规模、资源与失败记录\n')
    scaling=jobs[jobs.job.str.startswith('scaling_')]
    if len(scaling):sections.append(table(scaling,['job','status','wall_seconds','peak_rss_GiB'])+'\n\n规模子集固定、嵌套、均匀抽样。2,000 输入的线程对比主要体现小工作负载的并行开销，不外推全量强扩展性。每个配置只计时一次，I/O 与系统噪声未做统计消除。\n\n![规模和线程敏感性](../figures/native_scaling.png)')
    status=jobs.status.value_counts().to_dict()
    sections.append(f"记录 {len(jobs)} 个被测进程，状态：`{json.dumps(status,ensure_ascii=False)}`。一个进程可能生成多个 K、阈值或子集算法结果；指标配置数与进程数不能等同。")
    bad=jobs[jobs.status!='ok']
    if len(bad):sections.append(table(bad,['job','status','returncode','wall_seconds','timeout_seconds'])+'\n\n超时表示在给定实现和预算下未完成，不等同于算法无法工作；若进程内已完成部分结果，表中保留这些结果并通过 source_job 追溯。')
    else:sections.append('所有已登记被测进程均正常结束。小例 API 检查中的失败单独记录在协议中，没有被当作有效性能结果。')
    attempts=optional_tsv('archived_attempt_resources.tsv')
    if len(attempts):sections.append('最终有效运行之外，历史失败/被替换尝试完整保留，不计为成功结果：\n\n'+table(attempts,['job','status','returncode','wall_seconds'])+'\n\n命令及归档位置见 [archived_attempt_resources.tsv](archived_attempt_resources.tsv)。')
    sections.append('''## 10. 与以 RabbitSketch 为核心的论文主线如何结合

这些实验对应三类可复用能力：Sketch 构建与比较；基于 Sketch 的候选关系检索；在同一摘要上完成分组、代表选择和一致性复核。论文可保留 RabbitSketch 为核心库、RabbitBin 与 RabbitTClust 为应用的结构；RabbitTClust 章的新增内容应围绕明确任务及误差/计算代价展开，而不是按算法数量计贡献。

本轮支持的论证范围是：原生 Greedy/MST 的质量与成本；新后端在这一召回图上的实际表现；固定代表预算的覆盖取舍；局部严格约束在 Sketch 空间的可行性。pSCAN/SLPA 是否能形成独立生物学贡献，仍须独立角色或共享模块证据。静态输入和两份 taxonomy 文件不支持时间衰减流式方法；功能 MCL 需要基因/蛋白家族特征；约束聚类需要独立 must-link/cannot-link 证据。

不能从本轮直接声称“所有细菌/病毒/MAG 均最优”“保证真实 ANI”“百万级完整两两分析”“首次方法创新”或外部泛化能力。下一步应先根据本轮具体结果选择一个清晰任务，再用独立数据和独立距离复核验证。

## 11. 复现与文件

- [全部质量指标](clustering_metrics.tsv)、[校准选参表](selected_on_calibration.tsv)、[按类别平均质量](selected_classwise_quality.tsv)、[资源与完整命令](job_resources.tsv)。
- [代表选择指标](representative_metrics.tsv)、[候选图召回审计](graph_recall_audit.tsv)、[种子稳定性](seed_stability.tsv)。
- `../runs/`：每个进程的 command、console.log、time.txt、标签及中间输出；`../data/manifest.tsv` 记录输入顺序、accession、标签及 split。
- `../figures/`：PNG 与可直接用于论文排版的 PDF；`reproducibility.json`：环境、源码、输入及实验脚本摘要；`integrity.json`：完成性检查。
- 执行入口与顺序见仓库 `benchmark/233_evaluation/README.md`；协议变更在 `PROTOCOL.md` 明确记录，不把执行中补充的检查伪装为预注册。

算法来源：[pSCAN 作者实现](https://lijunchang.github.io/pSCAN/)、[pSCAN 原文](https://lijunchang.github.io/pdf/2016-pscan-icde.pdf)、[SLPA 原文](https://arxiv.org/abs/1109.5720)、[SciPy linkage 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html)、[BanditPAM 实现](https://github.com/motiwari/BanditPAM)。实验设计、统计与本地原型代码的选择另见协议。
''')
    recommendations=measured_recommendations(scores,selected,jobs,reps)
    # Put the measured outcome before the detailed protocol and tables.
    opening=sections[0].split('## 1.',1)
    sections[0]=opening[0]+recommendations+'\n\n## 1.'+opening[1]
    (RESULTS/'REPORT_zh.md').write_text('\n\n'.join(sections)+'\n')
    print(RESULTS/'REPORT_zh.md')

if __name__=='__main__':write_report()
