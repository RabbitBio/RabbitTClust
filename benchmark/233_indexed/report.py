"""Summarize measured results, paired correctness checks, and explanatory cases."""
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import ROOT,BASE
from score import common
from cases import metadata

REPORTS=ROOT/'reports';FIGURES=ROOT/'figures'

def table(frame,columns=None):
    if columns is not None:frame=frame[columns]
    def format_value(value):
        if pd.isna(value):return '—'
        if isinstance(value,(float,np.floating)):
            if abs(value)>=1e6 and float(value).is_integer():return f'{int(value):,}'
            return f'{value:.4f}'
        return str(value).replace('|','/').replace('\n',' ')
    return '| '+' | '.join(map(str,frame.columns))+' |\n| '+' | '.join(['---']*len(frame.columns))+' |\n'+''.join(
        '| '+' | '.join(format_value(x) for x in row)+' |\n' for row in frame.itertuples(index=False,name=None))

def performance(jobs):
    specs=[('MST (KSSD)',r'mst_full_r[123]$'),('Budget, population',r'budget_full_k200_a0_r[234]$'),
           ('Budget, balance 0.5',r'budget_full_k200_a05_r[123]$'),('Local strict',r'strict_full_d005_r[123]$')]
    rows=[]
    for label,pattern in specs:
        items=jobs[jobs.name.str.match(pattern)&jobs.returncode.eq(0)]
        if items.empty:continue
        rows.append(dict(mode=label,n=len(items),median_seconds=items.wall_seconds.median(),
                         min_seconds=items.wall_seconds.min(),max_seconds=items.wall_seconds.max(),
                         peak_rss_GiB=items.peak_rss_GiB.max(),median_sketch_seconds=items.sketch_seconds.median(),
                         median_algorithm_seconds=items.algorithm_seconds.median()))
    result=pd.DataFrame(rows);result['ratio_to_MST']=result.median_seconds/result.iloc[0].median_seconds
    result.to_csv(REPORTS/'performance_summary.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    x=np.arange(len(result));axes[0].bar(x,result.median_seconds,color=['#64748b','#0284c7','#14b8a6','#e89237'])
    axes[0].errorbar(x,result.median_seconds,yerr=np.vstack([result.median_seconds-result.min_seconds,result.max_seconds-result.median_seconds]),fmt='none',color='black',capsize=4)
    axes[0].set_ylabel('Whole workflow, seconds (median / range)')
    axes[1].bar(x,result.peak_rss_GiB,color=['#64748b','#0284c7','#14b8a6','#e89237']);axes[1].set_ylabel('Peak RSS, GiB (maximum across repeats)')
    for ax in axes:ax.set_xticks(x,result['mode'],rotation=18,ha='right');ax.grid(axis='y',alpha=.2)
    fig.suptitle('208,753 genomes; raw FASTA input; 64 threads')
    fig.savefig(FIGURES/'performance.png',dpi=200);fig.savefig(FIGURES/'performance.svg');plt.close(fig)
    return result

def budgets(reps,meta):
    cached=reps[reps.name.str.contains('_cached_')].copy()
    cached['setting']=cached.apply(lambda r: f'facility a={r.balance:g}' if r.method=='facility' else r.method,axis=1)
    fields=['covered_at_mash_005','species_represented','genus_represented','species_all_macro_coverage_005',
            'species_validation_macro_coverage_005','species_rare_represented','mean_jaccard_distance','zero_overlap_fraction',
            'wall_seconds','short_representative_fraction','small_sketch_representative_fraction']
    agg=cached.groupby(['setting','k'])[fields].agg(['mean','std','min','max']);agg.columns=['_'.join(x) for x in agg.columns];agg=agg.reset_index()
    agg.to_csv(REPORTS/'budget_seed_summary.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(1,3,figsize=(14,4),layout='constrained')
    plots=[('covered_at_mash_005','Input coverage at Mash <= 0.05, %',100),('species_represented','Species among representatives',1),('species_all_macro_coverage_005','Macro species coverage, %',100)]
    for setting,group in agg.groupby('setting'):
        group=group.sort_values('k')
        for ax,(field,label,scale) in zip(axes,plots):
            ax.errorbar(group.k,scale*group[field+'_mean'],yerr=scale*group[field+'_std'].fillna(0),marker='o',capsize=3,label=setting)
            ax.set_xscale('log');ax.set_xticks([50,200,1000],['50','200','1000']);ax.set_xlabel('Representative budget K');ax.set_ylabel(label);ax.grid(alpha=.2)
    axes[0].legend(fontsize=8);fig.savefig(FIGURES/'budget_tradeoffs.png',dpi=200);fig.savefig(FIGURES/'budget_tradeoffs.svg');plt.close(fig)
    details=[]
    for item in cached.itertuples():
        ids=pd.read_csv(ROOT/'runs'/item.name/'clusters.representatives.tsv',sep='\t').node_id.to_numpy()
        chosen=meta.iloc[ids]
        row=dict(name=item.name,setting=item.setting,k=item.k)
        for level in ['Complete Genome','Chromosome','Scaffold','Contig']:
            row['fraction_'+level.replace(' ','_')]=float(np.mean(chosen.assembly_level==level))
        row['type_material_fraction']=float(np.mean(~chosen.relation_to_type_material.isin(['na','','-'])))
        details.append(row)
    pd.DataFrame(details).to_csv(REPORTS/'representative_assembly_categories.tsv',sep='\t',index=False)
    return agg

def historical_budget(reps):
    rows=[]
    for seed in [42,123,2026]:
        path=BASE/'reports'/f'representatives_sample_medoids_s{seed}.representatives.json'
        for item in json.loads(path.read_text()):
            rows.append(dict(mode='Historical sample BanditPAM',k=item['k'],seed=seed,
                backend_seconds=item['algorithm_seconds'],coverage=item['covered_at_mash_005'],
                species=item['species_represented'],mean_jaccard_distance=item['mean_jaccard_distance']))
    for item in reps[reps.name.str.contains('_cached_')&reps.method.eq('facility')&reps.balance.eq(0)].itertuples():
        rows.append(dict(mode='Indexed full-population facility',k=item.k,seed=item.selection_seed,
            backend_seconds=item.algorithm_seconds,coverage=item.covered_at_mash_005,species=item.species_represented,
            mean_jaccard_distance=item.mean_jaccard_distance))
    result=pd.DataFrame(rows);result.to_csv(REPORTS/'historical_budget_comparison.tsv',sep='\t',index=False)
    return result.groupby(['mode','k']).agg(n=('seed','size'),backend_seconds=('backend_seconds','mean'),
        coverage=('coverage','mean'),species=('species','mean'),mean_jaccard_distance=('mean_jaccard_distance','mean')).reset_index()

def strict_changes(frame):
    folder=ROOT/'runs/strict_cached_d005';parent=np.load(folder/'parents.labels.npy');labels=np.load(folder/'labels.npy')
    violations=pd.read_csv(REPORTS/'strict_cached_d005.violations.tsv',sep='\t').set_index('parent')
    grouped=pd.DataFrame({'parent':parent,'label':labels,'species':frame.species})
    rows=[]
    for p,group in grouped.groupby('parent',sort=False):
        if group.label.nunique()<2:continue
        ns=group.groupby('label').size().to_numpy();n=len(group);removed=n*(n-1)//2-int(np.sum(ns*(ns-1)//2))
        before=group.groupby('species').size().to_numpy();after=group.groupby(['label','species']).size().to_numpy()
        lost_same=int(np.sum(before*(before-1)//2)-np.sum(after*(after-1)//2))
        rows.append(dict(parent=p,size=n,subgroups=len(ns),removed_pairs=removed,removed_same_species_pairs=lost_same,
                         removed_cross_species_pairs=removed-lost_same,violating_pairs=int(violations.loc[p,'violating_pairs']),
                         species=group.species.nunique()))
    out=pd.DataFrame(rows).sort_values('removed_pairs',ascending=False);out.to_csv(REPORTS/'strict_split_cost.tsv',sep='\t',index=False)
    return out

def equivalence():
    checks=[]
    base=pd.read_csv(ROOT/'runs/strict_cached_d005/clusters.members.tsv',sep='\t',usecols=['cluster']).cluster.to_numpy()
    for name in ['strict_initial_parentwide','strict_no_certificates','strict_no_size_pruning','strict_threads8',*[f'strict_full_d005_r{i}' for i in [1,2,3]]]:
        path=ROOT/'runs'/name/'clusters.members.tsv'
        if path.exists():
            labels=pd.read_csv(path,sep='\t',usecols=['cluster']).cluster.to_numpy();same=bool(np.array_equal(base,labels))
            checks.append(dict(reference='strict_cached_d005',compared=name,identical_partition_labels=same));assert same,name
    reps=pd.read_csv(ROOT/'runs/budget_cached_k200_a0_s42/clusters.representatives.tsv',sep='\t').node_id.to_numpy()
    assignment_columns=['cluster','representative_node','jaccard_distance']
    base_assignments=pd.read_csv(ROOT/'runs/budget_cached_k200_a0_s42/clusters.members.tsv',sep='\t',usecols=assignment_columns)
    for name in ['budget_no_size_pruning','budget_lazy_batch8','budget_threads8',*[f'budget_full_k200_a0_r{i}' for i in [1,2,3,4]]]:
        path=ROOT/'runs'/name/'clusters.representatives.tsv'
        if path.exists():
            other=pd.read_csv(path,sep='\t').node_id.to_numpy();same=bool(np.array_equal(reps,other))
            assignments=pd.read_csv(path.with_name('clusters.members.tsv'),sep='\t',usecols=assignment_columns)
            exact_assignments=base_assignments.equals(assignments)
            checks.append(dict(reference='budget_cached_k200_a0_s42',compared=name,identical_representatives=same,
                               identical_assignments_and_distances=exact_assignments));assert same and exact_assignments,name
    (REPORTS/'matched_equivalence.json').write_text(json.dumps(checks,indent=2))
    return checks

def matched_strict(scores,jobs):
    old=next(x for x in json.loads((BASE/'reports/local_complete.metrics.json').read_text())
             if x['scope']=='all' and x['level']=='species')
    current=scores[(scores['method']=='strict_kssd_parents')&scores.scope.eq('all')&scores.level.eq('species')].iloc[0]
    timing=jobs[jobs.name=='strict_kssd_parents'].iloc[0]
    old_audit=json.loads((REPORTS/'old_local_complete.audit.json').read_text())
    new_audit=json.loads((REPORTS/'strict_kssd_parents.audit.json').read_text())
    assert old_audit['parent_pairs']==new_audit['parent_pairs']
    rows=[dict(mode='Historical local complete-linkage',clusters=old['clusters'],pair_f1=old['pair_f1'],
               backend_seconds=old['algorithm_seconds'],peak_rss_GiB=common.parse_time(BASE/'runs/local_complete/time.txt')['peak_rss_GiB'],
               zero_tolerance_violations=old_audit['refined_violating_pairs'],retained_member_pairs=old_audit['retained_pairs']),
          dict(mode='Indexed first-fit, same KSSD parents',clusters=int(current.clusters),pair_f1=current.pair_f1,
               backend_seconds=timing.algorithm_seconds,peak_rss_GiB=timing.peak_rss_GiB,
               zero_tolerance_violations=new_audit['refined_violating_pairs'],retained_member_pairs=new_audit['retained_pairs'])]
    result=pd.DataFrame(rows);result.to_csv(REPORTS/'matched_strict_comparison.tsv',sep='\t',index=False)
    return result

def ani_cases(frame,meta):
    panel=pd.read_csv(ROOT/'data/fastani_panel.tsv',sep='\t',keep_default_na=False)
    direction=pd.read_csv(REPORTS/'fastani_directions.tsv',sep='\t')
    merged=panel.merge(direction,on='pair_id',validate='one_to_many')
    merged.to_csv(REPORTS/'fastani_annotated.tsv',sep='\t',index=False)
    totals=merged.groupby('category').agg(directed_comparisons=('reported','size'),reported=('reported','sum'),
        median_ani=('ani','median'),minimum_ani=('ani','min'),median_query_af=('query_alignment_fraction','median'))
    totals.to_csv(REPORTS/'fastani_panel_summary.tsv',sep='\t')
    bridge=panel[panel.category=='largest_parent_representative_link'].copy()
    parent=int(bridge.parent.iloc[0]);folder=ROOT/'runs/strict_cached_d005'
    p=np.load(folder/'parents.labels.npy');labels=np.load(folder/'labels.npy');ids=np.flatnonzero(p==parent)
    contents=pd.DataFrame({'strict_cluster':labels[ids],'species':frame.species.to_numpy()[ids]}).groupby(['strict_cluster','species']).size().rename('members').reset_index()
    accession=bridge.accession_a.iloc[0];focus=merged[merged.parent==parent]
    columns=['category','query','reference','reported','ani','query_alignment_fraction']
    endpoints=bridge.accession_b.tolist();coordinates={accession:(.5,.85),endpoints[0]:(.12,.16),endpoints[1]:(.88,.16)}
    fig,ax=plt.subplots(figsize=(10,5),layout='constrained');ax.set_xlim(-.03,1.03);ax.set_ylim(-.06,1.08);ax.axis('off')
    names={accession:'Bifidobacterium sp. KRGSERBCFTRI'}
    for item in bridge.itertuples():names[item.accession_b]=' '.join(item.organism_name_b.split()[:2])
    for node,(x,y) in coordinates.items():
        ax.text(x,y,names[node]+'\n'+node,ha='center',va='center',fontsize=10,
                bbox=dict(boxstyle='round,pad=.5',fc='#edf2f7',ec='#64748b'))
    for item in panel[(panel.parent==parent)&panel.category.isin(['top_violation','largest_parent_representative_link'])].itertuples():
        xa,ya=coordinates[item.accession_a];xb,yb=coordinates[item.accession_b]
        values=direction[direction.pair_id==item.pair_id];valid=values[values.reported]
        mean_ani=valid.ani.mean();afs=valid.query_alignment_fraction.to_numpy()*100
        color='#0f766e' if item.mash_distance<=.05 else '#b91c1c'
        ax.plot([xa,xb],[ya,yb],color=color,lw=2,zorder=-1,linestyle='-' if item.mash_distance<=.05 else '--')
        label=f'Sketch d={item.mash_distance:.4f}\nANI={mean_ani:.2f}%\nquery AF='+('/'.join(f'{x:.1f}%' for x in afs))
        ax.text((xa+xb)/2,(ya+yb)/2+.015,label,ha='center',va='center',fontsize=9,color=color,
                bbox=dict(fc='white',ec='none',alpha=.95))
    ax.set_title('One representative joins endpoints that violate the diameter threshold',fontsize=12)
    fig.savefig(FIGURES/'bridge_triangle.png',dpi=200);fig.savefig(FIGURES/'bridge_triangle.svg');plt.close(fig)
    text=f'''# 233 中的双歧杆菌桥接案例\n\n这是按最大违规贡献选出的解释性案例，不是污染率调查。父簇 {parent} 含 {len(ids)} 个输入，原代表为 `{accession}`；严格细分后为 {len(np.unique(labels[ids]))} 个簇。\n\n{table(contents)}\n## 双向序列复核\n\n{table(focus,columns)}\n\n`reported=False` 表示 FastANI 没有报告结果，不能记作 ANI=0 或自动断言 ANI<80%。AF 为相应 query 的匹配片段数/总片段数。Sketch 约束只涉及保留的哈希集合；FastANI 是独立的片段映射复核。\n\n该代表同时连接两端，而端点之间的保留哈希 Jaccard 为零。这提供了一个具体的代表式分组失效案例。仅凭这些结果不能确定重组、污染、组装错误或真实分类归属，需结合分段映射及原始 reads 继续判断。\n\n公开论文的数据可用性段落将 GCA_025908335.1、CP109653.1 与 KRGSERBCFTRI 联系起来，同时使用 B. adolescentis 名称；本次数据库真值为独立 sp. taxid。因此这里只报告数据库与序列关系，不能据此自行改写物种真值。来源：[原始研究](https://www.nature.com/articles/s41598-024-78095-x)、[FastANI 输出说明](https://github.com/ParBLiSS/FastANI)。\n'''
    text+='\n![代表桥接关系](../figures/bridge_triangle.png)\n\n图中 ANI 为双向平均；AF 分别列出两个 query 方向。Sketch d=1 对应保留哈希 Jaccard=0，不表示估计出了 100% 的真实碱基差异。\n'
    mapping=REPORTS/'bridge_mapping_summary.json'
    if mapping.exists():
        values=json.loads(mapping.read_text())
        text+=f'\n## 匹配片段的位置\n\n在 95% 片段 identity 过滤下，仅匹配第一个端点的 query 片段 {values["fragments_to_first_only"]} 个，仅匹配第二个端点 {values["fragments_to_second_only"]} 个，同时匹配两者 {values["fragments_to_both"]} 个。端点顺序为 `{values["references"][0]}`、`{values["references"][1]}`。这是序列区域的观察，不能单独确定成因。\n\n![片段匹配位置](../figures/bridge_mapping.png)\n'
    (REPORTS/'Bifidobacterium_case_zh.md').write_text(text)
    return totals

def main():
    jobs=pd.read_csv(REPORTS/'job_resources.tsv',sep='\t');reps=pd.read_csv(REPORTS/'representatives.tsv',sep='\t')
    frame=common.manifest();meta=metadata(frame)
    perf=performance(jobs);budget=budgets(reps,meta);history=historical_budget(reps);splits=strict_changes(frame);checks=equivalence();ani=ani_cases(frame,meta)
    audit=json.loads((REPORTS/'strict_cached_d005.audit.json').read_text())
    scores=pd.read_csv(REPORTS/'clustering_metrics.tsv',sep='\t');quality=pd.read_csv(REPORTS/'classwise_quality.tsv',sep='\t')
    matched=matched_strict(scores,jobs)
    names=['mst_full_r1','strict_cached_d005_parents','strict_cached_d005']
    q=scores[scores['method'].isin(names)&scores.scope.eq('all')&scores.level.eq('species')][['method','clusters','pair_precision','pair_recall','pair_f1','ari','nmi']]
    strict_stats=jobs[jobs.name=='strict_cached_d005'].iloc[0];budget_stats=jobs[jobs.name=='budget_cached_k200_a0_s42'].iloc[0]
    bc=budget[budget.k==200][['setting','covered_at_mash_005_mean','species_represented_mean','genus_represented_mean','species_all_macro_coverage_005_mean','mean_jaccard_distance_mean']]
    bad=int(audit['parent_violating_pairs']);removed=int(audit['removed_pairs'])
    top=pd.read_csv(REPORTS/'strict_cached_d005.violations.tsv',sep='\t').iloc[0]
    abi=jobs[jobs.name.isin(['budget_cached_k200_a0_s42','budget_no_size_pruning','budget_lazy_batch8','budget_threads8','strict_initial_parentwide','strict_cached_d005','strict_no_certificates','strict_no_size_pruning','strict_threads8'])]
    text=f'''# RabbitTClust 233：倒排索引预算代表与局部严格一致性\n\n已实现原生 `clust-budget` 和 `clust-strict`。共用 RabbitSketch FracMinHash；选择、分配、细分和独立审计均没有距离矩阵。详细命令和算法定义见 [仓库说明](../../../RabbitTClust/benchmark/233_indexed/README.md)。\n\n## 计算性能\n\n输入 208,753 个基因组，64 线程；完整流程从原始 FASTA 开始，包括 Sketch 构建、索引、选择/分组及输出。以下为三次重复的中位数和范围；预算普通模式首轮与一次小型 CLI 重编译重叠，保留原记录但以 r2/r3/r4 汇总。\n\n{table(perf,['mode','n','median_seconds','min_seconds','max_seconds','ratio_to_MST','peak_rss_GiB'])}\n![完整流程耗时与内存](../figures/performance.png)\n\nMST 使用原生 KSSD，新增模式使用 FracMinHash，采样密度也不同。因此这是用户工作流的资源比较，不能将全部时间差归因于后端聚类算法。MST 已缓存树的快速切分是另一种复用任务，不应与重新选代表或重新细分直接等同。各模式的 `sketch_seconds`、`index_seconds`、`selection_seconds` / `parent_seconds` / `refinement_seconds` 单独保留。\n\n## 固定预算代表\n\n默认优化全体输入的平均保留集合 Jaccard 距离，候选代表池为 4000；每轮增益在全体 208,753 个对象上计算。α>0 增加无监督粗簇权重，并改变一部分候选采样分布。下表 K=200 为三个选择种子的均值；不能将 α 的全部差异归因于权重。\n\n{table(bc)}\n![覆盖、代表物种数与宏平均覆盖](../figures/budget_tradeoffs.png)\n\nK=50/200/1000、种子 42/123/2026、α=0/0.5/1、random/farthest 的原始结果与标准差见 [budget_seed_summary.tsv](budget_seed_summary.tsv)。α=1 是协议允许的探索性敏感性分析。Farthest 的目标是最坏距离；当大量对象与当前代表零重叠时，这个目标会出现大量并列值，不能拿其低总体覆盖率当成算法实现错误。\n\n默认 K=200 的惰性增益评估为 {int(budget_stats.actual_gain_evaluations):,} 次，朴素逐轮全部候选需要 {int(budget_stats.naive_gain_evaluations):,} 次。独立直接比较全部 41,750,600 个输入—代表组合后，最近代表距离最大差异低于 3e-16。该检查不建立矩阵。\n\n## 严格细分的收益与代价\n\n自动父簇 {int(strict_stats.parent_groups):,} 个，严格细分后 {int(strict_stats.strict_groups):,} 个；{len(splits)} 个父簇发生细分。对父簇中全部 {audit['parent_pairs']:,} 个成员对，用独立双指针交集、双精度、零阈值容差核对：违规 {bad:,} → **0**。\n\n代价是拆开 {removed:,} 个原来同簇的成员对，其中 {removed-bad:,} 对本身已满足距离阈值；它们因最终划分的一致性及 first-fit 细分顺序被分开。本方法不保证最少簇或最小拆分代价。\n\n{table(q)}\n\n严格模式的 pairwise F1 不必优于 Greedy：其核心输出要求是零直径违规。分类真值同时含大量单例，且常见物种主导 pairwise 指标，所以另报告属级、物种级、宏平均 best-match F1 和验证子集结果，见 [clustering_metrics.tsv](clustering_metrics.tsv)、[classwise_quality.tsv](classwise_quality.tsv)。所有标签仅用于事后评价。\n\n## 已证实的数据观察\n\n最大违规父簇含 {int(top['size'])} 个双歧杆菌输入，贡献 {int(top.violating_pairs):,}/{bad:,}，即 {100*top.violating_pairs/bad:.2f}% 的违规成员对。它的代表与两个相距很远的端点均满足代表分配要求，体现出“都接近代表”与“任意两者都接近”的实际差别。50 对预先固定的病例/对照已经做了双向 FastANI；数据和逐方向缺失值全部保留，详见 [桥接案例](Bifidobacterium_case_zh.md) 和 [fastani_annotated.tsv](fastani_annotated.tsv)。这些是该数据集中的可复核观察，不是新物种或污染结论。\n\n{table(ani.reset_index())}\n\n## 剪枝与一致性核对\n\n{table(abi,['name','wall_seconds','peak_rss_GiB','posting_visits','exact_member_checks','certified_member_pairs','actual_gain_evaluations'])}\n\n全量原始与缓存输入、不同查询批大小、关闭大小剪枝、关闭严格证书的配对结果已逐项核对，见 [matched_equivalence.json](matched_equivalence.json)。初版父簇整表扫描仅作为优化历史保留，不纳入最终性能主表。原始命令、源码散列、GNU time、控制台输出都在各 run 目录。\n\n## 适用边界\n\n- 直径约束是保留哈希集合经 Mash 变换后的约束，不是 ANI 保证；严格模式不等价于全局 complete linkage。\n- 候选池限制代表选择；预算模式不是全局最优 k-medoids，也不保证每个成员都在阈值内。\n- 跨模式使用不同 Sketch；父簇与阈值变化会改变分组。额外提供相同旧 KSSD Greedy 父簇上的比较，区分父簇变化与细分方法变化。\n- 233 已在之前实验使用。本次为内部基准；按属哈希分出的 calibration/validation 是全局分组后的 transductive 评价，不能称外部独立泛化验证。993 个输入缺少属真值，属级评价排除它们并报告覆盖率。\n- 单机测试无清页缓存，重任务串行；噪声与未探索数据分布可能改变性能。剪枝没有消除最坏情况下的大量成对检查。\n- FastANI 无报告不等于 ANI=0；病例面板按违规挑选，不可外推全库异常比例。解释依据 [FastANI 官方文档](https://github.com/ParBLiSS/FastANI)。\n'''
    hist=f'''## 与前一阶段预算实验的历史对照\n\n{table(history[history.k==200])}\n旧方法在 4000 个样本中优化 medoids，再分配全量输入；新方法在 4000 个候选中选择代表，每次在全体输入上计算增益，并计入倒排索引构建。均复用相同 FracMinHash 数据。旧数据直接读取已完成的结果，没有重新建立距离矩阵。候选池的具体随机对象、优化算法和计时边界并不完全相同，故不能将全部加速或质量差异单独归因于倒排表。旧 BanditPAM 的迭代上限和独立 loss 核对记录仍保留在旧实验中。\n\n'''
    text=text.replace('## 严格细分的收益与代价',hist+'## 严格细分的收益与代价')
    text=text.replace('## 已证实的数据观察',f'''## 与旧局部 complete-linkage 的相同父簇比较\n\n以下两者使用完全相同的旧 KSSD Greedy 父簇。旧方法输出再次经过独立、双精度、零容差的无矩阵审计，因此约束核对口径一致；没有重新运行其距离矩阵构造。旧方法时间包含距离构造和 linkage，新方法时间包含局部倒排及细分。旧方法峰值 RSS 还包括其原流程的 Python 评价阶段，因此应结合实现内存结构解读。\n\n{table(matched)}\n\n两种算法的合并/插入顺序不同，不要求给出同一划分；目标是同时核对约束、细分代价和资源。\n\n## 已证实的数据观察''')
    k200=budget[budget.k==200].set_index('setting')
    pop=k200.loc['facility a=0'];balanced=k200.loc['facility a=0.5'];pure=k200.loc['facility a=1']
    recommendation=f'''## 当前使用建议\n\n- 默认保留 `--balance 0`：K=200 三种子平均覆盖 {100*pop.covered_at_mash_005_mean:.2f}%，代表物种 {pop.species_represented_mean:.1f} 个，宏平均物种覆盖 {100*pop.species_all_macro_coverage_005_mean:.2f}%。\n- `--balance 0.5` 的对应值为 {100*balanced.covered_at_mash_005_mean:.2f}%、{balanced.species_represented_mean:.1f}、{100*balanced.species_all_macro_coverage_005_mean:.2f}%；根据总体覆盖和粗群体均衡的目标选择。\n- α=1 在当前候选池/权重联动设置下，虽代表 {pure.species_represented_mean:.1f} 个物种，总体覆盖只有 {100*pure.covered_at_mash_005_mean:.2f}%，不作为默认设置。代表物种数量不能单独代替有效覆盖评价。\n- `clust-strict` 适合确实需要簇内所有成员满足距离上限的场景；普通去冗余或反复调整阈值仍应按任务选择 Greedy/MST。\n\n'''
    text=text.replace('## 适用边界',recommendation+'## 适用边界')
    sensitivity=[]
    for name in ['strict_cached_d003','strict_cached_d005','strict_cached_d008']:
        job=jobs[jobs.name==name].iloc[0]
        score=scores[(scores['method']==name)&scores.scope.eq('all')&scores.level.eq('species')].iloc[0]
        macro=quality[(quality['method']==name)&quality.scope.eq('all')&quality.level.eq('species')].iloc[0]
        check=json.loads((REPORTS/(name+'.audit.json')).read_text())
        sensitivity.append(dict(distance=job.distance,clusters=int(score.clusters),pair_f1=score.pair_f1,
            macro_best_match_f1=macro.macro_best_match_f1,refinement_seconds=job.refinement_seconds,
            violating_pairs_before=check['parent_violating_pairs'],violating_pairs_after=check['refined_violating_pairs']))
    sensitivity=pd.DataFrame(sensitivity);sensitivity.to_csv(REPORTS/'strict_threshold_sensitivity.tsv',sep='\t',index=False)
    text=text.replace('## 与旧局部 complete-linkage 的相同父簇比较',f'''## 固定父簇的阈值敏感性\n\n三项均在默认 24,727 个父簇中细分；下表时间仅为细分阶段，排除父簇生成/加载。所有阈值输出都经过穷举审计。0.05 是预先固定的默认值，没有用验证集或 ANI 面板挑选阈值。\n\n{table(sensitivity)}\n\n## 与旧局部 complete-linkage 的相同父簇比较''')
    ablation_notes='''单次配对消融显示：预算模式关闭大小界检查后为 13.89 秒，默认为 17.40 秒；更少的计算操作不一定抵消检查本身的开销，这一差异尚未做独立多次重复。将惰性查询批从 32 改为 8 虽减少增益计算次数，却用时 24.16 秒，体现批处理并行效率的取舍。严格模式 8 线程为 116.56 秒，64 线程为 114.86 秒；大父簇限制了此数据上的并行收益。所有这些设置的结果均已配对核对。\n\n'''
    text=text.replace('## 当前使用建议',ablation_notes+'## 当前使用建议')
    (REPORTS/'REPORT_zh.md').write_text(text)
    (ROOT/'STATUS.md').write_text('# 报告已生成，正在做最终产物核对\n\n报告：reports/REPORT_zh.md\n')
    print('REPORT',REPORTS/'REPORT_zh.md',flush=True)

if __name__=='__main__':main()
