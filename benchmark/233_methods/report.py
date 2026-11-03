"""Generate self-contained method findings from completed, audited artifacts."""
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from run import BASE,OLD,ROOT,REPO

def table(frame,columns,formats=None):
    formats=formats or {};rows=['| '+' | '.join(columns.values())+' |','| '+' | '.join(['---']*len(columns))+' |']
    for _,r in frame.iterrows():
        values=[]
        for key in columns:
            value=r[key]
            values.append(formats[key](value) if key in formats else str(value))
        rows.append('| '+' | '.join(values)+' |')
    return '\n'.join(rows)

def main():
    budget=pd.read_csv(ROOT/'reports/budget.tsv',sep='\t');strict=pd.read_csv(ROOT/'reports/strict.tsv',sep='\t')
    audits=json.loads((ROOT/'reports/independent_audits.json').read_text())
    checks=json.loads((ROOT/'reports/paired_checks.json').read_text())
    assert all(checks.values()) and all(a.get('final_violations',0)==0 for a in audits)
    full=budget[(budget.n==208753)&~budget.name.str.startswith('exploratory_')].copy()
    exploratory=budget[budget.name.str.startswith('exploratory_')].copy()
    small=budget[budget.n!=208753].copy()
    full['configuration']=full.name.str.replace(r'_s\d+$','',regex=True)
    numeric=['coverage_005','candidate_ceiling_coverage_005','mean_jaccard_distance',
             'species_represented','species_candidate_rare_taxa','species_rare_fully_uncovered_by_pool',
             'species_rare_fully_uncovered_after_selection','species_macro_coverage_005','species_pool_macro_coverage_005',
             'wall_seconds','algorithm_seconds','selection_seconds','peak_rss_GiB','actual_gain_evaluations',
             'p95_jaccard_distance','p99_jaccard_distance','maximum_jaccard_distance']
    grouped=full.groupby('configuration')[numeric].mean().reset_index()
    counts=full.groupby('configuration').size();assert (counts==3).all()
    grouped.to_csv(ROOT/'reports/budget_3seed_means.tsv',sep='\t',index=False)
    configurations=['uniform','mixed','stratified','representatives']
    candidates=grouped.set_index('configuration').loc[[f'facility_{p}_m4000_a0' for p in configurations]].reset_index()
    candidates['policy']=configurations
    scales=grouped[grouped.configuration.str.match(r'facility_uniform_m(500|2000|4000|8000)_a0')].copy()
    scales['m']=scales.configuration.str.extract(r'_m(\d+)_')[0].astype(int);scales=scales.sort_values('m')
    weights=grouped.set_index('configuration').loc[['facility_mixed_m4000_a0',
        'facility_fixedmixed_m4000_a05','facility_fixedmixed_m4000_a1']].reset_index()
    weights['alpha']=[0,.5,1]
    strictfull=strict[strict.n==208753].copy()
    case=pd.read_csv(ROOT/'reports/case96_comparison.tsv',sep='\t');caseinfo=json.loads((ROOT/'reports/case96.json').read_text())
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.4),layout='constrained')
    x=np.arange(len(candidates));w=.35
    axes[0].bar(x-w/2,candidates.candidate_ceiling_coverage_005*100,w,label='All M candidates: ceiling',color='#94b8d7')
    axes[0].bar(x+w/2,candidates.coverage_005*100,w,label='Selected K=200',color='#265d8c')
    axes[0].set(xticks=x,xticklabels=configurations,ylabel='Genomes covered at Mash <= .05 (%)',title='Candidate construction (M=4,000, alpha=0)')
    axes[0].tick_params(axis='x',rotation=12);axes[0].legend(fontsize=8)
    axes[1].plot(scales.m,scales.candidate_ceiling_coverage_005*100,'o-',label='Candidate ceiling',color='#94b8d7')
    axes[1].plot(scales.m,scales.coverage_005*100,'s-',label='Selected K=200',color='#265d8c')
    axes[1].set(xlabel='Uniform candidate count M',ylabel='Genomes covered (%)',title='Larger pools: diminishing selected coverage')
    axes[1].legend(fontsize=8)
    for ax in axes:ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
    for suffix in ['png','svg']:fig.savefig(ROOT/'figures'/('candidate_ceiling.'+suffix),dpi=180)
    plt.close(fig)
    primary=strictfull[~strictfull.name.str.endswith('no_certificates')].copy()
    primary['label']=primary.name.str.replace('strict_','',regex=False)
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.2),layout='constrained')
    axes[0].plot(primary.label,primary.clusters,'o',color='#438a7b');axes[0].set(ylabel='Output clusters',title='Fixed parents and anchor; different remaining order')
    axes[0].tick_params(axis='x',rotation=22)
    axes[1].bar(primary.label,primary.removed_parent_pairs/1e6,color='#ba7545');axes[1].set(ylabel='Parent pairs separated (millions)',title='Every output passes the exact Sketch threshold audit')
    axes[1].tick_params(axis='x',rotation=22)
    for suffix in ['png','svg']:fig.savefig(ROOT/'figures'/('strict_order.'+suffix),dpi=180)
    plt.close(fig)
    pct=lambda x:f'{100*x:.2f}%';f3=lambda x:f'{x:.3f}';f2=lambda x:f'{x:.2f}';integer=lambda x:f'{x:,.0f}'
    ct=table(candidates,{'policy':'候选策略','candidate_ceiling_coverage_005':'候选覆盖上限','coverage_005':'K=200实际覆盖',
        'mean_jaccard_distance':'平均Jaccard距离','species_represented':'代表覆盖物种数','wall_seconds':'缓存任务秒'},
        {'candidate_ceiling_coverage_005':pct,'coverage_005':pct,'mean_jaccard_distance':f3,'species_represented':f2,'wall_seconds':f2})
    st=table(scales,{'m':'候选数M','candidate_ceiling_coverage_005':'候选覆盖上限','coverage_005':'K=200实际覆盖',
        'mean_jaccard_distance':'平均Jaccard距离','wall_seconds':'缓存任务秒'},
        {'m':integer,'candidate_ceiling_coverage_005':pct,'coverage_005':pct,'mean_jaccard_distance':f3,'wall_seconds':f2})
    wt=table(weights,{'alpha':'权重alpha','candidate_ceiling_coverage_005':'相同候选覆盖上限','coverage_005':'K=200实际覆盖',
        'mean_jaccard_distance':'无权平均Jaccard距离','species_represented':'代表覆盖物种数','species_macro_coverage_005':'物种宏平均覆盖'},
        {'candidate_ceiling_coverage_005':pct,'coverage_005':pct,'mean_jaccard_distance':f3,'species_represented':f2,'species_macro_coverage_005':pct})
    ost=table(strictfull,{'name':'运行','clusters':'簇数','removed_parent_pairs':'被拆开的父簇成员对',
        'species_same_truth_pairs_removed':'其中同物种成员对','coassigned_pair_jaccard_vs_anchor':'与anchor共同成员对Jaccard',
        'species_pair_f1':'物种pair-F1','wall_seconds':'缓存任务秒'},
        {k:integer for k in ['clusters','removed_parent_pairs','species_same_truth_pairs_removed']}|
        {'coassigned_pair_jaccard_vs_anchor':lambda x:f'{x:.6f}','species_pair_f1':lambda x:f'{x:.6f}','wall_seconds':f2})
    worktab=table(strictfull,{'name':'运行','exact_member_checks':'实际成员核查',
        'certified_member_pairs':'证书直接通过的成员关系','posting_visits':'posting访问',
        'refinement_seconds':'细化秒','peak_rss_GiB':'峰值GiB'},
        {'exact_member_checks':integer,'certified_member_pairs':integer,'posting_visits':integer,
         'refinement_seconds':f2,'peak_rss_GiB':f3})
    rc=strictfull.set_index('name').loc['strict_random_s42']
    rn=strictfull.set_index('name').loc['strict_random_s42_no_certificates']
    work_interpretation=f'同一random seed42下，开启证书使实际成员检查减少{100*(1-rc.exact_member_checks/rn.exact_member_checks):.2f}%，但任务耗时为{rc.wall_seconds:.2f}秒，关闭时为{rn.wall_seconds:.2f}秒，没有观察到速度改善。单次计时的微小差异不作显著性判断；该结果提示证书维护/检查成本与成员顺序必须一起评估。默认anchor顺序的前轮配对实验则观察到明显加速，两种现象不矛盾。'
    smalltab=table(small,{'name':'子集配置','n':'N','k':'K','m':'M','mean_jaccard_distance':'平均Jaccard距离',
        'coverage_005':'实际覆盖','candidate_ceiling_coverage_005':'候选覆盖上限'},
        {'n':integer,'k':integer,'m':integer,'mean_jaccard_distance':f3,'coverage_005':pct,'candidate_ceiling_coverage_005':pct})
    casetab=table(case,{'method':'方法','clusters':'簇数','retained_pairs':'保留成员对','violations':'阈值违例','species_pair_f1':'物种pair-F1'},
        {'clusters':integer,'retained_pairs':integer,'violations':integer,'species_pair_f1':f3})
    raretab=table(candidates,{'policy':'候选策略','species_candidate_rare_taxa':'候选中稀有物种数',
        'species_rare_fully_uncovered_by_pool':'候选池不能覆盖的稀有物种数',
        'species_rare_fully_uncovered_after_selection':'选择后仍无覆盖的稀有物种数',
        'species_pool_macro_coverage_005':'候选物种宏平均覆盖','species_macro_coverage_005':'选择后物种宏平均覆盖'},
        {'species_candidate_rare_taxa':f2,'species_rare_fully_uncovered_by_pool':f2,
         'species_rare_fully_uncovered_after_selection':f2,'species_pool_macro_coverage_005':pct,'species_macro_coverage_005':pct})
    lo=primary.clusters.min();hi=primary.clusters.max()
    strict_audits=[a for a in audits if a['kind']=='strict']
    parent_interpretation=('这说明父簇约束排除了一部分潜在合并，但并不表示这些对象可全部放入一个直径受限簇。'
        if caseinfo['crossing_parent_compatible_pairs'] else
        '此例没有产生跨父簇兼容对，不能据它声称父簇限制增加了拆分；父簇影响仍需结合前轮不同父簇来源的全量对照和理论边界。')
    order_case_text=''
    if (ROOT/'reports/order_affected_parents.json').exists():
        oc=json.loads((ROOT/'reports/order_affected_parents.json').read_text())[0]
        row=pd.read_csv(ROOT/'reports/order_affected_parents.tsv',sep='\t').iloc[0]
        split=lambda name:' + '.join(f'{x:,}' for x in oc['orders'][name])
        order_case_text=f'''### 新的计算现象：更少的簇，可能拆开更多兼容成员对

事后按anchor与random42的额外拆分差定位到父簇{oc['parent']}：{int(row['size']):,}个对象中只有{int(row['threshold_violations'])}个成员对超过阈值，原真值中{int(row['most_common_species_count']):,}个对象属于species taxid {int(row['most_common_species'])}。anchor得到两个子簇，大小为{split('anchor_s42')}；random42得到三个子簇，大小为{split('random_s42')}。两者均零违例，但后者少拆开{int(row['anchor_minus_random42_separated_pairs']):,}个父簇成员对。

因此，簇数更少不等于连带拆分更少，整体共同成员对Jaccard接近1也可能掩盖超过百万对关系的差异。这是根据结果定位的探索性计算案例，尚不据此赋予对象新的生物学解释。详情见 [受影响父簇表](order_affected_parents.tsv) 和 [各顺序子簇大小](order_affected_parents.json)。后续严格方法改进可以具体研究“定位少量冲突对象、保留大的兼容核心，同时维持安全证书与计算成本”，而不是继续增加算法种类。
'''
    exploratory_text=''
    if len(exploratory):
        e=exploratory.iloc[0]
        baseline_budget=full[full.name=='facility_uniform_m4000_a0_s42'].iloc[0]
        exploratory_text=f'''### 探索性补充：让全部父簇都有候选代表

在27组预算实验完成后，依据均衡抽样遗漏大型父簇的现象，另执行了[完整父簇候选池对照](../../../RabbitTClust/benchmark/233_methods/EXPLORATORY.md)。候选恰好包含全部24,727个Greedy父簇中心，因此候选池在原阈值下应能覆盖全部对象；实测候选覆盖为{pct(e.candidate_ceiling_coverage_005)}。

从中选择K=200后，实际覆盖{pct(e.coverage_005)}、平均Jaccard距离{e.mean_jaccard_distance:.6f}、代表覆盖{e.species_represented:.0f}个物种；缓存任务{e.wall_seconds:.2f}秒，峰值{e.peak_rss_GiB:.3f}GiB，增益求值{e.actual_gain_evaluations:,.0f}次。候选池覆盖全部对象并不意味着选出200个后也全部覆盖，也不保证平均目标优于随机候选中的更典型对象。此处为一个确定性候选集合的单次探索运行，与三种子平均表分开报告，不作计时显著性结论。

虽然候选数从4,000增至24,727，总posting访问却从seed42均匀候选的{baseline_budget.posting_visits:,.0f}降至{e.posting_visits:,.0f}；实际增益求值次数反而增加。这个工作量对照说明，计算成本取决于候选的哈希出现频率和重复邻域，不能只用候选数预测。现有池保证阈值覆盖但平均代表质量较差，下一步候选方法应同时控制这种计算负载和父簇内的代表质量。
'''
    text=f'''# 233：候选、权重与严格一致性方法验证补充报告

日期：2026-11-03。输入为233.list对应的208,753个基因组，真值来自用户指定的233_species_groundtruth和233_genus_groundtruth。代码与方法说明见 [方法证明](../../../RabbitTClust/benchmark/233_methods/METHODS_zh.md)，实验设计见 [运行前协议](../../../RabbitTClust/benchmark/233_methods/PROTOCOL.md)。

## 主要结论

本轮将候选池构建和目标权重拆开，增加候选覆盖上限，并固定父簇评估处理顺序。原协议全量预算配置27个、全量严格配置7个、小规模配置11个，共45个生产任务；另有{len(exploratory)}个完整父簇候选池的探索性任务，独立参考和审计另计。全部生产方法使用倒排索引，无距离矩阵。

候选池扩大改善其理论可覆盖范围，但固定K=200后的收益明显更小。单纯跨父簇均衡抽样会漏掉占据大量样本的父簇；“稀有代表更多”不能替代总体代表质量。冻结同一混合候选池后，alpha=1仍明显损失总体覆盖，说明此前的差异确有目标权重因素，并非只有抽样变化。

固定同一24,727个父簇和anchor后，六种成员顺序得到{lo:,.0f}–{hi:,.0f}个簇。输出均通过独立全部父簇成员对审计。默认anchor顺序更快，却比部分较慢顺序拆开更多原本兼容的成员关系；簇数接近并不代表额外拆分代价接近。

## 1. 运行与解释边界

全部方法加载同一k=20、scaled=10,000、seed=42的已有Sketch缓存。本报告时间包含缓存加载、索引、选择/细化和输出，**不包含重新读取FASTA构建Sketch**。全量任务64线程，小子集8线程；主生产任务串行运行。预算主对照均值来自每配置三种随机种子的一次运行，而非三次相同命令重复，不能当作严格计时置信区间；严格模式每种具体顺序运行一次，随机顺序有三个种子，小规模参照也为单次。少量单线程汇总与文件准备曾与预算队列重叠，细微时间差不作强结论。

上一轮完整FASTA工作流三次中位数：MST214.18秒、默认预算代表127.39秒、严格一致性228.70秒；Sketch表示/参数实现不同，因此该对比反映完整模式成本，不能直接归因于后端算法。见 [前轮完整报告](../../RabbitTClust_233_indexed_20261103/reports/REPORT_zh.md)。本轮新增候选诊断不是新的全流程计时。

## 2. 固定无权目标：候选策略改变了什么

以下均M=4,000、K=200、alpha=0，表为种子42/123/2026的均值。覆盖阈值为保留Sketch上的Mash<=.05。候选上限指允许使用全部M个候选时可覆盖的对象比例，不是最佳K子集的结果。

{ct}

![候选池上限与选择后覆盖](../figures/candidate_ceiling.png)

稀有物种定义为全233真值中最多5个对象的物种。下表同时区分“候选里有这个物种”和“该物种有对象在距离阈值内被覆盖”，不将分类标签数量直接解释为遗传多样性。

{raretab}

stratified和representatives对24,727个父簇近似均衡取4,000个，抽中大型父簇的概率并不随其对象数量增加，所以不能自动服务于以对象总数加权的Facility目标。这是该具体采样规则的失败案例，不能泛化为一切分层抽样都不好。候选设计应同时维持常见群体覆盖与少数群体进入候选的机会；新的方法需要独立验证，当前不据此直接宣称原创算法。

## 3. 候选规模：覆盖上限增长与实际收益

{st}

不同M的uniform池在同一种子下来自同一打乱序列前缀，因此嵌套。候选池覆盖上限随M不下降；贪心选择后的F值并不由“候选更多”自动获得单调改善定理，本表只报告实测。P95、P99和最大Jaccard距离记录在 [全部预算指标](budget.tsv)；零交集较多时这些尾部指标会饱和为1，应与零交集比例、宏平均覆盖共同解释。

{exploratory_text}

## 4. 固定同一候选池：只改变目标权重

每种子先固定mixed的4,000个路径，随后仅改变alpha。六组候选文件和候选最大相似度逐项一致，已自动检查。

{wt}

alpha=1均衡的是Sketch父簇而非真实物种。更高代表物种数和更低总体覆盖可以同时发生。应按下游成本与目标选择权重，不能预设加权一定优于默认目标；默认仍为alpha=0。

## 5. 全候选小规模参照

子集N=256/1,024/4,096由固定随机排列生成，不读取真值。各自固定K=20/50/100，以M=N的完整候选惰性贪心作参照。全候选贪心也不是精确最优，本文不将相对它的差值称为真实最优性差距。

{smalltab}

## 6. 固定父簇的顺序实验

所有顺序保持同一选定anchor位于第一位，只改变后续成员。这是条件顺序实验，尚未涵盖任意首成员或anchor算法。严格模式的物种pair-F1不一定高于普通Greedy；零Sketch阈值违例和分类召回之间存在实际代价。

{ost}

排序也会改变块共同核心与半径证书的命中情况。以下是实际工作量；证书计数是执行中的成员关系接受量，不能直接替代最终去重后的簇内成员对数。

{worktab}

{work_interpretation}

![严格模式顺序影响](../figures/strict_order.png)

七个全量输出各检查{strict_audits[0]['parent_pair_checks']:,}个父簇成员对：原始45,134个Sketch超阈值成员对在各输出中均被拆开，最终违例均为0。random seed42关闭证书后分区逐项相同，验证剪枝保持该固定顺序的语义。不同顺序相互之间无需相同。

同物种成员对被拆开是相对父簇的分类召回代价，其中既可能包括本身超过阈值的对象对，也可能包括受First-Fit划分连带拆开的阈值内对象对；不能把这一数值全解释成算法错误。

{order_case_text}

## 7. 父簇与Complete-linkage的小规模对照

探索性案例取前轮341对象桥接父簇中的固定96个对象（含原代表）。两个First-Fit配置均检查全部可用anchor候选（最多96个），避免仅改变父簇成员排列就改变原四点anchor候选。重新Greedy产生{caseinfo['greedy_parent_count']}个父簇，存在{caseinfo['crossing_parent_compatible_pairs']:,}个跨父簇但满足距离阈值的对象对。{parent_interpretation}

{casetab}

Complete-linkage逐次重算当前簇间最大距离，不保存成对矩阵，仅作为小规模语义与质量参照；其Python时间不用于算法加速结论。四种结果都独立核查所有保留成员对。该案例预先根据已有异常关系选取，不能推断全体数据中的发生率。

## 8. 正确性、性能证据与创新表述

- {len(checks)}项配对检查全部通过，含旧默认预算结果不变、固定池与池上限相同、旧严格分区保持、随机顺序证书开关一致。
- {len(strict_audits)}个全量严格输出完成独立双指针全部父簇成员对核查，零阈值违例。候选上限另对每策略固定512个对象与全部4,000个候选作直接比较；探索性完整父簇池则比较512×24,727对。这是抽样核查，未称为全N审计。小型原生测试则对全部fixture对象使用独立集合oracle。
- CTest三项通过，CLI缓存/候选列表/无效输入测试通过；完整命令、源文件和二进制摘要见各runs目录。
- 新增机制包括目标/候选解耦、复用初始化倒排查询的候选上限诊断、可重复顺序控制。原有半径及块交集证书已补充数学证明和复杂度边界。
- 经典Facility Location、惰性贪心、分层抽样、Jaccard度量界及First-Fit不作原创主张。论文技术贡献应具体落在Sketch计算组织、可核查的安全证书组合及减少实际计算的证据上，仍需外部数据与更完整相关工作检索确认独立创新性。

原始汇总：[资源](resources.tsv)、[预算全指标](budget.tsv)、[三种子均值](budget_3seed_means.tsv)、[严格全指标](strict.tsv)、[配对核查](paired_checks.json)、[独立审计](independent_audits.json)、[96对象对照](case96_comparison.tsv)。
'''
    (ROOT/'reports/REPORT_zh.md').write_text(text)
    complete=dict(production_jobs=len(budget)+len(strict),full_budget_jobs=len(full),exploratory_budget_jobs=len(exploratory),small_budget_jobs=len(small),
        strict_jobs=len(strictfull),small_strict_jobs=len(strict)-len(strictfull),paired_checks=len(checks),
        strict_exhaustive_audits=len(strict_audits),pool_sample_audits=sum(a['kind']=='candidate_ceiling' for a in audits),
        distance_matrix_entries=0)
    assert complete['production_jobs']==45+len(exploratory),complete
    (ROOT/'reports/integrity.json').write_text(json.dumps(complete,indent=2)+'\n')
    print(json.dumps(complete,indent=2),flush=True)

if __name__=='__main__':main()
