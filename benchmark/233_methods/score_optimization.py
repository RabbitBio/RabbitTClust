"""Post-run scoring and independent streaming audit for the optimization study."""
import ctypes as ct
import csv
import json
import re
import time
import numpy as np
import pandas as pd
from optimize_facility import BASE, ROOT, compare


def summary(folder):
    with (folder/'clusters.summary.tsv').open() as stream:
        values=dict(csv.reader(stream,delimiter='\t'))
    values.pop('metric',None)
    for key,value in values.items():
        try:values[key]=float(value)
        except ValueError:pass
    return values


def main():
    output=ROOT/'reports';output.mkdir(exist_ok=True)
    manifest=pd.read_csv(BASE/'data/manifest.tsv',sep='\t',dtype={'species':str,'genus':str},keep_default_na=False)
    records=[]
    names=['baseline_all_k2000','optimized_all_k2000','optimized_v2_all_k2000','optimized_v2_all_k20000',
           'optimized_v2_raw_all_k20000']
    for name in names:
        folder=ROOT/'runs'/name
        job=json.loads((folder/'job.json').read_text());assert job['returncode']==0
        members=pd.read_csv(folder/'clusters.members.tsv',sep='\t',keep_default_na=False)
        reps=pd.read_csv(folder/'clusters.representatives.tsv',sep='\t').node_id.to_numpy(dtype=np.uint32)
        assert np.array_equal(members.node_id,np.arange(len(manifest)))
        assert np.array_equal(members.path,manifest.path)
        distance=members.jaccard_distance.to_numpy()
        covered=members.mash_distance.to_numpy()<=.05
        peak=re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)',(folder/'time.txt').read_text())
        record={'name':name,'wall_seconds':job['elapsed_seconds'],
            'peak_rss_gib':int(peak[1])/1024**2,**summary(folder),
            'coverage_mash_005':float(covered.mean()),
            'p95_jaccard_distance':float(np.quantile(distance,.95)),
            'p99_jaccard_distance':float(np.quantile(distance,.99)),
            'maximum_jaccard_distance':float(distance.max()),
            'zero_overlap_fraction':float(np.mean(distance==1))}
        for level in ['species','genus']:
            valid=manifest[level].str.fullmatch(r'[1-9][0-9]*').to_numpy()
            truth=manifest[level].to_numpy();counts=manifest.loc[valid,level].value_counts()
            rare=set(counts[counts<=5].index)
            chosen=set(truth[reps[valid[reps]]])
            by_class=pd.DataFrame({'taxid':truth[valid],'covered':covered[valid]}).groupby('taxid').covered.mean()
            record[level+'_represented']=len(chosen)
            record[level+'_rare_le5_represented']=len(chosen&rare)
            record[level+'_macro_coverage_005']=float(by_class.mean())
        records.append(record)
    pd.DataFrame(records).to_csv(output/'resources_quality.tsv',sep='\t',index=False)
    (output/'resources_quality.json').write_text(json.dumps(records,indent=2)+'\n')

    small=ROOT/'runs/optimized_v2_all_k2000';large=ROOT/'runs/optimized_v2_all_k20000'
    checks={'full_k2000_identical':compare(ROOT/'runs/baseline_all_k2000',small)}
    checks['raw_k20000_identical']=compare(large,ROOT/'runs/optimized_v2_raw_all_k20000')
    for filename in ['clusters.gains.tsv','clusters.representatives.list']:
        left=(small/filename).read_text().splitlines()
        right=(large/filename).read_text().splitlines()
        checks[filename+'_prefix_equal']=left==right[:len(left)]
        assert checks[filename+'_prefix_equal']

    # No N x K matrix: stream exact sorted-set intersections for 512 fixed
    # sample objects against all 20,000 representatives, independently of CSR.
    prior=BASE.parent/'RabbitTClust_233_indexed_20261103'
    library=ct.CDLL(str(prior/'build/audit_kernel.so'))
    offsets=np.load(BASE/'data/offsets.npy',mmap_mode='r')
    hashes=np.load(BASE/'data/hashes.npy',mmap_mode='r')
    reps=pd.read_csv(large/'clusters.representatives.tsv',sep='\t').node_id.to_numpy(dtype=np.uint32)
    sample=np.sort(np.random.default_rng(777).choice(len(manifest),512,replace=False)).astype(np.uint32)
    expected=1-pd.read_csv(large/'clusters.members.tsv',sep='\t').jaccard_distance.to_numpy()[sample]
    observed=np.zeros(len(sample));ptr=lambda x:ct.c_void_p(x.ctypes.data)
    started=time.perf_counter()
    library.audit_assignment(ct.c_uint64(len(sample)),ptr(sample),ct.c_uint64(len(reps)),ptr(reps),
        ptr(offsets),ptr(hashes),ptr(observed),ct.c_int(64))
    maximum_error=float(np.max(np.abs(observed-expected)));assert maximum_error<1e-14
    checks['independent_assignment_audit']={'sampled_objects':len(sample),'representatives':len(reps),
        'pair_checks':len(sample)*len(reps),'maximum_error':maximum_error,
        'seconds':time.perf_counter()-started,'sample_seed':777,'exhaustive':False,'distance_matrix_entries':0}
    (output/'verification.json').write_text(json.dumps(checks,indent=2)+'\n')
    old,trial,new,large_result,raw=records
    lines=['# 233 全候选 Facility Location 优化实测',
        '', '数据：208,753个基因组，全部作为候选；k=20、scaled=10000、seed=42、balance=0、64线程。',
        '处理器为 Intel Xeon Platinum 8375C，构建使用本机 AVX-512。各生产测量串行执行；以下为单次实测，并非多次均值。',
        '', '| 运行 | 代表数 | 总耗时/s | 选择阶段/s | 峰值内存/GiB | 精确增益求值 |',
        '|---|---:|---:|---:|---:|---:|']
    labels=['修改前基线，缓存','首次尝试，缓存','最终优化，缓存','最终优化，缓存','最终优化，FASTA完整流程']
    for label,r in zip(labels,records):
        lines.append(f"| {label} | {int(r['representatives']):,} | {r['wall_seconds']:.2f} | "
            f"{r['selection_seconds']:.2f} | {r['peak_rss_gib']:.3f} | {int(r['actual_gain_evaluations']):,} |")
    lines.extend(['',f"相同缓存、相同2,000代表输出下，最终版较旧版加速 **{old['wall_seconds']/new['wall_seconds']:.2f}倍**。"
        '首次尝试虽然减少查询，却未加速；保留该阴性结果。此次没有测量旧版20,000代表耗时，不能把之前20–40分钟外推当作实测基线。',
        '',f"最终版缓存流程从2,000增加到20,000代表，耗时增加 {large_result['wall_seconds']/new['wall_seconds']:.2f}倍，"
        f"精确增益求值增加 {large_result['actual_gain_evaluations']/new['actual_gain_evaluations']:.2f}倍。"
        '这是233数据上的观察，不构成时间随K次线性增长的理论保证。',
        '',f"完整FASTA流程实测 {raw['wall_seconds']:.2f}秒，其中Sketch构建 {raw['sketch_seconds']:.2f}秒。"
        '比较用户的Greedy两分多钟时应使用完整流程，不能只使用缓存计时；两者的选择目标和所用Sketch表示也需要区分。',
        '', '## 实现改动', '',
        '- 通过哈希聚合上界延后首次精确评分；保留全体输入的候选资格。',
        '- 每轮按1、4、16、64、128自适应刷新；固定多查询线程组，减少重复调度。',
        '- 复用同轮已计算的交集计数，避免接受代表时再次查询。',
        '- 经完整集合核对后共享相同Sketch候选的评分，保持最低ID决胜；全部208,753个对象仍按原权重进入目标。',
        '- 使用AVX-512完整倒排计数，减少时间戳数组访问，保留标量首次命中顺序和浮点求和顺序。',
        '', f"233有 {int(new['duplicate_candidate_sketches']):,}个重复候选Sketch，实际不同候选Sketch为 "
        f"{int(new['unique_candidate_sketches']):,}。这表示保留Sketch相同，不表示原始序列相同。",
        '没有建立距离矩阵，也没有截断倒排列表或用近邻图替换原目标。总加速来自上述组合；没有用本次整体对照声称各优化的独立加速倍数。',
        '', '## 输出和独立核查', '',
        '- 3项CTest、3项CLI测试通过；233的4,096对象子集三组实验，各7类输出与旧版逐字节相同。',
        '- 全量K=2,000的候选、代表顺序、逐轮增益、簇归属和距离输出与旧版逐字节相同。',
        '- K=20,000的前2,000个代表及增益与K=2,000一致。',
        '- K=20,000完整FASTA流程与缓存流程的6类核心输出逐字节相同。',
        f"- 独立双指针集合交集核查512个固定随机对象与全部20,000代表，共10,240,000对，最大最近代表相似度误差 {maximum_error:.3g}。这是抽样核查，非全N×K穷举。",
        '', '## 代表质量', '',
        '| 预算 | 平均最近代表Jaccard距离 | Sketch Mash≤.05覆盖率 | 代表涉及物种 | 代表涉及属 |',
        '|---|---:|---:|---:|---:|'])
    for r in [new,large_result]:
        lines.append(f"| {int(r['representatives']):,} | {r['mean_jaccard_distance']:.6f} | "
            f"{r['coverage_mash_005']:.2%} | {r['species_represented']:,} | {r['genus_represented']:,} |")
    lines.extend(['', '分类真值仅用于事后评价，未进入选择或候选构建。Sketch距离和覆盖率不直接等于真实ANI保证。',
        '', '## 复现和文件', '',
        '仓库脚本：`benchmark/233_methods/optimize_facility.py`，阶段依次为baseline、v2_2000、v2_20000、v2_raw20000；'
        '旧试验optimized2000对应保存于version1的历史二进制。计分和独立核查为`score_optimization.py`。',
        '各运行目录保留job.json、time.txt、console.log、provenance.json、clusters.summary.tsv和clusters.progress.tsv。'
        '本目录的resources_quality.json/tsv、verification.json、build_provenance.json保存汇总和验证证据。',
        '', '默认方法仍为经典Facility Location惰性贪心，新增部分是等价计算优化。最坏情况仍可能有O(KM)次增益求值，'
        '没有宣称全局最优、无条件近线性复杂度或经典算法本身的原创性。'])
    (output/'REPORT_zh.md').write_text('\n'.join(lines)+'\n')
    print(pd.DataFrame(records)[['name','wall_seconds','mean_jaccard_distance','coverage_mash_005',
        'species_represented','genus_represented']].to_string(index=False))
    print(json.dumps(checks['independent_assignment_audit']))


if __name__=='__main__':main()
