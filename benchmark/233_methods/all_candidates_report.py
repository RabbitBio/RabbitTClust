"""Summarize the single full-candidate timing and output integrity."""
import csv
import json
from pathlib import Path
from all_candidates import ROOT,METHODS,BASE

def read_summary(folder):
    with (folder/'clusters.summary.tsv').open() as f:return dict(csv.reader(f,delimiter='\t'))

def read_quality(folder):
    count=covered=0;mean_loss=0.
    with (folder/'clusters.members.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            assert int(row['node_id'])==count
            count+=1;covered+=float(row['mash_distance'])<=.05
            mean_loss+=float(row['jaccard_distance'])
    return dict(n=count,coverage=covered/count,mean_jaccard_distance=mean_loss/count)

def main():
    folder=ROOT/'runs/all_candidates_k200';timing=json.loads((ROOT/'reports/timing.json').read_text())
    stat=timing['summary'];quality=read_quality(folder)
    assert quality['n']==208753
    with (folder/'clusters.candidates.tsv').open() as f:
        count=0
        for row in csv.DictReader(f,delimiter='\t'):
            assert int(row['node_id'])==count;count+=1
        assert count==208753
    with (folder/'clusters.representatives.tsv').open() as f:reps=[int(r['node_id']) for r in csv.DictReader(f,delimiter='\t')]
    assert len(reps)==len(set(reps))==200
    assert abs(quality['mean_jaccard_distance']-float(stat['mean_jaccard_distance']))<1e-10
    with (folder/'clusters.pool_coverage.tsv').open() as f:
        pool_count=0
        for row in csv.DictReader(f,delimiter='\t'):
            assert float(row['pool_max_jaccard'])==1.;pool_count+=1
        assert pool_count==208753
    rows=[]
    for name in ['facility_uniform_m4000_a0_s42','facility_uniform_m8000_a0_s42','all_candidates_k200']:
        p=folder if name=='all_candidates_k200' else METHODS/'runs'/name
        s=read_summary(p);job=json.loads((p/'job.json').read_text());q=quality if p==folder else read_quality(p)
        row=dict(name=name,candidates=int(float(s['candidate_count'])),wall_seconds=job['elapsed_seconds'],
            index_seconds=float(s['index_seconds']),selection_seconds=float(s['selection_seconds']),
            gain_evaluations=int(float(s['actual_gain_evaluations'])),posting_visits=int(float(s['posting_visits'])),**q)
        rows.append(row)
    with (ROOT/'reports/comparison.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
    lines=['| 候选数 | 缓存流程秒 | 增益求值次数 | 平均Jaccard距离↓ | Sketch阈值覆盖率↑ |',
           '| --- | --- | --- | --- | --- |']
    for r in rows:lines.append(f"| {r['candidates']:,} | {r['wall_seconds']:.2f} | {r['gain_evaluations']:,} | {r['mean_jaccard_distance']:.6f} | {100*r['coverage']:.2f}% |")
    table='\n'.join(lines)
    seconds=timing['wall_seconds'];index=float(stat['index_seconds']);selection=float(stat['selection_seconds'])
    report=f'''# 233 全部候选、K=200：单次实测

208,753个输入全部成为候选，最终选择200个真实代表。现有Release二进制，64线程，k=20、scaled=10,000，balance=0、lazy-batch=32，开启候选覆盖诊断。复用既有Sketch，不创建距离矩阵。

实测缓存流程 **{seconds:.2f}秒（{seconds/60:.2f}分钟）**，峰值RSS **{timing['peak_rss_GiB']:.3f}GiB**。其中索引构建{index:.2f}秒，候选初始化及全部200轮选择合计{selection:.2f}秒，其余为缓存加载、工作区准备、输出等。当前日志未单独计时第一代表的初始化阶段，不能将selection_seconds全部称为“选第一个代表的时间”。

{table}

表中均为seed42的单次运行；4,000/8,000候选来自前一轮，存在运行时段差异，因此仅作工作量和资源量级比较，不提供统计显著性。阈值覆盖指最近代表的保留Sketch Mash距离<=.05，不是ANI。全候选仍采用贪心优化，不代表求得组合问题的精确最优解。

候选列表完整包含0..208752，最终代表200个且互异；全部对象有输出；每对象在全候选池中的最大J均为1（包含自身），以上输出完整性检查通过。没有重新运行独立全部输入—代表成对审计，本次沿用此前已通过独立oracle和原生回归测试的二进制。

本次没有重复从FASTA构建Sketch。前轮同数据构建阶段约109秒；若顺序加到本次缓存流程，可粗估从原始序列开始约{(seconds+109)/60:.2f}分钟，但这是阶段相加估算，不是本轮全流程实测。实际原始输入耗时取决于存储和缓存状态。

初步根据小候选池外推的5–10分钟只是运行前估计，以本次测量为准。全候选初始化的倒排访问量为Σ_h df(h)^2（df为某哈希的对象出现次数）；惰性更新不能省掉当前实现的第一次全候选评分。因此全候选仍有最坏平方级关系数量，低内存不等于没有大规模比较工作。

命令、退出码、时间和原生源文件/二进制摘要位于[runs/all_candidates_k200](../runs/all_candidates_k200)。[详细计时](timing.json)、[对比数据](comparison.tsv)。
'''
    (ROOT/'reports/REPORT_zh.md').write_text(report)
    (ROOT/'STATUS.md').write_text('# 完成\n\n全部208,753候选、K=200的单次计时完成，输出完整性检查通过。详见[报告](reports/REPORT_zh.md)。\n')
    (ROOT/'reports/output_checks.json').write_text(json.dumps(dict(candidate_count=count,representative_count=len(reps),
        all_input_rows=quality['n'],all_candidate_self_similarity_one=True,distance_matrix_entries=0),indent=2)+'\n')
    print(json.dumps(dict(wall_seconds=seconds,peak_rss_GiB=timing['peak_rss_GiB'],**quality),indent=2),flush=True)

if __name__=='__main__':main()
