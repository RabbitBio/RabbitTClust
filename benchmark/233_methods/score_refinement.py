"""Record positive and negative follow-up trials without changing the selector."""
import csv
import json
import re
from refine_facility import ROOT, PREVIOUS
from optimize_facility import compare


def record(folder):
    job=json.loads((folder/'job.json').read_text())
    assert job['returncode']==0
    with (folder/'clusters.summary.tsv').open() as stream:
        values=dict(csv.reader(stream,delimiter='\t'))
    values.pop('metric',None)
    for key,value in values.items():
        try:values[key]=float(value)
        except ValueError:pass
    peak=re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)',(folder/'time.txt').read_text())
    return {'name':folder.name,'wall_seconds':job['elapsed_seconds'],'peak_rss_gib':int(peak[1])/1024**2,**values}


def main():
    output=ROOT/'reports';output.mkdir(exist_ok=True)
    names=['baseline_passive_k2000','packed8_k2000','packed8_reuse_k2000','workers_k2000',
           'locality_k2000','baseline_spread_interleave_passive_k2000',
           'baseline_spread_interleave_passive_k20000','baseline_spread_interleave_passive_raw_k20000']
    results=[];checks={}
    for name in names:
        folder=ROOT/'runs'/name;r=record(folder);results.append(r)
        reference=PREVIOUS/'runs'/f'optimized_v2_{"raw_" if "_raw_" in name else ""}all_k{int(r["representatives"])}'
        checks[name]=compare(reference,folder)
        (folder/'equivalence.json').write_text(json.dumps(checks[name],indent=2)+'\n')
    before=[record(PREVIOUS/'runs'/name) for name in [
        'optimized_v2_all_k2000','optimized_v2_all_k20000','optimized_v2_raw_all_k20000']]
    (output/'resources.json').write_text(json.dumps({'previous':before,'trials':results},indent=2)+'\n')
    (output/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')
    fields=['name','wall_seconds','peak_rss_gib','representatives','selection_seconds',
            'actual_gain_evaluations','mean_jaccard_distance']
    with (output/'resources.tsv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t',extrasaction='ignore')
        writer.writeheader();writer.writerows(before+results)
    labels=['仅被动等待','密集倒排块','密集块＋短段向量化＋跨轮复用','常驻休眠线程＋跨轮复用',
            '计数位置按Sketch重排','被动等待＋绑定核＋交错内存','同配置，20,000代表','同配置，完整FASTA']
    lines=['# Facility Location 第二轮优化实测', '',
        '208,753个基因组、全候选、64线程，k=20、scaled=10000、seed=42、balance=0。'
        '硬件与上一轮相同：双路Xeon Platinum 8375C，共64个在线物理核。所有生产计时串行执行，以下为单次实测，非多次均值。', '',
        '## 结果', '', '| 试验 | 代表数 | 耗时/s | 峰值内存/GiB |', '|---|---:|---:|---:|']
    for label,r in zip(['上一轮，缓存','上一轮，缓存','上一轮，完整FASTA'],before):
        lines.append(f"| {label} | {int(r['representatives']):,} | {r['wall_seconds']:.2f} | {r['peak_rss_gib']:.3f} |")
    for label,r in zip(labels,results):
        lines.append(f"| {label} | {int(r['representatives']):,} | {r['wall_seconds']:.2f} | {r['peak_rss_gib']:.3f} |")
    lines.extend(['', '最终恢复上一轮的算法实现和生产二进制。上表中的额外代码方案及组合均未在本数据上超过基线，'
        '没有将这些试验保留在默认路径中。跨轮工作区复用只做了组合试验，不能独立判定其耗时效应。'
        '源码和二进制分别保存在packed_trial、packed_reuse_trial、workers_trial和locality_trial目录，'
        '最终恢复检查见restored_implementation.json。', '',
        '本轮确认的收益来自运行配置：OMP_WAIT_POLICY=PASSIVE、GOMP_SPINCOUNT=0、OMP_PROC_BIND=spread、OMP_PLACES=cores，'
        '以及numactl的双路内存交错。不能把配置组合的收益分别归因到某一个设置。', ''])
    for previous,current,label in zip(before,results[-3:],['2,000代表缓存流程','20,000代表缓存流程','20,000代表完整FASTA流程']):
        lines.append(f"- {label}：{previous['wall_seconds']:.2f} → {current['wall_seconds']:.2f}秒，"
            f"耗时降低{1-current['wall_seconds']/previous['wall_seconds']:.1%}，加速{previous['wall_seconds']/current['wall_seconds']:.2f}倍。")
    lines.extend(['', '## 正确性与性能解释', '',
        '所有试验均与上一轮相同预算、相同输入方式的6类核心输出逐字节相同，包括候选、代表顺序、增益、簇归属和距离。'
        '最终生产代码及二进制与上一轮一致，因此沿用上一轮的原生/CLI测试和独立集合交集核查；本轮另外记录了各试验的测试日志。', '',
        'perf对上一版全量K=200的采样中，约58.7%的用户态周期落在倒排查询，约35%落在线程运行库。'
        '这是CPU周期分布，运行库占比可能包含同步和等待，不能直接视作可消除的墙钟时间。本轮常驻线程组合没有提速。', '',
        '密集块减少逐项ID读取但增加分段与控制开销；短段改为掩码向量操作后仍较慢。跨轮工作区复用在K=2,000只命中约760次，'
        '相对于459,570次精确增益计算很少。Sketch排序改善局部性的意图也未转化为实际加速。保留这些阴性结果，避免凭操作次数推断性能。', '',
        '最终配置没有改变倒排表、候选集、目标函数、Sketch参数或精度，也未建立距离矩阵。它主要改变等待、线程放置和内存放置。'
        '其收益依赖这台双路机器，不保证在其他CPU、NUMA布局或数据上同样成立。', '',
        '## 运行与复现', '', '在RabbitTClust目录运行：', '', '```bash',
        'OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 OMP_PROC_BIND=spread OMP_PLACES=cores \\',
        'numactl --interleave=all ./clust-budget -l -i 233.list -K 20000 -t 64 --progress -o budget20000_tuned',
        '```', '',
        '复现脚本为benchmark/233_methods/refine_facility.py；使用--passive --bind spread --interleave，'
        '-K选择2,000或20,000，--raw选择完整FASTA流程。脚本保存精确命令、环境参数、二进制摘要和输出一致性结果。', '',
        '此次的主要结论是：仍有运行配置优化空间，但不能预设继续获得上一轮8倍的代码加速。'
        '若希望大幅缩短选择阶段，需要进一步减少真正需要扫描的倒排项或候选查询，并维持相应上界的安全性；本轮没有实现这种算法改进。'])
    text='\n'.join(lines)+'\n'
    (output/'REPORT_zh.md').write_text(text)
    print('\n'.join(f"{r['name']}: {r['wall_seconds']:.2f} seconds" for r in results))


if __name__=='__main__':main()
