# 全候选 Facility Location 第二轮性能试验

沿用上一轮的208,753个基因组、全候选、k=20、scaled=10000、seed=42、balance=0和64线程。在本机双路Xeon Platinum 8375C上，当前有效的追加改善来自运行配置。

| 任务 | 上一轮/s | 本轮配置/s | 耗时降低 |
|---|---:|---:|---:|
| 2,000代表，复用Sketch | 82.46 | 69.98 | 15.1% |
| 20,000代表，复用Sketch | 171.35 | 154.02 | 10.1% |
| 20,000代表，完整FASTA | 284.94 | 261.80 | 8.1% |

以上为串行安排的单次实测，并非多次均值。六类核心输出与上一轮逐字节相同，目标函数、全部候选和距离结果保持一致。

在RabbitTClust目录运行：

```bash
OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 OMP_PROC_BIND=spread OMP_PLACES=cores \
numactl --interleave=all ./clust-budget -l -i 233.list -K 20000 -t 64 --progress -o budget20000_tuned
```

这些设置使OpenMP线程采用被动等待、绑定物理核，并将内存交错分配到两个NUMA节点。收益依赖本机硬件和数据，未将此配置强制设为程序的跨平台默认值。

本轮还验证了密集倒排块、短段掩码向量化、跨轮工作区复用、专用常驻线程和按Sketch重排计数位置。相应方案或组合的K=2,000耗时为103.89、100.79、85.07和89.78秒，均未超过上一轮82.46秒，因此已恢复上一轮的算法实现和生产二进制。跨轮复用只做了组合试验，不能从这些时间单独归因其效果。

性能采样中，约58.7%的用户态CPU周期落在倒排查询，约35%落在线程运行库。这不是墙钟时间的可直接相加分解；线程等待占比高并不保证替换线程库会更快。

复现使用 `refine_facility.py -K 20000 --passive --bind spread --interleave`，加 `--raw` 测量完整FASTA流程。`score_refinement.py`核对输出并汇总所有正、负结果。实验目录为仓库外的 `../experiments/RabbitTClust_233_facility_refined_20261103`，其中保留实际命令、环境、二进制摘要、试验源码、计时和报告；详细报告是 `reports/REPORT_zh.md`。
