# 233 方法补充验证

主文档：[方法定义、证明和创新边界](METHODS_zh.md)。

全候选的计算优化另见 [优化说明](FACILITY_OPTIMIZATION_zh.md)，独立实验入口为 `optimize_facility.py`，不覆盖本目录此前45+1个任务。

当前 `clust-budget` 默认使用全部输入作为候选（`--candidates 0`）。本目录已完成的实验保留原来的候选数量，4,000 候选任务在脚本中显式指定 `--candidates 4000`；原实验二进制和结果不随默认值修改。

- [预先固定的主实验协议](PROTOCOL.md)：45个生产任务。
- [后续探索性对照](EXPLORATORY.md)：1个完整父簇代表池任务，不混入三种子均值。
- 结果：`../../../experiments/RabbitTClust_233_methods_20261103/reports/REPORT_zh.md`。
- 旧结果和二进制保留在 `RabbitTClust_233_indexed_20261103`，新构建在 `RabbitTClust_233_methods_20261103/build`。

在RabbitTClust根目录用既有实验venv运行。`run.py`自动跳过成功任务，失败会停止；主测任务应串行，避免计时相互干扰。

```bash
python benchmark/233_methods/prepare.py
python benchmark/233_methods/run.py all
python benchmark/233_methods/score.py
python benchmark/233_methods/audit.py
python benchmark/233_methods/small_reference.py
python benchmark/233_methods/order_effects.py
python benchmark/233_methods/report.py
python benchmark/233_methods/test_cli.py
```

Python依赖来自 `experiments/RabbitTClust_233_20261102/venv`；建议 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`。原生运行自行传入64线程，小子集8线程。新构建配置为Release、USE_GREEDY=ON、USE_DEBUG=OFF、USE_RABBITFX=OFF、BUILD_TESTING=ON。

全候选Facility Location的后续CPU/NUMA配置对照及阴性试验见 [第二轮性能试验](FACILITY_REFINEMENT_zh.md)。该轮保留上一版算法实现，独立记录运行配置的收益。

`test_cli.py` 默认检查仓库根目录 `clust-budget` 所在的构建目录，也可通过 `RABBITTCLUST_TEST_BUILD=/path/to/build` 指定待验证的构建。其全候选默认值测试面向当前版本。

`audit.py`复用前轮独立双指针审计库，不调用本次倒排实现。完整严格输出遍历全部父簇成员对；预算候选上限采用固定512对象的独立抽样审计，并另有C++小型全对象oracle测试。`small_reference.py`的Complete-linkage按需重算成对相似度，不保存距离矩阵，作为语义/质量参照。
