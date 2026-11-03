"""One full-candidate K=200 timing, isolated from the frozen 46-job study."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

REPO=Path(__file__).resolve().parents[2]
BASE=REPO.parent/'experiments/RabbitTClust_233_20261102'
METHODS=REPO.parent/'experiments/RabbitTClust_233_methods_20261103'
ROOT=REPO.parent/'experiments/RabbitTClust_233_all_candidates_20261103'

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def main():
    for folder in ['runs','logs','reports']: (ROOT/folder).mkdir(parents=True,exist_ok=True)
    name='all_candidates_k200';folder=ROOT/'runs'/name;folder.mkdir(exist_ok=True)
    binary=METHODS/'build/clust-budget'
    source={str(p):digest(p) for p in [REPO/'src/indexed_clustering.cpp',REPO/'src/indexed_clustering.h',
        REPO/'src/indexed_clustering_main.cpp',REPO/'src/containment_scc.cpp',Path(__file__),binary]}
    if not (folder/'source.json').exists(): (folder/'source.json').write_text(json.dumps(source,indent=2)+'\n')
    (ROOT/'PROTOCOL.md').write_text('# 233 全候选计时\n\n输入为既有208,753对象FracMinHash缓存，k=20、scaled=10,000、Sketch seed=42。全部对象有资格成为代表，K=200，balance=0，64线程，lazy-batch=32，默认大小剪枝。开启pool-coverage以保持与此前4,000/8,000候选运行的参数一致。没有抽样丢弃候选，不构建距离矩阵。\n\n记录单次缓存加载、索引、选择及输出时间和峰值RSS；不重复读取FASTA。单次计时不提供置信区间。限制1,800秒，与原46组报告分开保存。\n')
    spec=importlib.util.spec_from_file_location('native_runner',REPO/'benchmark/233_evaluation/run_native.py')
    runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner);runner.ROOT=ROOT
    runner.run(name,[binary,'--load-sketch',BASE/'data/full.fmh','-t','64','-o','clusters',
        '-K','200','--candidates','208753','--candidate-policy','uniform','--selection-seed','42',
        '--balance','0','--pool-coverage'],limit=1800)
    job=json.loads((folder/'job.json').read_text())
    if job['returncode']!=0:raise RuntimeError(f'run failed or timed out: {job}')
    with (folder/'clusters.summary.tsv').open() as f:stat=dict(csv.reader(f,delimiter='\t'))
    peak=None
    for line in (folder/'time.txt').read_text().splitlines():
        if 'Maximum resident set size (kbytes)' in line:peak=float(line.rsplit(':',1)[1])/(1024**2)
    result=dict(wall_seconds=job['elapsed_seconds'],peak_rss_GiB=peak,summary=stat,
        git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip())
    assert int(float(stat['nodes']))==208753 and int(float(stat['candidate_count']))==208753
    assert int(float(stat['representatives']))==200 and int(float(stat['distance_matrix_entries']))==0
    (ROOT/'reports/timing.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
