"""Final artifact and executable provenance checks; no benchmark reruns."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from run import REPO,ROOT,BASE,OLD

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def main():
    jobs=[];cache={}
    for record in sorted((ROOT/'runs').glob('*/job.json')):
        job=json.loads(record.read_text());assert job['returncode']==0,record
        source=json.loads((record.parent/'source.json').read_text())
        for name,expected in source.items():
            path=Path(job['command'][0]) if name=='binary' else REPO/name
            if path not in cache:cache[path]=digest(path)
            assert cache[path]==expected,(record.parent.name,path)
        jobs.append(record.parent.name)
    assert len(jobs)==46,len(jobs)
    checks=json.loads((ROOT/'reports/paired_checks.json').read_text());assert len(checks)==17 and all(checks.values())
    audits=json.loads((ROOT/'reports/independent_audits.json').read_text())
    assert sum(a['kind']=='strict' for a in audits)==7
    assert sum(a['kind']=='candidate_ceiling' for a in audits)==5
    for a in audits:assert a.get('final_violations',0)==0 and a.get('maximum_error',0)<1e-14
    assert (ROOT/'logs/ctest.log').read_text().count('Test Passed.')==3
    cli=(ROOT/'logs/cli_test.log').read_text();assert 'Ran 2 tests' in cli and '\nOK' in cli
    files=[REPO/'233.list',BASE/'data/manifest.tsv',BASE/'data/full.fmh',
           Path('/home/bigssd/zt/ref/233_species_groundtruth'),Path('/home/bigssd/zt/ref/233_genus_groundtruth')]
    result=dict(jobs_verified=len(jobs),all_native_source_and_binary_digests_match=True,
        ctest_passed=3,cli_tests_passed=2,paired_checks_passed=17,
        inputs={str(p):digest(p) for p in files},
        git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip())
    snapshot=ROOT/'data/source_snapshot'
    paths=['src/indexed_clustering.cpp','src/indexed_clustering.h','src/indexed_clustering_main.cpp',
           'src/sketch_dataset.h','src/containment_scc.cpp','CMakeLists.txt','tests/indexed_clustering_test.cpp']
    paths.extend(str(p.relative_to(REPO)) for p in (REPO/'benchmark/233_methods').iterdir() if p.suffix in ['.py','.md'])
    for relative in paths:
        target=snapshot/relative;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(REPO/relative,target)
    result['snapshot_files']={p:digest(snapshot/p) for p in paths}
    for name in ['clust-budget','clust-strict']:
        link=REPO/name
        assert link.is_symlink() and link.resolve() in [OLD/'build'/name,ROOT/'build'/name],link
        staged=REPO/(name+'.methods-link');staged.symlink_to(Path('../experiments')/ROOT.name/'build'/name)
        staged.replace(link)
    (ROOT/'reports/verification.json').write_text(json.dumps(result,indent=2)+'\n')
    (ROOT/'STATUS.md').write_text('# 233 方法补充验证：完成\n\n46个生产任务全部成功，17项配对核查、7个全量严格成对审计、5个候选上限抽样审计、3项CTest和2项CLI测试通过。\n\n报告：[reports/REPORT_zh.md](reports/REPORT_zh.md)。原生代码、协议、二进制与输入摘要见[verification.json](reports/verification.json)。RabbitTClust根目录的clust-budget和clust-strict已指向本轮构建，旧二进制与实验保留。\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['inputs','snapshot_files']},indent=2),flush=True)

if __name__=='__main__':main()
