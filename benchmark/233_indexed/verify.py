"""Final artifact audit; fails rather than reporting a partial queue as complete."""
import hashlib
import json
import re
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from run import ROOT,BASE,REPO
from score import summary

def main():
    jobs=[]
    for path in sorted((ROOT/'runs').glob('*/job.json')):
        job=json.loads(path.read_text());assert job.get('returncode')==0,path
        jobs.append(job)
    assert len(jobs)>=69,f'Expected 69 native jobs, got {len(jobs)}'
    expected=[]
    for k in [50,200,1000]:
        for seed in [42,123,2026]:
            for alpha in ['0','05','1']:expected.append(f'budget_cached_k{k}_a{alpha}_s{seed}')
            for kind in ['random','farthest']:expected.append(f'{kind}_cached_k{k}_s{seed}')
    for name in expected:
        folder=ROOT/'runs'/name;stat=summary(folder)
        assert stat['nodes']==208753 and stat['distance_matrix_entries']==0,name
        reps=pd.read_csv(folder/'clusters.representatives.tsv',sep='\t');k=int(re.search(r'_k(\d+)',name).group(1))
        assert len(reps)==reps.node_id.nunique()==k,name
        assert reps.assigned_members.min()>=1 and reps.assigned_members.sum()==208753,name
    audits=[]
    for name in ['strict_cached_d005','strict_cached_d003','strict_cached_d008','strict_kssd_parents','old_local_complete',
                 'budget_cached_k200_a0_s42','budget_cached_k200_a05_s42','budget_cached_k1000_a0_s42']:
        audit=json.loads((ROOT/'reports'/(name+'.audit.json')).read_text());audits.append(audit)
        assert audit['distance_matrix_entries']==0
        assert audit.get('refined_violating_pairs',audit.get('discrepancies'))==0,name
    panel=pd.read_csv(ROOT/'data/fastani_panel.tsv',sep='\t');ani=pd.read_csv(ROOT/'reports/fastani_directions.tsv',sep='\t')
    assert len(panel)==50 and len(ani)==100 and not ani.duplicated(['pair_id','direction']).any()
    assert ani.returncode.eq(0).all() and ani.groupby('pair_id').direction.nunique().eq(2).all()
    eq=json.loads((ROOT/'reports/matched_equivalence.json').read_text());assert len(eq)>=14
    for item in eq:
        assert item.get('identical_partition_labels',item.get('identical_representatives')) is True
        if 'identical_assignments_and_distances' in item:assert item['identical_assignments_and_distances'] is True
    ctest=(ROOT/'logs/ctest.log').read_text();assert '100% tests passed, 0 tests failed out of 3' in ctest
    cli=(ROOT/'logs/cli_test.log').read_text();assert '\nOK\n' in cli
    sources={}
    for path in [*list((REPO/'src').glob('indexed_clustering*')),REPO/'src/sketch_dataset.h',REPO/'src/containment_scc.cpp',
                 REPO/'CMakeLists.txt',REPO/'tests/indexed_clustering_test.cpp']:
        sources[str(path.relative_to(REPO))]=hashlib.sha256(path.read_bytes()).hexdigest()
    record=dict(successful_native_jobs=len(jobs),budget_configurations=len(expected),genomes=208753,
                independently_audited_outputs=len(audits),matched_equivalence_checks=len(eq),
                fastani_pairs=len(panel),fastani_directions=len(ani),ctest_passed=3,cli_test_passed=True,
                source_sha256=sources,failed_native_jobs=0)
    def digest(path):
        result=hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(1024*1024),b''):result.update(block)
        return result.hexdigest()
    inputs=[REPO/'233.list',BASE/'data/genomes.absolute.list',BASE/'data/manifest.tsv',BASE/'data/full.fmh',
            Path('/home/bigssd/zt/ref/233_genus_groundtruth'),Path('/home/bigssd/zt/ref/233_species_groundtruth')]
    provenance=dict(repo_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        rabbitsketch_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO/'RabbitSketch',text=True).strip(),
        input_sha256={str(p):digest(p) for p in inputs},
        binary_sha256={name:digest(ROOT/'build'/name) for name in ['clust-budget','clust-strict']},
        compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
        note='Per-run source.json records native source hashes at launch. Legacy baselines use the preserved prior build. Initial strict implementation is explicitly retained as optimization history.')
    (ROOT/'reports/provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (ROOT/'reports/integrity.json').write_text(json.dumps(record,indent=2)+'\n')
    (ROOT/'STATUS.md').write_text('# 已完成\n\n原生实现、重复性能测试、独立无矩阵审计、参数/种子/消融、双向 FastANI 和最终产物核对已完成。\n\n报告：reports/REPORT_zh.md\n完整性记录：reports/integrity.json\n')
    print(json.dumps(record,indent=2),flush=True)

if __name__=='__main__':main()
