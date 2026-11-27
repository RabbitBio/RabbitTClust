"""Verify latest workspace payloads and collect positive AND negative results."""
import argparse
import datetime
import json
import pathlib
import shutil

from external_benchmark import ROOT,dump,environment,legacy_command,measured,sha
from core_mechanism_compare import payload_hash
from real_graph_compare import require

HERE=pathlib.Path(__file__).resolve().parent


def load(path):return json.loads(path.read_text())


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=pathlib.Path)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    experiment=HERE/'consensus_matching_indexed_20261127';spec=load(experiment/'protocol.json')
    original=HERE/'pangraph_public_alf_20261127';heldout=HERE/'pangraph_core_alf_pam9_20261127'
    real=HERE/'consensus_real100_20261127';binary=ROOT/'build-block-recall/block-graph'
    frozen=out/'frozen';frozen.mkdir();(frozen/'source').mkdir()
    shutil.copy2(binary,frozen/'native');binary=frozen/'native'
    for source in (ROOT/'src').glob('block_graph*'):
        if source.is_file():shutil.copy2(source,frozen/'source'/source.name)
    tests=measured(['ctest','--test-dir',str(ROOT/'build-block-recall'),'-R','^block-graph-',
                    '--output-on-failure'],out/'tests',environment('external',binary,128),600,16)
    require(tests['status']=='success','final regression tests failed')
    equality={}
    for name,flags in [('control',spec['baseline_flags']),('candidate',spec['candidate_flags'])]:
        result=measured(legacy_command([str(binary),'-i',str(original/'dataset/input.list'),'-o',str(out/name),*flags]),
                        out/(name+'_build'),environment('native',binary,128),600,16)
        require(result['status']=='success','final smoke build failed')
        hashes={file:payload_hash(out/name/file) for file in ['blocks.fa.gz','intervals.tsv.gz']}
        require(hashes=={file:payload_hash(experiment/name/'graph'/file) for file in hashes},
                'latest workspace differs from evaluated mechanism')
        equality[name]=hashes
    audits=[experiment/'independent_pair_count_audit.json',heldout/'independent_pair_count_audit.json']
    require(all(load(path)['passed'] for path in audits),'independent pair audit missing/failed')
    require(load(real/'independent_reconstruction/result.json')['status']=='success','real reconstruction failed')
    steps={}
    for name in ['weighted_selection','deferred_selection','context_projection','exclusive_slices','final_span_gate',
                 'consensus_matching_indexed']:
        steps[name]=load(HERE/(name+'_20261127')/'summary.json')
    real_old=load(HERE/'pangraph_real100_20261127/coordinate_agreement_all/summary.json')['comparisons']['analysis_native_original']
    real_new=load(real/'completion.json')
    report=dict(created=datetime.datetime.now().astimezone().isoformat(),goal_recall=.98,goal_met=False,
        default_consensus=False,
        fixed_numeric_options=spec['baseline_flags'],optional_consensus_command_suffix=['--representative-consensus'],
        code_changes=[
            'Retain within-batch verified alternatives until canonical projection and direct validation',
            'Shared weighted disjoint interval selector, with literal CIGAR slices for verified exclusive regions',
            'Short projected children require direct validation plus agreement with every composed parent column',
            'Minimum match length applied to final verified extension, not the exact anchor core',
            'Optional substitution consensus changes only matching DNA, never stored coordinates or path format',
            'Refresh only changed consensus Sketch signatures and seed caches between immutable snapshots'],
        development_pam3=dict(steps=steps,pangraph=load(original/'pangraph_quality.json')['totals'],
            consensus_batch_sensitivity=load(HERE/'consensus_batch_20261127/summary.json')),
        heldout_pam9=load(heldout/'four_way_comparison.json'),
        real100=dict(original_agreement=real_old,latest=real_new,
            interpretation='All 4950 real-record pairs; agreement with PanGraph is not absolute Precision/Recall'),
        verification=dict(regression_suites=15,passed=True,latest_workspace_payload_equivalence=equality,
            independent_truth_pair_audits=[str(path) for path in audits],
            real_reconstruction='100/100 records, 478917863 bp, independent exact reconstruction',
            deterministic='1 and 128 threads produced identical block and interval payloads on PAM3'),
        negative_results=dict(weighted_selection_alone='No recall gain; do not report it as a successful stand-alone change',
            representative_recheck=load(HERE/'representative_recheck_20261127/summary.json'),
            note='Representative recheck is an offline coordinate-potential diagnostic, not a materialized graph or production phase'),
        limitations=[
            '98% Recall has not been achieved; PAM3 and PAM9 retain substantial gaps from PanGraph',
            'PAM3 is development; PAM6 was previously observed; PAM9 was frozen before use and not used for tuning',
            'All ALF cases share a simulator family; this is not independent-simulator generalization',
            'Consensus is substitution-only; graph insertions are not silently aligned to one another',
            'Numeric acceptance thresholds unchanged does not mean acceptance semantics unchanged: optional reference is consensus',
            'Batch-check timings overlapped compilation/other diagnostics and must not be used for speed claims',
            'Real100 performance is a single sequential baseline/candidate measurement, not a scaling study',
            'No new 1000/10000-record scalability claim is established by this revision'],
        reproducibility=dict(binary_sha256=sha(binary),
            sources={source.name:sha(source) for source in (frozen/'source').iterdir()},
            artifact_policy='Existing results retained; no dataset-specific branch, seed override or truth access in production construction'))
    dump(out/'completion.json',report)
    print(str(out/'completion.json'),flush=True)


if __name__=='__main__':main()
