"""Audit completed external arms, then compare all 4,950 original record pairs.

May wait for the sequential constructor. Analysis never races a constructor for
the whole machine. Incomplete graphs are never evaluated as finished results.
"""
import argparse
import csv
import json
import pathlib
import statistics
import sys
import time

from external_benchmark import ROOT, dump, environment, measured, sha


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True, type=pathlib.Path)
    p.add_argument('--wait', action='store_true')
    p.add_argument('--analysis-threads', type=int, default=32)
    a = p.parse_args()
    out = a.output.resolve()
    base = ROOT/'benchmark/233_block_graph'
    bindir = base/'external_20261126/tools/pggb-env/bin'
    env = environment('external', bindir/'pggb', a.analysis_threads)
    if a.wait:
        deadline = time.monotonic()+8*3600
        while not (out/'finished.json').exists() and time.monotonic()<deadline:
            time.sleep(10)
    if not (out/'finished.json').exists():
        raise RuntimeError('construction has not finished; no partial graphs scored')
    stages = json.loads((out/'stages.json').read_text())
    dataset = base/'external_20261126/single100/input.fa'
    results = {}
    def run(name, command, timeout=7200):
        print('Starting '+name, flush=True)
        stage_env = environment('external', bindir/'pggb', 128) if name.startswith('alfapang_') else env
        result = measured(list(map(str, command)), out/name, stage_env, max(1, timeout), 96)
        print(json.dumps(dict(stage=name, result=result)), flush=True)
        return result
    def completed(*names):
        return all(stages.get(n, {}).get('status') == 'success' for n in names)
    # The initial harness incorrectly assumed -b created its directory. Repair
    # only that startup error, retain the failed log, and use unchanged settings.
    smooth_stage = 'alfapang_smooth'
    startup_log = out/'alfapang_smooth/stderr.log'
    if (completed('alfapang_raw') and stages.get(smooth_stage, {}).get('status') == 'failed'
            and startup_log.exists() and "couldn't create temp directory" in startup_log.read_text()):
        if (out/'alfapang.smooth.gfa').exists():
            raise RuntimeError('refuse to overwrite a smoothing output during startup repair')
        (out/'alfa_tmp').mkdir(exist_ok=True)
        smooth_stage = 'alfapang_smooth_retry'
        remaining = 7200-stages['alfapang_raw']['runner_wall_seconds']
        stages[smooth_stage] = run(smooth_stage, [bindir/'smoothxg', '-g', out/'alfapang.raw.gfa',
            '-r', '100', '-V', '-t', '128', '-T', '128', '-b', out/'alfa_tmp',
            '-o', out/'alfapang.smooth.gfa'], remaining)
        dump(out/'stages.json', stages)
        remaining -= stages[smooth_stage]['runner_wall_seconds']
        if completed(smooth_stage) and remaining > 0:
            stages['alfapang_affix'] = run('alfapang_affix', [bindir/'gfaffix', out/'alfapang.smooth.gfa',
                '-p', '128', '-o', out/'alfapang.plus.gfa'], remaining)
            dump(out/'stages.json', stages)
        dump(out/'startup_repair.json', dict(reason='harness omitted existing directory required by smoothxg -b',
            original_stage='alfapang_smooth', replacement_stage=smooth_stage,
            algorithm_parameters_changed=False, previous_failure_seconds=stages['alfapang_smooth']['gnu_wall_seconds']))
    def cost(names):
        ss = [stages[n] for n in names]
        return dict(seconds=sum(s['gnu_wall_seconds'] for s in ss),
            maxrss_gib=max(int(s['time']['Maximum resident set size (kbytes)']) for s in ss)/2**20,
            sampled_process_tree_maxrss_gib=max(s['sampled_process_tree_peak_rss_kib'] for s in ss)/2**20,
            stages=names)
    graphs = []
    if completed('alfapang_raw'):
        graphs.append(('alfapang_raw', out/'alfapang.raw.gfa', ['alfapang_raw']))
    if completed('alfapang_raw', smooth_stage, 'alfapang_affix'):
        graphs.append(('alfapang_plus', out/'alfapang.plus.gfa', ['alfapang_raw', smooth_stage, 'alfapang_affix']))
    for arm in ['pggb_sparse', 'pggb_full']:
        if completed(arm):
            files = list((out/(arm+'_graph')).glob('*.final.gfa'))
            if len(files) != 1:
                raise ValueError('expected one final GFA for '+arm)
            graphs.append((arm, files[0], ['pggb_faidx', arm]))
    coords = []
    for name, cached in [
        ('native', base/'pangraph_real100_20261127/analysis_native_original/coordinates.json.gz'),
        ('pangraph', base/'pangraph_real100_20261127/analysis_pangraph/coordinates.json.gz')]:
        binary = out/'coordinates'/(name+'.bin')
        if not binary.exists():
            r = run('export_'+name, [sys.executable, base/'graph_coordinate_export.py',
                '--input-fasta', dataset, '--kind', 'cached', '--graph', cached, '--output', binary])
            if r['status'] != 'success':
                raise RuntimeError('cached export failed: '+name)
        metadata = json.loads(binary.with_suffix('.json').read_text())
        if sha(binary) != metadata['binary_sha256'] or sha(cached) != metadata['source_sha256'] or sha(dataset) != metadata['input_sha256']:
            raise ValueError('cached export provenance changed: '+name)
        coords.append((name, binary))
    for name, graph, stage_names in graphs:
        binary = out/'coordinates'/(name+'.bin')
        r = run('export_'+name, [sys.executable, base/'graph_coordinate_export.py',
            '--input-fasta', dataset, '--kind', 'gfa', '--graph', graph, '--output', binary])
        results[name] = dict(construction=cost(stage_names), graph=str(graph),
                             gfa_bytes=graph.stat().st_size, audit_status=r['status'])
        if r['status'] == 'success':
            coords.append((name, binary))
            results[name]['structure_and_reconstruction'] = json.loads(binary.with_suffix('.json').read_text())
        # Storage-only compression has separate measured cost, not hidden inside
        # construction totals. Keep the original graph and intermediate files.
        r = run('storage_gzip_'+name, [bindir/'pigz', '-6', '-p', '8', '-k', graph])
        if r['status'] == 'success':
            results[name]['storage_gzip'] = dict(bytes=pathlib.Path(str(graph)+'.gz').stat().st_size,
                seconds=r['gnu_wall_seconds'], excluded_from_construction=True, level=6)
        dump(out/'external_results.json', results)
    command = [base/'coordinate_compare', dataset, out/'all_pairs.tsv', a.analysis_threads,
               *(n+'='+str(f) for n,f in coords)]
    r = run('identical_acgt_agreement', command)
    if r['status'] != 'success':
        raise RuntimeError('coordinate comparison failed')
    with (out/'all_pairs.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if len(rows) != 4950:
        raise ValueError('incomplete pair evaluation')
    totals = {k:sum(int(row[k]) for row in rows) for k in rows[0] if k not in ('first','second')}
    summary = dict(record_pairs=len(rows),
        metric='encoded original-coordinate pairs with identical strand-normalized ACGT; excludes all non-ACGT and unaligned insertion columns',
        not_accuracy_truth=True, totals=totals, comparisons=[],
        evaluator_sources={n:sha(base/n) for n in ['graph_coordinate_export.py','coordinate_compare.cpp','test_coordinate_compare.py']},
        evaluator_binary_sha256=sha(base/'coordinate_compare'))
    for i,(aa,_) in enumerate(coords):
        for bb,_ in coords[i+1:]:
            common=totals[aa+'&'+bb]
            metrics=dict(a=aa,b=bb,a_pairs=totals[aa],b_pairs=totals[bb],common=common,
                a_supported_by_b=common/totals[aa],b_supported_by_a=common/totals[bb],
                jaccard=common/(totals[aa]+totals[bb]-common))
            for name in [aa,bb]:
                values=[int(row[aa+'&'+bb])/int(row[name]) for row in rows if int(row[name])]
                metrics[name+'_pair_support_range']=[min(values),statistics.median(values),max(values)]
            summary['comparisons'].append(metrics)
    dump(out/'agreement.json', summary)
    native = next(r for r in json.loads((base/'real_record_20261127/summary.json').read_text()) if r['order']=='original')
    pg = json.loads((base/'pangraph_real100_20261127/result.json').read_text())
    performance = [dict(tool='native', status='success', reused_frozen_run=True,
        seconds=native['graph_seconds'], historical_seconds_including_order_copy=native['total_seconds'],
        maxrss_gib=native['graph_peak_rss_kib']/2**20, stored_core_bytes=native['gzip_bytes'],
        exact_reconstruction_paths=100),
        dict(tool='pangraph', status='success', reused_frozen_run=True,
        seconds=pg['gnu_wall_seconds'], maxrss_gib=int(pg['time']['Maximum resident set size (kbytes)'])/2**20,
        stored_core_bytes=pg['graph_output_bytes'], exact_reconstruction_paths=100)]
    for name, value in results.items():
        audit = value.get('structure_and_reconstruction', {})
        performance.append(dict(tool=name, status='success', reused_frozen_run=False,
            **value['construction'], gfa_bytes=value['gfa_bytes'],
            stored_core_bytes=value.get('storage_gzip', {}).get('bytes'),
            storage_compression_seconds=value.get('storage_gzip', {}).get('seconds'),
            audit_status=value['audit_status'], exact_reconstruction_paths=audit.get('exact_reconstruction_paths'),
            normalized_reconstruction_paths=audit.get('normalized_reconstruction_paths')))
    dump(out/'comparison.json', dict(performance=performance, agreement=summary,
        caveats=['Real data has no absolute homology ground truth; support and Jaccard are agreement, not precision/recall.',
            'Identical-ACGT counts differ from historical block-column counts including substitutions.',
            'AlfaPang core is single-threaded; other stages configured with 128 threads, not guaranteed to use all cores.',
            'Single measured runs on a shared machine; construction includes graph writing and required indexing.',
            'Common prepared-input conversion and task-isolation copies are excluded; optional gzip cost is separate.',
            'AlfaPang+ uses README refinement defaults, not a claim of reproducing the paper dataset or exact settings.',
            'Node/block counts across nucleotide and homology-block graphs are representation differences, not accuracy scores.']))
    dump(out/'analysis_finished.json', dict(scored_tools=[n for n,_ in coords],
        unsuccessful_stages={n:v['status'] for n,v in stages.items() if v['status'] != 'success'},
        external_audits={n:v['audit_status'] for n,v in results.items()}))
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
