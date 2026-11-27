"""Frozen real100 dense-posting ablation; PanGraph agreement is not truth.

Reuse the frozen binaries from posting_ablation.py and the same 100 real
records. Compare shared, target and expanded against existing PanGraph for all
4,950 record pairs. Expanded is a capacity control, not an equal-work control.
"""
import argparse
import datetime
import json
import pathlib
import sys

from posting_ablation import MODES, check_modes, freeze_files, graph_payload, posting_metrics, verify_files
from external_benchmark import dump, environment, historical_search_command, measured, sha
from real_graph_compare import expected_records, require, rows
from search_mechanism_ablation import replace_flags

HERE = pathlib.Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', required=True, type=pathlib.Path,
                        help='Completed frozen default-batch posting_ablation.py experiment')
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--threads', type=int, choices=(4,), default=4)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=32)
    parser.add_argument('--dataset', type=pathlib.Path, default=HERE / 'external_20261126/single100')
    parser.add_argument('--input-list', type=pathlib.Path,
                        default=HERE / 'real_record_20261127/original/input.list')
    parser.add_argument('--old-native-graph', type=pathlib.Path,
                        default=HERE / 'consensus_real100_20261127/candidate/graph')
    parser.add_argument('--pangraph-analysis', type=pathlib.Path,
                        default=HERE / 'pangraph_real100_20261127/analysis_pangraph')
    parser.add_argument('--baseline-analysis', type=pathlib.Path,
                        default=HERE / 'consensus_real100_20261127/candidate_analysis')
    args = parser.parse_args()
    require(args.timeout > 0 and args.memory_gib > 0, 'resource limits must be positive')
    experiment, out = args.experiment.resolve(), args.output.resolve()
    dataset, input_list = args.dataset.resolve(), args.input_list.resolve()
    old_graph, pg = args.old_native_graph.resolve(), args.pangraph_analysis.resolve()
    baseline_analysis = args.baseline_analysis.resolve()
    require(not out.exists(), 'output exists; experiments cannot be overwritten')
    require(out != dataset and dataset not in out.parents, 'keep output outside the dataset')
    require((experiment / 'complete.json').is_file(), 'frozen ALF experiment must be complete')
    expected = expected_records(dataset)
    require(len(expected) == 100, 'this fixed comparison requires 100 records')
    input_bases = sum(length for length, _ in expected.values())
    spec = json.loads((experiment / 'protocol.json').read_text())
    require(spec.get('feature') == 'rescue_postings' and spec.get('batch') == 32
            and spec.get('postcommit_recheck') is False and spec.get('context_rescue') is False
            and spec.get('endpoint_search') is False
            and spec.get('experiment_role') == 'default_batch_ablation',
            'require default-batch posting ablation with earlier options disabled')
    require(spec.get('modes') == MODES, 'posting mode definitions differ')
    binaries = {name: experiment / 'frozen' / name for name in ('baseline', 'candidate')}
    for name, binary in binaries.items():
        require(sha(binary) == spec['binary_sha256'][name]['sha256'], 'frozen binary changed: ' + name)
    verify_files(experiment / 'frozen/source', spec['source_sha256'], 'frozen construction source')
    flags = replace_flags(spec['fixed_flags'], {'-t': str(args.threads)})
    require('--batch' in flags and flags[flags.index('--batch') + 1] == '32', 'retain batch=32')
    for positive, negative in (('--representative-consensus', '--no-representative-consensus'),
                               ('--no-context-rescue', '--context-rescue'),
                               ('--no-postcommit-recheck', '--postcommit-recheck'),
                               ('--no-endpoint-search', '--endpoint-search')):
        require(positive in flags and negative not in flags, 'incorrect isolated feature flags')
    require('--rescue-postings' not in flags, 'dense-posting mode must be arm-specific')
    inputs = [input_list, dataset / 'input.fa', dataset / 'contigs.tsv',
              pg / 'coordinates.json.gz', pg / 'structure.json',
              baseline_analysis / 'coordinates.json.gz', baseline_analysis / 'structure.json',
              old_graph / 'blocks.fa.gz', old_graph / 'intervals.tsv.gz']
    if (dataset / 'dataset.json').is_file():
        inputs.append(dataset / 'dataset.json')
    require(input_list.is_file(), 'missing fixed real100 input list')
    fasta_paths = [pathlib.Path(line.strip()) for line in input_list.read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith('#')]
    require(fasta_paths and all(path.is_absolute() and path.is_file() for path in fasta_paths),
            'input list must contain existing absolute FASTA paths')
    inputs += fasta_paths
    require(all(path.is_file() for path in inputs), 'missing existing input or analysis file')
    source_mapping_sha = sha(dataset / 'contigs.tsv')
    for directory, tool in ((baseline_analysis, 'native'), (pg, 'pangraph')):
        meta = json.loads((directory / 'structure.json').read_text())
        require(meta.get('tool') == tool and meta.get('records') == 100
                and meta.get('input_bases') == input_bases
                and meta.get('source_mapping_sha256') == source_mapping_sha,
                'existing analysis describes different records')
        require(meta.get('quality_truth') is False, 'PanGraph agreement is not truth accuracy')
        if tool == 'native':
            require(pathlib.Path(meta['graph']).resolve() == old_graph,
                    'existing native analysis describes a different baseline graph')
    input_hashes = {str(path): sha(path) for path in dict.fromkeys(inputs)}
    expected_payload = graph_payload(old_graph)
    out.mkdir(parents=True, exist_ok=False)
    sources = out / 'analysis_source'
    source_hashes = freeze_files(HERE.glob('*.py'), sources, HERE)
    arms = [('baseline', 'baseline', 'shared'),
            *[(mode, 'candidate', mode) for mode in MODES]]
    commands = {name: [str(binaries[binary]), '-i', str(input_list), '-o', str(out / name / 'graph'),
                      *flags, *([] if binary == 'baseline' else ['--rescue-postings', mode])]
                for name, binary, mode in arms}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        feature='rescue_postings', experiment=str(experiment),
        experiment_protocol_sha256=sha(experiment / 'protocol.json'),
        binary_sha256=spec['binary_sha256'], source_sha256=source_hashes, fixed_flags=flags,
        commands=commands, input_sha256=input_hashes, baseline_graph=str(old_graph),
        baseline_payload_sha256=expected_payload, threads=args.threads, batch=32,
        modes=MODES, context_rescue=False, postcommit_recheck=False, endpoint_search=False,
        representative_consensus=True, input_records=100, input_bases=input_bases,
        expanded_budget='P*T shared seed posting ceiling; capacity control, NOT equal actual computation',
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        interpretation='Fixed previously observed real100; all 4950 record pairs; PanGraph agreement, NOT precision/recall or biological truth',
        queue_policy='Sequential baseline/shared/target/expanded; no parameter sweep or input changes',
        evaluation='Independent all-record reconstruction per arm; decode shared/target/expanded; all compared with same existing PanGraph',
        analysis_policy='Execute copied frozen source; hash live helpers and frozen copies before and after',
        timing='Complete construction including export; reconstruction and pair analysis measured separately; actual dense work counters recorded',
        baseline_analysis=str(baseline_analysis), pangraph_analysis=str(pg),
        per_pair_output='agreement/<mode>_analysis.json retains every record-pair count'))
    summary = {}
    for name, binary, mode in arms:
        verify_files(HERE, source_hashes, 'live analysis source')
        verify_files(sources, source_hashes, 'frozen analysis source')
        require(sha(binaries[binary]) == spec['binary_sha256'][binary]['sha256'], 'frozen binary changed')
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': 32}), flush=True)
        result = measured(commands[name], arm / 'build', environment('native', binaries[binary], args.threads),
                          args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'performance.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payload = graph_payload(arm / 'graph')
        if name in ('baseline', 'shared'):
            require(payload == expected_payload, name + ' differs from existing best default graph')
        dump(arm / 'payload_sha256.json', payload)
        metrics = {row['metric']: float(row['value']) for row in rows(arm / 'graph/metrics.tsv')}
        check_modes(metrics, mode, baseline=binary == 'baseline')
        dump(arm / 'metrics.json', metrics)
        audit = measured([sys.executable, '-B', str(sources / 'audit.py'), str(arm / 'graph'), '--genomes', '100'],
                         arm / 'reconstruction', environment('external', binaries[binary], args.threads),
                         args.timeout, args.memory_gib)
        require(audit['status'] == 'success', 'independent reconstruction failed: ' + name)
        reconstructed = json.loads((arm / 'reconstruction/stdout.log').read_text())
        require(reconstructed['contigs'] == 100 and reconstructed['input_units'] == 100
                and reconstructed['bases'] == input_bases and reconstructed['exact_reconstruction'],
                'reconstruction did not cover all complete records')
        summary[name] = dict(status='success', construct_seconds=result['gnu_wall_seconds'],
            runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            reconstruction_seconds=audit['gnu_wall_seconds'], exact_reconstruction=True,
            graph_bytes=sum(path.stat().st_size for path in (arm / 'graph').rglob('*') if path.is_file()),
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            context_rescue=metrics['context_rescue'], postcommit_recheck=metrics['postcommit_recheck'],
            endpoint_search=metrics['endpoint_search'], rescue_posting_mode=mode,
            posting_metrics=posting_metrics(metrics))
        dump(out / 'performance.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    dump(out / 'baseline_equivalence.json', {'baseline_equals_existing': True,
                                           'shared_equals_baseline': True, 'payload': expected_payload})
    analysis_cost = {}
    candidates = []
    for mode in MODES:
        directory = out / (mode + '_analysis')
        candidates.append(directory)
        command = [sys.executable, '-B', str(sources / 'real_graph_compare.py'), 'extract', '--tool', 'native',
                   '--graph', str(out / mode / 'graph'), '--dataset', str(dataset), '--output', str(directory)]
        result = measured(command, out / (mode + '_extract_cost'),
                          environment('external', binaries['candidate'], args.threads), args.timeout, args.memory_gib)
        require(result['status'] == 'success', 'coordinate extraction failed: ' + mode)
        analysis_cost[mode + '_extract'] = result
    comparison = [sys.executable, '-B', str(sources / 'real_graph_all_pairs.py'), '--reference', str(pg),
                  '--candidates', *map(str, candidates), '--output', str(out / 'agreement')]
    result = measured(comparison, out / 'all_pairs_cost',
                      environment('external', binaries['candidate'], args.threads), args.timeout, args.memory_gib)
    require(result['status'] == 'success', 'all-pair analysis failed')
    analysis_cost['all_pairs'] = result
    agreement = json.loads((out / 'agreement/summary.json').read_text())
    require(agreement['records'] == 100 and agreement['record_pairs'] == 4950 and agreement['exhaustive'],
            'real comparison is not exhaustive')
    require(set(agreement['comparisons']) == {path.name for path in candidates},
            'all three modes must be compared with the same PanGraph graph')
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input or analysis changed')
    verify_files(HERE, source_hashes, 'live analysis source')
    verify_files(sources, source_hashes, 'frozen analysis source')
    verify_files(experiment / 'frozen/source', spec['source_sha256'], 'frozen construction source')
    require(all(sha(path) == spec['binary_sha256'][name]['sha256'] for name, path in binaries.items()),
            'frozen binary changed during experiment')
    dump(out / 'completion.json', dict(performance=summary, agreement=agreement,
        structures={mode: json.loads((out / (mode + '_analysis') / 'structure.json').read_text()) for mode in MODES},
        analysis_cost=analysis_cost, inputs_unchanged=True, frozen_sources_unchanged=True,
        live_analysis_sources_unchanged=True, exact_reconstruction_records_per_arm=100,
        shared_matches_baseline=True, quality_truth=False))


if __name__ == '__main__':
    main()
