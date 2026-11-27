"""Real100 evidence-preservation ablation; PanGraph agreement is not truth.

Reuse the frozen binaries from an evidence_ablation.py experiment and the same
100 records, without reselecting inputs or changing parameters. Run only after
reviewing both existing ALF truth groups; no new PanGraph computation is needed.
"""
import argparse
import datetime
import json
import pathlib
import sys

from evidence_ablation import (ARMS, EQUIVALENCE, audit, check_modes, extra_flags,
                               freeze_files, graph_payload, verify_files, work_metrics)
from external_benchmark import dump, environment, historical_search_command, measured, sha
from real_graph_compare import expected_records, require, rows
from search_mechanism_ablation import replace_flags

HERE = pathlib.Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', required=True, type=pathlib.Path)
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=32)
    parser.add_argument('--dataset', type=pathlib.Path, default=HERE / 'external_20261126/single100')
    parser.add_argument('--input-list', type=pathlib.Path,
                        default=HERE / 'real_record_20261127/original/input.list')
    parser.add_argument('--old-native-graph', type=pathlib.Path,
                        default=HERE / 'consensus_real100_20261127/candidate/graph')
    parser.add_argument('--pangraph-analysis', type=pathlib.Path,
                        default=HERE / 'pangraph_real100_20261127/analysis_pangraph')
    args = parser.parse_args()
    require(args.timeout > 0 and args.memory_gib > 0, 'resource limits must be positive')
    experiment, out = args.experiment.resolve(), args.output.resolve()
    dataset, input_list = args.dataset.resolve(), args.input_list.resolve()
    old_graph, pg = args.old_native_graph.resolve(), args.pangraph_analysis.resolve()
    require(not out.exists(), 'output exists; experiments cannot be overwritten')
    require(out != dataset and dataset not in out.parents, 'keep output outside the dataset')
    require((experiment / 'complete.json').is_file(), 'frozen ALF experiment must be complete')
    expected = expected_records(dataset)
    require(len(expected) == 100, 'this fixed comparison requires 100 records')
    input_bases = sum(length for length, _ in expected.values())
    spec = json.loads((experiment / 'protocol.json').read_text())
    require(spec.get('feature') == 'preserve_evidence' and spec.get('batch') == 32
            and spec.get('postcommit_recheck') is False and spec.get('context_rescue') is False
            and spec.get('experiment_role') == 'default_batch_ablation',
            'require default-batch evidence ablation with earlier options disabled')
    binaries = {name: experiment / 'frozen' / name for name in ('baseline', 'candidate')}
    for name, binary in binaries.items():
        require(sha(binary) == spec['binary_sha256'][name]['sha256'], 'frozen binary changed: ' + name)
    verify_files(experiment / 'frozen/source', spec['source_sha256'], 'frozen construction source')
    flags = replace_flags(spec['fixed_flags'], {'-t': '4'})
    require('--batch' in flags and flags[flags.index('--batch') + 1] == '32', 'retain batch=32')
    for positive, negative in (('--representative-consensus', '--no-representative-consensus'),
                               ('--no-context-rescue', '--context-rescue'),
                               ('--no-postcommit-recheck', '--postcommit-recheck')):
        require(positive in flags and negative not in flags, 'incorrect isolated feature flags')
    require(not any(option in flags for option in ('--endpoint-search', '--no-endpoint-search',
                    '--preserve-evidence', '--no-preserve-evidence', '--rescue-postings')),
            'endpoint and evidence flags must remain arm-specific; retain shared posting capacity')
    inputs = [input_list, dataset / 'input.fa', dataset / 'contigs.tsv',
              pg / 'coordinates.json.gz', pg / 'structure.json',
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
    meta = json.loads((pg / 'structure.json').read_text())
    require(meta.get('tool') == 'pangraph' and meta.get('records') == 100
            and meta.get('input_bases') == input_bases
            and meta.get('source_mapping_sha256') == sha(dataset / 'contigs.tsv'),
            'existing PanGraph analysis describes different records')
    require(meta.get('quality_truth') is False, 'PanGraph agreement is not truth accuracy')
    input_hashes = {str(path): sha(path) for path in dict.fromkeys(inputs)}
    expected_payload = graph_payload(old_graph)
    out.mkdir(parents=True, exist_ok=False)
    sources = out / 'analysis_source'
    source_hashes = freeze_files(HERE.glob('*.py'), sources, HERE)
    arms = [arm for arm in ARMS if arm[2] == 4]
    commands = {name: [str(binaries[binary]), '-i', str(input_list), '-o', str(out / name / 'graph'),
                      *flags, *extra_flags(binary, endpoint, preserve)]
                for name, binary, _, endpoint, preserve in arms}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        feature='preserve_evidence', experiment=str(experiment),
        experiment_protocol_sha256=sha(experiment / 'protocol.json'),
        binary_sha256=spec['binary_sha256'], source_sha256=source_hashes, fixed_flags=flags,
        commands=commands, input_sha256=input_hashes, baseline_graph=str(old_graph),
        baseline_payload_sha256=expected_payload, threads=4, batch=32,
        context_rescue=False, postcommit_recheck=False, representative_consensus=True,
        input_records=100, input_bases=input_bases,
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        interpretation='Fixed previously observed real100; all 4950 record pairs; PanGraph agreement, NOT precision/recall or biological truth',
        queue_policy='Five sequential predeclared arms; no parameter sweep or input changes',
        evaluation='Independent all-record reconstruction per arm; decode each unique payload once; compare default/endpoint/preserved with same existing PanGraph',
        reuse_policy='Coordinate scoring reused only for identical decoded block and interval SHA256; independently reconstruct every arm and read own counters',
        analysis_policy='Execute copied frozen source; hash live helpers and frozen copies before and after',
        timing='Complete construction including export; reconstruction and pair analysis measured separately; actual work counters recorded',
        pangraph_analysis=str(pg), per_pair_output='agreement/<arm>_analysis.json retains every record-pair count'))
    summary, payloads = {}, {}
    for name, binary, threads, endpoint, preserve in arms:
        verify_files(HERE, source_hashes, 'live analysis source')
        verify_files(sources, source_hashes, 'frozen analysis source')
        require(sha(binaries[binary]) == spec['binary_sha256'][binary]['sha256'], 'frozen binary changed')
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': 32}), flush=True)
        result = measured(commands[name], arm / 'build', environment('native', binaries[binary], threads),
                          args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'performance.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payloads[name] = graph_payload(arm / 'graph')
        if name == 'baseline':
            require(payloads[name] == expected_payload, 'old default differs from existing default graph')
        if name in EQUIVALENCE:
            require(payloads[name] == payloads[EQUIVALENCE[name]], 'payload equivalence failed: ' + name)
        dump(arm / 'payload_sha256.json', payloads[name])
        metrics = {row['metric']: float(row['value']) for row in rows(arm / 'graph/metrics.tsv')}
        check_modes(metrics, endpoint, preserve, baseline=binary == 'baseline')
        dump(arm / 'metrics.json', metrics)
        audit_result = audit(arm / 'graph', dataset, binaries[binary], arm, sources,
                             threads, args.timeout, args.memory_gib)
        summary[name] = dict(status='success', construct_seconds=result['gnu_wall_seconds'],
            runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            reconstruction_seconds=audit_result['gnu_wall_seconds'], exact_reconstruction=True,
            graph_bytes=sum(path.stat().st_size for path in (arm / 'graph').rglob('*') if path.is_file()),
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            context_rescue=metrics['context_rescue'], postcommit_recheck=metrics['postcommit_recheck'],
            endpoint_search=endpoint, preserve_evidence=preserve, work_metrics=work_metrics(metrics))
        dump(out / 'performance.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    dump(out / 'equivalence.json', {name: dict(matches=baseline, identical=True, payload=payloads[name])
                                  for name, baseline in EQUIVALENCE.items() if name in payloads})
    analysis_cost, analysis_paths, unique_payloads, reuse = {}, {}, {}, {}
    for name in ('baseline', 'endpoint_baseline', 'preserved'):
        key = tuple(sorted(payloads[name].items()))
        if key in unique_payloads:
            analysis_paths[name] = analysis_paths[unique_payloads[key]]
            reuse[name] = unique_payloads[key]
            continue
        unique_payloads[key] = name
        directory = out / (name + '_analysis')
        analysis_paths[name] = directory
        command = [sys.executable, '-B', str(sources / 'real_graph_compare.py'), 'extract', '--tool', 'native',
                   '--graph', str(out / name / 'graph'), '--dataset', str(dataset), '--output', str(directory)]
        result = measured(command, out / (name + '_extract_cost'),
                          environment('external', binaries['candidate'], 4), args.timeout, args.memory_gib)
        require(result['status'] == 'success', 'coordinate extraction failed: ' + name)
        analysis_cost[name + '_extract'] = result
    candidates = list(dict.fromkeys(analysis_paths.values()))
    comparison = [sys.executable, '-B', str(sources / 'real_graph_all_pairs.py'), '--reference', str(pg),
                  '--candidates', *map(str, candidates), '--output', str(out / 'agreement')]
    result = measured(comparison, out / 'all_pairs_cost',
                      environment('external', binaries['candidate'], 4), args.timeout, args.memory_gib)
    require(result['status'] == 'success', 'all-pair analysis failed')
    analysis_cost['all_pairs'] = result
    agreement = json.loads((out / 'agreement/summary.json').read_text())
    require(agreement['records'] == 100 and agreement['record_pairs'] == 4950 and agreement['exhaustive'],
            'real comparison is not exhaustive')
    require(set(agreement['comparisons']) == {path.name for path in candidates},
            'all unique outputs must be compared with the same PanGraph graph')
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input or analysis changed')
    verify_files(HERE, source_hashes, 'live analysis source')
    verify_files(sources, source_hashes, 'frozen analysis source')
    verify_files(experiment / 'frozen/source', spec['source_sha256'], 'frozen construction source')
    require(all(sha(path) == spec['binary_sha256'][name]['sha256'] for name, path in binaries.items()),
            'frozen binary changed during experiment')
    dump(out / 'completion.json', dict(performance=summary, agreement=agreement,
        analysis_paths={name: str(path) for name, path in analysis_paths.items()},
        coordinate_scoring_reused_from=reuse,
        structures={name: json.loads((path / 'structure.json').read_text()) for name, path in analysis_paths.items()},
        analysis_cost=analysis_cost, inputs_unchanged=True, frozen_sources_unchanged=True,
        live_analysis_sources_unchanged=True, exact_reconstruction_records_per_arm=100,
        disabled_matches_old_default=True, endpoint_disabled_matches_old_endpoint=True, quality_truth=False))


if __name__ == '__main__':
    main()
