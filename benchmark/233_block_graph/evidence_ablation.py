"""Frozen evidence-preservation ablation on the existing public ALF inputs.

The optional mechanism preserves original candidates and their rescue opportunity
before endpoint extensions compete in final selection. No truth, new simulations,
parameter sweep, or changed acceptance thresholds enter graph construction.
"""
import argparse
import datetime
import itertools
import json
import os
import pathlib
import shutil
import sys

from endpoint_ablation import evaluate_frozen, freeze_files, graph_payload, verify_files
from external_benchmark import ROOT, dump, environment, historical_search_command, measured, sha
from postcommit_pair_delta import compare, load, self_test
from public_alf_compare import FLAGS, restrict_to_domain, truth_domain
from real_graph_compare import expected_records, relation_segments, require, rows
from search_mechanism_ablation import replace_flags

HERE = pathlib.Path(__file__).resolve().parent
ARMS = [('baseline', 'baseline', 4, False, False),
        ('disabled', 'candidate', 4, False, False),
        ('endpoint_baseline', 'baseline', 4, True, False),
        ('endpoint_disabled', 'candidate', 4, True, False),
        ('preserved', 'candidate', 4, True, True),
        ('preserved_thread1', 'candidate', 1, True, True)]
EQUIVALENCE = {'disabled': 'baseline', 'endpoint_disabled': 'endpoint_baseline',
               'preserved_thread1': 'preserved'}


def extra_flags(binary, endpoint, preserve):
    result = ['--endpoint-search' if endpoint else '--no-endpoint-search']
    if binary == 'candidate':
        result += ['--preserve-evidence' if preserve else '--no-preserve-evidence']
    return result


def check_modes(metrics, endpoint, preserve, baseline=False):
    require(metrics.get('representative_consensus') == 1, 'consensus must stay enabled')
    for key in ('postcommit_recheck', 'context_rescue'):
        require(metrics.get(key) == 0, key + ' must stay disabled')
    require(metrics.get('endpoint_search') == int(endpoint), 'incorrect endpoint-search mode')
    require(metrics.get('preserve_evidence', 0 if baseline else None) == int(preserve),
            'incorrect evidence-preservation mode')
    require(metrics.get('rescue_posting_mode', 0) == 0, 'retain shared posting capacity')


def work_metrics(metrics):
    return {key: value for key, value in metrics.items()
            if key.startswith(('endpoint_', 'evidence_', 'dense_')) or key == 'preserve_evidence'}


def audit(graph, dataset, binary, output, sources, threads, timeout, memory):
    expected = expected_records(dataset)
    result = measured([sys.executable, '-B', str(sources / 'audit.py'), str(graph), '--genomes',
                       str(len(expected))], output / 'reconstruction',
                      environment('external', binary, threads), timeout, memory)
    require(result['status'] == 'success', 'independent reconstruction failed')
    reconstructed = json.loads((output / 'reconstruction/stdout.log').read_text())
    require(reconstructed['contigs'] == len(expected) and reconstructed['input_units'] == len(expected)
            and reconstructed['bases'] == sum(length for length, _ in expected.values())
            and reconstructed['exact_reconstruction'], 'reconstruction did not cover all input records')
    return result


def delta_frozen(arguments):
    """Exact final-coordinate additions/removals against both fixed baselines."""
    parser = argparse.ArgumentParser(description='Offline evidence-preservation position-pair changes')
    parser.add_argument('--experiment', required=True, type=pathlib.Path)
    parser.add_argument('--output', required=True, type=pathlib.Path)
    args = parser.parse_args(arguments)
    self_test()
    experiment = args.experiment.resolve()
    spec = json.loads((experiment / 'protocol.json').read_text())
    truth_path = pathlib.Path(spec['truth'])
    require(sha(truth_path) == spec['input_sha256'][str(truth_path)], 'truth changed')
    truth = load(truth_path)
    domains = {name: truth_domain(mapping) for name, mapping in truth.items()}
    mappings, qualities = {}, {}
    for arm in ('baseline', 'endpoint_baseline', 'preserved'):
        coordinates = load(experiment / arm / 'coordinates.json.gz')
        require(set(coordinates) == set(truth), 'coordinate record names differ')
        mappings[arm] = {name: restrict_to_domain(mapping, domains[name])
                         for name, mapping in coordinates.items()}
        qualities[arm] = json.loads((experiment / arm / 'quality.json').read_text())
    output = {}
    for baseline in ('baseline', 'endpoint_baseline'):
        by_pair = {name: {tuple(sorted((row['first'], row['second']))): row
                         for row in qualities[name]['per_pair']} for name in (baseline, 'preserved')}
        records = []
        for first, second in itertools.combinations(sorted(truth), 2):
            result = compare(relation_segments(mappings[baseline][first], mappings[baseline][second]),
                             relation_segments(mappings['preserved'][first], mappings['preserved'][second]),
                             relation_segments(truth[first], truth[second]))
            for name, prefix in ((baseline, 'before'), ('preserved', 'after')):
                prior = by_pair[name][first, second]
                require(result['truth_pairs'] == prior['truth_pairs'] and
                        result[prefix + '_pairs'] == prior['predicted_pairs'] and
                        result[prefix + '_correct'] == prior['correct_pairs'],
                        'delta does not reproduce existing per-pair quality')
            records.append(dict(first=first, second=second, **result))
        require(records and all(len(values) == len(records) for values in by_pair.values()),
                'quality record-pair set differs')
        totals = {key: sum(row[key] for row in records)
                  for key in records[0] if key not in ('first', 'second')}
        for name, prefix in ((baseline, 'before'), ('preserved', 'after')):
            prior = qualities[name]['totals']
            require(totals['truth_pairs'] == prior['truth_pairs'] and
                    totals[prefix + '_pairs'] == prior['predicted_pairs'] and
                    totals[prefix + '_correct'] == prior['correct_pairs'],
                    'delta does not reproduce existing total quality')
        totals.update(net_correct_change=totals['added_correct'] - totals['removed_correct'],
                      net_false_change=totals['added_false'] - totals['removed_false'])
        totals['recall_change_percentage_points'] = 100 * totals['net_correct_change'] / totals['truth_pairs']
        totals['added_precision'] = totals['added_correct'] / totals['added'] if totals['added'] else None
        totals['final_precision'] = qualities['preserved']['totals']['precision']
        totals['final_precision_above_99_percent'] = totals['final_precision'] is not None and totals['final_precision'] > .99
        output[baseline] = dict(totals=totals, per_pair=records)
    dump(args.output, dict(comparisons=output, candidate='preserved', records=len(truth),
         record_pairs=len(records), existing_quality_reproduced=True,
         caveat='Final graph-wide changes include later-query, consensus, selection and submission effects; direct-candidate preservation does not guarantee final-pair preservation.'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-binary', required=True, type=pathlib.Path)
    parser.add_argument('--candidate-binary', type=pathlib.Path, default=ROOT / 'build-block-recall/block-graph')
    parser.add_argument('--dataset', required=True, type=pathlib.Path)
    parser.add_argument('--truth', type=pathlib.Path)
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=16)
    args = parser.parse_args()
    require(args.timeout > 0 and args.memory_gib > 0, 'resource limits must be positive')
    dataset, out = args.dataset.resolve(), args.output.resolve()
    truth_path = (args.truth or dataset / 'truth_coordinates.json.gz').resolve()
    require(not out.exists(), 'output exists; experiments cannot be overwritten')
    require(out != dataset and dataset not in out.parents, 'keep output outside the dataset')
    inputs = [dataset / 'input.list', dataset / 'input.fa', dataset / 'contigs.tsv', truth_path]
    if (dataset / 'dataset.json').is_file():
        inputs.append(dataset / 'dataset.json')
    require(all(path.is_file() for path in inputs), 'missing existing prepared ALF inputs')
    fasta_paths = [pathlib.Path(line.strip()) for line in (dataset / 'input.list').read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith('#')]
    require(fasta_paths and all(path.is_absolute() and path.is_file() for path in fasta_paths),
            'input.list must contain existing absolute FASTA paths')
    record_count = len(expected_records(dataset))
    require(record_count > 0, 'prepared dataset is empty')
    binaries = {'baseline': args.baseline_binary.resolve(), 'candidate': args.candidate_binary.resolve()}
    require(all(path.is_file() and os.access(path, os.X_OK) for path in binaries.values()),
            'missing or non-executable binary')
    out.mkdir(parents=True, exist_ok=False)
    frozen = out / 'frozen'
    frozen.mkdir()
    binary_hashes = {}
    for name, path in binaries.items():
        before = sha(path)
        shutil.copy2(path, frozen / name)
        require(before == sha(path) == sha(frozen / name), 'binary changed while freezing')
        binary_hashes[name] = {'original': str(path), 'sha256': before}
    sources = [ROOT / 'CMakeLists.txt', *sorted((ROOT / 'src').glob('block_graph*')),
               *sorted((ROOT / 'tests').glob('block_graph*')), *sorted(HERE.glob('*.py')),
               *[ROOT / 'RabbitSketch/src' / name for name in
                 ('BinDash.cpp', 'BinDash.h', 'Kssd.cpp', 'Sketch.h', 'shuffle.cpp')]]
    source_hashes = freeze_files(sources, frozen / 'source', ROOT)
    analysis_dir = frozen / 'source' / HERE.relative_to(ROOT)
    analysis_hashes = {str(path.relative_to(HERE)): sha(path) for path in HERE.glob('*.py')}
    flags = replace_flags(FLAGS, {'-t': '4', '--batch': '32'})
    flags += ['--representative-consensus', '--no-postcommit-recheck', '--no-context-rescue']
    commands = {name: [str(frozen / binary), '-i', str(dataset / 'input.list'),
                      '-o', str(out / name / 'graph'), *replace_flags(flags, {'-t': str(threads)}),
                      *extra_flags(binary, endpoint, preserve)]
                for name, binary, threads, endpoint, preserve in ARMS}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    input_hashes = {str(path): sha(path) for path in dict.fromkeys([*inputs, *fasta_paths])}
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        feature='preserve_evidence', hypothesis='Preserve original candidates and pre-extension rescue tasks until candidate collection finishes',
        dataset=str(dataset), dataset_role='Previously observed public ALF development ablation',
        truth=str(truth_path), input_sha256=input_hashes, binary_sha256=binary_hashes,
        source_sha256=source_hashes, analysis_sha256=analysis_hashes, commands=commands,
        record_count=record_count, batch=32, experiment_role='default_batch_ablation', fixed_flags=flags,
        arms=ARMS, context_rescue=False, postcommit_recheck=False, representative_consensus=True,
        optional_min_span_tiles=False, optional_coalesce=False,
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        queue_policy='Sequential predeclared arms once; stop on failure; no scans or input changes',
        truth_policy='Only offline frozen evaluators receive truth; never graph construction',
        evaluation='Full aligned-position pairs including substitutions; independent reconstruction for every arm; mandatory preserved 1/4-thread identity',
        reuse_policy='Coordinate scoring reused only for identical decoded block and interval payload SHA256; reconstruct every arm and read its own counters',
        decision='Each dataset final graph Precision > 99%, then net Recall gain; added-part precision is diagnostic, not acceptance criterion',
        analysis_policy='Execute copied frozen Python source; verify frozen files, inputs and live imported helpers before and after',
        cost_policy='GNU-time complete construction including export; scoring and pair deltas measured separately; actual work counters',
        interpretation='Observed development data, not independent final validation; report negative outcomes; one timing is not a significance estimate'))
    summary, payloads = {}, {}
    for name, binary, threads, endpoint, preserve in ARMS:
        verify_files(HERE, analysis_hashes, 'live analysis source')
        verify_files(frozen / 'source', source_hashes, 'frozen source')
        require(sha(frozen / binary) == binary_hashes[binary]['sha256'], 'frozen binary changed')
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': 32}), flush=True)
        result = measured(commands[name], arm / 'build', environment('native', frozen / binary, threads),
                          args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'summary.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payload = graph_payload(arm / 'graph')
        dump(arm / 'payload_sha256.json', payload)
        if name in EQUIVALENCE:
            require(payload == payloads[EQUIVALENCE[name]], 'payload equivalence failed: ' + name)
        reuse = next((previous for previous, value in payloads.items() if value == payload), None)
        payloads[name] = payload
        if reuse:
            audit_result = audit(arm / 'graph', dataset, frozen / binary, arm, analysis_dir,
                                 threads, args.timeout, args.memory_gib)
            for filename in ('coordinates.json.gz', 'quality.json', 'structure.json'):
                shutil.copy2(out / reuse / filename, arm / filename)
            quality = json.loads((arm / 'quality.json').read_text())['totals']
            structure = json.loads((arm / 'structure.json').read_text())
            metrics = {row['metric']: float(row['value']) for row in rows(arm / 'graph/metrics.tsv')}
            dump(arm / 'metrics.json', metrics)
            dump(arm / 'evaluation.json', dict(quality=quality, structure=structure, metrics=metrics,
                 coordinate_scoring_reused_from=reuse, identical_payload=payload, independent_reconstruction=True))
            evaluation_seconds = audit_result['gnu_wall_seconds']
        else:
            evaluation = measured([sys.executable, '-B', str(analysis_dir / 'evidence_ablation.py'), 'evaluate',
                '--graph', str(arm / 'graph'), '--dataset', str(dataset), '--truth', str(truth_path),
                '--binary', str(frozen / binary), '--output', str(arm)], arm / 'evaluation_cost',
                environment('external', frozen / binary, threads), args.timeout, args.memory_gib)
            require(evaluation['status'] == 'success', 'frozen evaluation failed: ' + name)
            evaluated = json.loads((arm / 'evaluation.json').read_text())
            quality, structure, metrics = (evaluated[key] for key in ('quality', 'structure', 'metrics'))
            evaluation_seconds = evaluation['gnu_wall_seconds']
        check_modes(metrics, endpoint, preserve, baseline=binary == 'baseline')
        summary[name] = dict(status='success', **quality,
            construct_seconds=result['gnu_wall_seconds'], runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            evaluation_seconds=evaluation_seconds, coordinate_scoring_reused_from=reuse,
            graph_bytes=sum(path.stat().st_size for path in (arm / 'graph').rglob('*') if path.is_file()),
            blocks=structure['blocks'], block_n50=structure['block_length_n50'],
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            work_metrics=work_metrics(metrics), endpoint_search=endpoint, preserve_evidence=preserve,
            context_rescue=metrics['context_rescue'], postcommit_recheck=metrics['postcommit_recheck'],
            exact_reconstruction=True,
            final_precision_above_99_percent=quality['precision'] is not None and quality['precision'] > .99)
        dump(out / 'summary.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    delta = measured([sys.executable, '-B', str(analysis_dir / 'evidence_ablation.py'), 'delta',
                      '--experiment', str(out), '--output', str(out / 'pair_delta.json')],
                     out / 'pair_delta_cost', environment('external', frozen / 'candidate', 4),
                     args.timeout, args.memory_gib)
    require(delta['status'] == 'success', 'frozen final coordinate delta failed')
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input changed during experiment')
    verify_files(HERE, analysis_hashes, 'live analysis source')
    verify_files(frozen / 'source', source_hashes, 'frozen source')
    require(all(sha(frozen / name) == entry['sha256'] for name, entry in binary_hashes.items()),
            'frozen binary changed during experiment')
    dump(out / 'equivalence.json', {name: dict(matches=baseline, identical=True, payload=payloads[name])
                                  for name, baseline in EQUIVALENCE.items()})
    dump(out / 'complete.json', dict(all_arms_completed=True, inputs_unchanged=True,
         frozen_sources_unchanged=True, live_analysis_sources_unchanged=True,
         disabled_matches_old_default=True, endpoint_disabled_matches_old_endpoint=True,
         preserved_thread_1_4_identical=True, position_pair_deltas_complete=True,
         final_precision_above_99_percent={arm: entry['final_precision_above_99_percent']
                                          for arm, entry in summary.items()}))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'evaluate':
        evaluate_frozen(sys.argv[2:])
    elif len(sys.argv) > 1 and sys.argv[1] == 'delta':
        delta_frozen(sys.argv[2:])
    else:
        main()
