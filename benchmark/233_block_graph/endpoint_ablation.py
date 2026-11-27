"""Frozen endpoint-search ablation on existing public ALF development data.

Only endpoint search differs. Batch=32, BinDash, anchors, acceptance and terminal
checks remain fixed. Context rescue and postcommit recheck stay explicitly off.
No biological simulations, new inputs, parameter scan or truth-guided matching.
All scoring runs from frozen Python source, after construction has finished.
"""
import argparse
import datetime
import gzip
import json
import os
import pathlib
import shutil
import sys

from context_ablation import graph_payload
from external_benchmark import ROOT, dump, environment, historical_search_command, measured, sha
from public_alf_compare import FLAGS
from real_graph_compare import expected_records, require
from search_mechanism_ablation import evaluate_graph, replace_flags

HERE = pathlib.Path(__file__).resolve().parent


def freeze_files(paths, destination, relative_to):
    hashes = {}
    for path in sorted(set(paths)):
        if not path.is_file():
            continue
        relative = path.relative_to(relative_to)
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        before = sha(path)
        shutil.copy2(path, target)
        require(before == sha(path) == sha(target), 'file changed while freezing: ' + str(path))
        hashes[str(relative)] = before
    return hashes


def verify_files(root, hashes, description):
    require(all((root / path).is_file() and sha(root / path) == digest
                for path, digest in hashes.items()), description + ' changed during experiment')


def check_modes(metrics, enabled):
    require(metrics.get('representative_consensus') == 1, 'consensus must stay enabled')
    require(metrics.get('postcommit_recheck') == 0, 'postcommit recheck must stay disabled')
    require(metrics.get('context_rescue') == 0, 'context rescue must stay disabled')
    require(metrics.get('endpoint_search', 0) == enabled, 'incorrect endpoint-search mode')
    require(metrics.get('preserve_evidence', 0) == 0, 'endpoint-only ablation must disable evidence preservation')


def evaluate_frozen(arguments):
    """This subcommand is launched exclusively from the frozen source tree."""
    parser = argparse.ArgumentParser(description='Offline evaluation using frozen analysis source')
    for name in ('graph', 'dataset', 'truth', 'binary', 'output'):
        parser.add_argument('--' + name, required=True, type=pathlib.Path)
    args = parser.parse_args(arguments)
    with gzip.open(args.truth, 'rt') as handle:
        truth = json.load(handle)
    quality, structure, metrics = evaluate_graph(args.graph, args.dataset, truth,
                                                  args.binary, args.output)
    expected = expected_records(args.dataset)
    reconstructed = json.loads((args.output / 'reconstruction/stdout.log').read_text())
    require(reconstructed['contigs'] == len(expected) and reconstructed['input_units'] == len(expected)
            and reconstructed['bases'] == sum(length for length, _ in expected.values())
            and reconstructed['exact_reconstruction'], 'reconstruction did not cover all input records')
    dump(args.output / 'evaluation.json', dict(quality=quality, structure=structure, metrics=metrics))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-binary', required=True, type=pathlib.Path)
    parser.add_argument('--candidate-binary', type=pathlib.Path,
                        default=ROOT / 'build-block-recall/block-graph')
    parser.add_argument('--dataset', required=True, type=pathlib.Path)
    parser.add_argument('--truth', type=pathlib.Path)
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--threads', type=int, choices=(1, 4), default=4)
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
    fasta_paths = [pathlib.Path(line.strip())
                   for line in (dataset / 'input.list').read_text().splitlines()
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
    flags = replace_flags(FLAGS, {'-t': str(args.threads), '--batch': '32'})
    flags += ['--representative-consensus', '--no-postcommit-recheck', '--no-context-rescue']
    other_threads = 1 if args.threads == 4 else 4
    arms = [('baseline', 'baseline', args.threads, []),
            ('disabled', 'candidate', args.threads, ['--no-endpoint-search']),
            ('enabled', 'candidate', args.threads, ['--endpoint-search']),
            (f'enabled_thread{other_threads}', 'candidate', other_threads, ['--endpoint-search'])]
    commands = {name: [str(frozen / binary), '-i', str(dataset / 'input.list'),
                      '-o', str(out / name / 'graph'),
                      *replace_flags(flags, {'-t': str(threads)}), *extra]
                for name, binary, threads, extra in arms}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    input_hashes = {str(path): sha(path) for path in dict.fromkeys([*inputs, *fasta_paths])}
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        feature='endpoint_search', hypothesis='Anchored intermediate endpoints can recover otherwise rejected extensions',
        dataset=str(dataset), dataset_role='Previously observed public ALF development ablation',
        truth=str(truth_path), input_sha256=input_hashes, binary_sha256=binary_hashes,
        source_sha256=source_hashes, analysis_sha256=analysis_hashes, commands=commands,
        record_count=record_count, batch=32, experiment_role='default_batch_ablation', fixed_flags=flags,
        context_rescue=False, postcommit_recheck=False, representative_consensus=True,
        optional_min_span_tiles=False, optional_coalesce=False,
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        queue_policy='Sequential, one run per declared arm; stop on failure; no scans or input changes',
        truth_policy='Only the offline frozen evaluator receives truth; never graph construction',
        evaluation='Full aligned-position pairs including substitutions; independent complete reconstruction; mandatory 1/4-thread identity',
        analysis_policy='Execute copied frozen Python source; verify frozen files, inputs and live imported helpers before and after',
        cost_policy='GNU-time complete construction including export; scoring measured separately',
        interpretation='Observed development data, not independent final validation; report negative outcomes; one timing is not a significance estimate'))
    summary, payloads = {}, {}
    for name, binary, threads, _ in arms:
        verify_files(HERE, analysis_hashes, 'live analysis source')
        verify_files(frozen / 'source', source_hashes, 'frozen source')
        require(sha(frozen / binary) == binary_hashes[binary]['sha256'], 'frozen binary changed')
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': 32}), flush=True)
        result = measured(commands[name], arm / 'build',
                          environment('native', frozen / binary, threads), args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'summary.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payloads[name] = graph_payload(arm / 'graph')
        dump(arm / 'payload_sha256.json', payloads[name])
        if name == 'disabled':
            require(payloads[name] == payloads['baseline'], 'disabled output differs from frozen baseline')
            dump(out / 'disabled_equivalence.json', {'identical': True, 'payload': payloads[name]})
        if name.startswith('enabled_thread'):
            require(payloads[name] == payloads['enabled'], 'thread-dependent enabled output')
        evaluation = measured([sys.executable, '-B', str(analysis_dir / 'endpoint_ablation.py'), 'evaluate',
            '--graph', str(arm / 'graph'), '--dataset', str(dataset), '--truth', str(truth_path),
            '--binary', str(frozen / binary), '--output', str(arm)], arm / 'evaluation_cost',
            environment('external', frozen / binary, threads), args.timeout, args.memory_gib)
        require(evaluation['status'] == 'success', 'frozen evaluation failed: ' + name)
        evaluated = json.loads((arm / 'evaluation.json').read_text())
        quality, structure, metrics = (evaluated[key] for key in ('quality', 'structure', 'metrics'))
        check_modes(metrics, name.startswith('enabled'))
        summary[name] = dict(status='success', **quality,
            construct_seconds=result['gnu_wall_seconds'], runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            evaluation_seconds=evaluation['gnu_wall_seconds'],
            graph_bytes=sum(path.stat().st_size for path in (arm / 'graph').rglob('*') if path.is_file()),
            blocks=structure['blocks'], block_n50=structure['block_length_n50'],
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            endpoint_metrics={key: value for key, value in metrics.items() if key.startswith('endpoint_')},
            context_rescue=metrics['context_rescue'], postcommit_recheck=metrics['postcommit_recheck'],
            exact_reconstruction=True)
        dump(out / 'summary.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input changed during experiment')
    verify_files(HERE, analysis_hashes, 'live analysis source')
    verify_files(frozen / 'source', source_hashes, 'frozen source')
    require(all(sha(frozen / name) == entry['sha256'] for name, entry in binary_hashes.items()),
            'frozen binary changed during experiment')
    dump(out / 'thread_equivalence.json', {'identical': True,
         'arms': {name: payload for name, payload in payloads.items() if name.startswith('enabled')}})
    dump(out / 'complete.json', {'all_arms_completed': True, 'inputs_unchanged': True,
         'frozen_sources_unchanged': True, 'live_analysis_sources_unchanged': True,
         'disabled_matches_baseline': True, 'enabled_thread_1_4_identical': True})


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'evaluate':
        evaluate_frozen(sys.argv[2:])
    else:
        main()
