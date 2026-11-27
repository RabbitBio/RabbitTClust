"""Frozen historical-context rescue ablation on an existing public ALF case.

Construction never receives truth. PAM3 and PAM9 are observed development data,
not independent final validation. The first batch has no historical contexts:
an input fitting in one batch is a required no-effect control. A smaller batch
can expose the mechanism, but is not evidence about the default batch profile.
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
import pathlib
import shutil
import time

from external_benchmark import ROOT, dump, environment, historical_search_command, measured, sha
from public_alf_compare import FLAGS
from real_graph_compare import expected_records, require
from search_mechanism_ablation import evaluate_graph, replace_flags


def payload_hash(path):
    digest = hashlib.sha256()
    with gzip.open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def graph_payload(graph):
    return {name: payload_hash(graph / name)
            for name in ('blocks.fa.gz', 'intervals.tsv.gz')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-binary', type=pathlib.Path,
                        default=pathlib.Path('/tmp/rabbit-context-baseline.FW89jT/native'))
    parser.add_argument('--candidate-binary', type=pathlib.Path,
                        default=ROOT / 'build-block-recall/block-graph')
    parser.add_argument('--dataset', required=True, type=pathlib.Path)
    parser.add_argument('--truth', type=pathlib.Path,
                        help='Defaults to DATASET/truth_coordinates.json.gz')
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--batch', type=int, default=32,
                        help='Fixed across all arms; smaller values are mechanism-exposure ablations')
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=16)
    parser.add_argument('--thread-check', action='store_true',
                        help='Also compare enabled payloads at 1 and 4 threads')
    args = parser.parse_args()
    require(args.batch > 0 and args.threads > 0 and args.timeout > 0 and args.memory_gib > 0,
            'batch, thread and resource limits must be positive')
    dataset, out = args.dataset.resolve(), args.output.resolve()
    truth_path = (args.truth or dataset / 'truth_coordinates.json.gz').resolve()
    require(not out.exists(), 'output already exists; experiments cannot be overwritten')
    require(out != dataset and dataset not in out.parents, 'keep output outside the dataset')
    inputs = [dataset / 'input.list', dataset / 'input.fa',
              dataset / 'contigs.tsv', truth_path]
    if (dataset / 'dataset.json').is_file():
        inputs.append(dataset / 'dataset.json')
    require(all(path.is_file() for path in inputs), 'missing prepared dataset/truth file')
    input_paths = [pathlib.Path(line.strip())
                   for line in (dataset / 'input.list').read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith('#')]
    require(input_paths and all(p.is_absolute() and p.is_file() for p in input_paths),
            'prepared input.list must contain existing absolute FASTA paths')
    record_count = len(expected_records(dataset))
    require(record_count > 0, 'prepared dataset has no records')
    single_batch = record_count <= args.batch
    binaries = {'baseline': args.baseline_binary.resolve(),
                'candidate': args.candidate_binary.resolve()}
    require(all(p.is_file() and os.access(p, os.X_OK) for p in binaries.values()),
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
               *sorted((ROOT / 'tests').glob('block_graph*')),
               *sorted(pathlib.Path(__file__).resolve().parent.glob('*.py')),
               *[ROOT / 'RabbitSketch/src' / name for name in
                 ('BinDash.cpp', 'BinDash.h', 'Kssd.cpp', 'Sketch.h', 'shuffle.cpp')]]
    source_hashes = {}
    for source in sources:
        if not source.is_file():
            continue
        relative = source.relative_to(ROOT)
        target = frozen / 'source' / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        before = sha(source)
        shutil.copy2(source, target)
        require(before == sha(source) == sha(target), 'source changed while freezing')
        source_hashes[str(relative)] = before
    # Explicit flags isolate context rescue from the previous recheck feature.
    # Do not use legacy_command: substitution consensus must remain enabled.
    flags = replace_flags(FLAGS, {'-t': str(args.threads), '--batch': str(args.batch)})
    flags += ['--representative-consensus', '--no-postcommit-recheck']
    arms = [('baseline', 'baseline', args.threads, []),
            ('disabled', 'candidate', args.threads, ['--no-context-rescue']),
            ('enabled', 'candidate', args.threads, ['--context-rescue'])]
    if args.thread_check:
        arms += [(f'enabled_thread{threads}', 'candidate', threads, ['--context-rescue'])
                 for threads in (1, 4) if threads != args.threads]
    commands = {name: [str(frozen / binary), '-i', str(dataset / 'input.list'),
                      '-o', str(out / name / 'graph'),
                      *replace_flags(flags, {'-t': str(threads)}), *extra]
                for name, binary, threads, extra in arms}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    input_hashes = {str(p): sha(p) for p in dict.fromkeys([*inputs, *input_paths])}
    protocol = dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        hypothesis='Observed historical-member contexts can recover tile-boundary-limited matches',
        dataset=str(dataset), dataset_role='Previously observed public ALF development ablation',
        truth=str(truth_path), input_sha256=input_hashes, binary_sha256=binary_hashes,
        source_sha256=source_hashes, commands=commands, record_count=record_count,
        batch=args.batch, historical_contexts_available=not single_batch,
        experiment_role=('default_batch_ablation' if args.batch == 32
                         else 'mechanism_exposure_batch_override'),
        single_batch_expectation=('Enabled and disabled graph payloads must be identical'
                                  if single_batch else 'Not applicable: historical batches exist'),
        fixed_flags=flags, postcommit_recheck=False,
        optional_min_span_tiles=False, optional_coalesce=False,
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        queue_policy='Sequential, one run per declared arm; stop on failure; no threshold scans',
        truth_policy='Truth is loaded only by the offline evaluator, never passed to construction',
        evaluation='Full aligned-position pairs, including substitutions; independent complete reconstruction',
        cost_policy='GNU-time full construction including context indexing/export; scoring reported separately',
        interpretation='Report negative outcomes; batch overrides are not default-profile results; one timing per arm is not a significance estimate')
    dump(out / 'protocol.json', protocol)
    with gzip.open(truth_path, 'rt') as handle:
        truth = json.load(handle)
    summary, payloads = {}, {}
    for name, binary, threads, _ in arms:
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': args.batch}), flush=True)
        result = measured(commands[name], arm / 'build',
                          environment('native', frozen / binary, threads),
                          args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'summary.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payloads[name] = graph_payload(arm / 'graph')
        dump(arm / 'payload_sha256.json', payloads[name])
        if name == 'disabled':
            require(payloads[name] == payloads['baseline'],
                    'disabled candidate differs from the frozen baseline')
            dump(out / 'disabled_equivalence.json', {'identical': True, 'payload': payloads[name]})
        if name == 'enabled' and single_batch:
            require(payloads[name] == payloads['disabled'],
                    'historical-context rescue changed a single-batch graph')
            dump(out / 'single_batch_equivalence.json',
                 {'identical': True, 'record_count': record_count, 'batch': args.batch,
                  'payload': payloads[name]})
        if name.startswith('enabled_thread'):
            require(payloads[name] == payloads['enabled'], 'thread-dependent enabled output')
        started = time.monotonic()
        quality, structure, metrics = evaluate_graph(arm / 'graph', dataset, truth,
                                                      frozen / binary, arm)
        require(metrics.get('postcommit_recheck') == 0,
                'postcommit recheck must stay disabled for every arm')
        for option in ('endpoint_search', 'preserve_evidence'):
            require(metrics.get(option, 0) == 0, option + ' must stay disabled in historical context ablation')
        summary[name] = dict(status='success', **quality,
            construct_seconds=result['gnu_wall_seconds'],
            runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            evaluation_seconds=time.monotonic() - started,
            graph_bytes=sum(p.stat().st_size for p in (arm / 'graph').rglob('*') if p.is_file()),
            blocks=structure['blocks'], block_n50=structure['block_length_n50'],
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            context_metrics={key: value for key, value in metrics.items() if key.startswith('context_')},
            postcommit_recheck=metrics['postcommit_recheck'], exact_reconstruction=True)
        dump(out / 'summary.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input changed during experiment')
    if args.thread_check:
        dump(out / 'thread_equivalence.json', {'identical': True,
             'arms': {name: payload for name, payload in payloads.items() if name.startswith('enabled')}})
    dump(out / 'complete.json', {'all_arms_completed': True, 'inputs_unchanged': True,
                                'disabled_matches_baseline': True,
                                'single_batch_no_effect': True if single_batch else None})


if __name__ == '__main__':
    main()
