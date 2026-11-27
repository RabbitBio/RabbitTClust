"""Fixed real100 context ablation; PanGraph agreement is not truth accuracy.

Reuse binaries frozen by context_ablation.py at batch=32, prepared real records,
and the existing PanGraph result. No simulations, reselection, parameter scans,
or new PanGraph run. Postcommit recheck stays disabled in every arm.
"""
import argparse
import datetime
import json
import pathlib
import shutil
import sys

from context_ablation import graph_payload
from external_benchmark import dump, environment, historical_search_command, measured, sha
from real_graph_compare import expected_records, require, rows
from search_mechanism_ablation import replace_flags

HERE = pathlib.Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', required=True, type=pathlib.Path,
                        help='Frozen context_ablation.py experiment with batch=32')
    parser.add_argument('--output', required=True, type=pathlib.Path)
    parser.add_argument('--threads', type=int, choices=(4, 8), default=4)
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
                        default=HERE / 'consensus_real100_20261127/candidate_analysis',
                        help='Existing best native coordinate analysis, reused read-only')
    args = parser.parse_args()
    require(args.timeout > 0 and args.memory_gib > 0, 'resource limits must be positive')
    experiment, out = args.experiment.resolve(), args.output.resolve()
    dataset, input_list = args.dataset.resolve(), args.input_list.resolve()
    old_graph, pg = args.old_native_graph.resolve(), args.pangraph_analysis.resolve()
    baseline_analysis = args.baseline_analysis.resolve()
    require(not out.exists(), 'output exists; experiments cannot be overwritten')
    require(out != dataset and dataset not in out.parents, 'keep output outside the dataset')
    expected = expected_records(dataset)
    require(len(expected) == 100, 'this fixed comparison requires 100 records')
    input_bases = sum(length for length, _ in expected.values())
    spec = json.loads((experiment / 'protocol.json').read_text())
    require(spec.get('batch') == 32 and spec.get('postcommit_recheck') is False and
            spec.get('experiment_role') == 'default_batch_ablation',
            'require a frozen default-batch context ablation with postcommit recheck disabled')
    binaries = {name: experiment / 'frozen' / name for name in ('baseline', 'candidate')}
    for name, binary in binaries.items():
        require(sha(binary) == spec['binary_sha256'][name]['sha256'], 'frozen binary changed: ' + name)
    for relative, digest in spec['source_sha256'].items():
        require(sha(experiment / 'frozen/source' / relative) == digest, 'frozen source changed: ' + relative)
    flags = replace_flags(spec['fixed_flags'], {'-t': str(args.threads)})
    require('--batch' in flags and flags[flags.index('--batch') + 1] == '32',
            'the real comparison must retain batch=32')
    require('--representative-consensus' in flags and '--no-representative-consensus' not in flags,
            'the best-profile substitution consensus must remain enabled')
    require('--no-postcommit-recheck' in flags and '--postcommit-recheck' not in flags,
            'postcommit recheck must remain explicitly disabled')
    require('--context-rescue' not in flags and '--no-context-rescue' not in flags,
            'context rescue must be arm-specific')
    inputs = [input_list, dataset / 'input.fa', dataset / 'contigs.tsv',
              pg / 'coordinates.json.gz', pg / 'structure.json',
              baseline_analysis / 'coordinates.json.gz', baseline_analysis / 'structure.json',
              old_graph / 'blocks.fa.gz', old_graph / 'intervals.tsv.gz']
    if (dataset / 'dataset.json').is_file():
        inputs.append(dataset / 'dataset.json')
    fasta_paths = [pathlib.Path(line.strip()) for line in input_list.read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith('#')]
    require(fasta_paths and all(p.is_absolute() and p.is_file() for p in fasta_paths),
            'input list must contain existing absolute FASTA paths')
    inputs += fasta_paths
    require(baseline_analysis.name != 'enabled_analysis', 'analysis directory names must differ')
    require(all(path.is_file() for path in inputs), 'missing existing input/analysis file')
    source_mapping_sha = sha(dataset / 'contigs.tsv')
    for directory, tool in ((baseline_analysis, 'native'), (pg, 'pangraph')):
        meta = json.loads((directory / 'structure.json').read_text())
        require(meta.get('tool') == tool and meta.get('records') == 100 and
                meta.get('input_bases') == input_bases and
                meta.get('source_mapping_sha256') == source_mapping_sha,
                'existing analysis does not describe the same 100 complete records')
        require(meta.get('quality_truth') is False,
                'cross-tool coordinate agreement must not be presented as truth accuracy')
        if tool == 'native':
            require(pathlib.Path(meta['graph']).resolve() == old_graph,
                    'existing native analysis describes a different baseline graph')
    input_hashes = {str(path): sha(path) for path in dict.fromkeys(inputs)}
    expected_payload = graph_payload(old_graph)
    out.mkdir(parents=True, exist_ok=False)
    sources = out / 'analysis_source'
    sources.mkdir()
    source_hashes = {}
    for source in sorted(HERE.glob('*.py')):
        before = sha(source)
        shutil.copy2(source, sources / source.name)
        require(before == sha(source) == sha(sources / source.name), 'analysis source changed while freezing')
        source_hashes[source.name] = before
    arms = [('baseline', 'baseline', []), ('disabled', 'candidate', ['--no-context-rescue']),
            ('enabled', 'candidate', ['--context-rescue'])]
    commands = {name: [str(binaries[binary]), '-i', str(input_list), '-o', str(out / name / 'graph'),
                      *flags, *extra] for name, binary, extra in arms}
    commands = {name: historical_search_command(command) for name, command in commands.items()}
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        experiment=str(experiment), experiment_protocol_sha256=sha(experiment / 'protocol.json'),
        binary_sha256=spec['binary_sha256'], source_sha256=source_hashes, fixed_flags=flags,
        commands=commands, input_sha256=input_hashes, baseline_graph=str(old_graph),
        baseline_payload_sha256=expected_payload, threads=args.threads, batch=32,
        postcommit_recheck=False, input_records=100, input_bases=input_bases,
        construction_timeout_seconds=args.timeout, construction_memory_gib=args.memory_gib,
        interpretation='Fixed previously observed real100; all 4950 record pairs; PanGraph agreement, NOT precision/recall or biological truth',
        queue_policy='One sequential baseline/disabled/enabled run; no parameter sweep or input changes',
        evaluation='Independent reconstruction of all 100 sequences in every arm; decode enabled coordinates and compare both native arms with existing PanGraph',
        timing='Full construction including context indexing/export; reconstruction and coordinate analysis measured separately',
        baseline_analysis=str(baseline_analysis), pangraph_analysis=str(pg),
        per_pair_output='agreement/<analysis-name>.json retains counts for every record pair'))
    summary, payloads = {}, {}
    for name, binary, _ in arms:
        arm = out / name
        arm.mkdir()
        print(json.dumps({'starting': name, 'batch': 32}), flush=True)
        result = measured(commands[name], arm / 'build',
                          environment('native', binaries[binary], args.threads), args.timeout, args.memory_gib)
        summary[name] = {'status': result['status']}
        dump(out / 'performance.json', summary)
        require(result['status'] == 'success', 'construction failed: ' + name)
        payloads[name] = graph_payload(arm / 'graph')
        if name in ('baseline', 'disabled'):
            require(payloads[name] == expected_payload, name + ' payload differs from published best configuration')
        dump(arm / 'payload_sha256.json', payloads[name])
        metrics = {row['metric']: float(row['value']) for row in rows(arm / 'graph/metrics.tsv')}
        for option in ('endpoint_search', 'preserve_evidence'):
            require(metrics.get(option, 0) == 0, option + ' must stay disabled in historical context ablation')
        require(metrics.get('representative_consensus') == 1, 'consensus was unexpectedly disabled')
        require(metrics.get('postcommit_recheck') == 0, 'postcommit recheck was unexpectedly enabled')
        require(metrics.get('context_rescue', 0) == (name == 'enabled'), 'incorrect context rescue mode')
        dump(arm / 'metrics.json', metrics)
        audit = measured([sys.executable, str(sources / 'audit.py'), str(arm / 'graph'), '--genomes', '100'],
                         arm / 'reconstruction', environment('external', binaries[binary], args.threads),
                         args.timeout, args.memory_gib)
        require(audit['status'] == 'success', 'independent reconstruction failed: ' + name)
        reconstructed = json.loads((arm / 'reconstruction/stdout.log').read_text())
        require(reconstructed['contigs'] == 100 and reconstructed['input_units'] == 100 and
                reconstructed['bases'] == input_bases and reconstructed['exact_reconstruction'],
                'reconstruction did not cover all 100 complete records')
        summary[name] = dict(status='success', construct_seconds=result['gnu_wall_seconds'],
            runner_seconds=result['runner_wall_seconds'],
            peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)']) / 2**20,
            reconstruction_seconds=audit['gnu_wall_seconds'], exact_reconstruction=True,
            graph_bytes=sum(p.stat().st_size for p in (arm / 'graph').rglob('*') if p.is_file()),
            alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
            postcommit_recheck=metrics['postcommit_recheck'],
            context_metrics={key: value for key, value in metrics.items() if key.startswith('context_')})
        dump(out / 'performance.json', summary)
        print(json.dumps({'arm': name, 'result': summary[name]}), flush=True)
    dump(out / 'baseline_equivalence.json', {'released_equals_existing': True,
                                           'disabled_equals_released': True, 'payload': expected_payload})
    extraction = [sys.executable, str(sources / 'real_graph_compare.py'), 'extract', '--tool', 'native',
                  '--graph', str(out / 'enabled/graph'), '--dataset', str(dataset),
                  '--output', str(out / 'enabled_analysis')]
    comparison = [sys.executable, str(sources / 'real_graph_all_pairs.py'), '--reference', str(pg),
                  '--candidates', str(baseline_analysis), str(out / 'enabled_analysis'),
                  '--output', str(out / 'agreement')]
    analysis_cost = {}
    for name, command in (('extract', extraction), ('all_pairs', comparison)):
        result = measured(command, out / (name + '_cost'),
                          environment('external', binaries['candidate'], args.threads), args.timeout, args.memory_gib)
        require(result['status'] == 'success', 'analysis failed: ' + name)
        analysis_cost[name] = result
    agreement = json.loads((out / 'agreement/summary.json').read_text())
    require(agreement['records'] == 100 and agreement['record_pairs'] == 4950 and agreement['exhaustive'],
            'real comparison is not exhaustive')
    require(set(agreement['comparisons']) == {baseline_analysis.name, 'enabled_analysis'},
            'both native arms must be compared with the same PanGraph graph')
    require(input_hashes == {path: sha(path) for path in input_hashes}, 'input/analysis changed during experiment')
    require(all(sha(path) == spec['binary_sha256'][name]['sha256'] for name, path in binaries.items()),
            'frozen binary changed during experiment')
    dump(out / 'completion.json', dict(performance=summary, agreement=agreement,
        structure=json.loads((out / 'enabled_analysis/structure.json').read_text()),
        analysis_cost=analysis_cost, inputs_unchanged=True, exact_reconstruction_records_per_arm=100,
        disabled_matches_released=True, quality_truth=False))


if __name__ == '__main__':
    main()
