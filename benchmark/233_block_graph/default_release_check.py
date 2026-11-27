"""Validate a default promotion against completed, frozen evidence experiments.

Run ordinary defaults and both one-switch opt-outs. Compare decoded blocks and
interval paths with the previously scored graphs (plus occurrence/edge exports
where the frozen graph materialized them), and independently reconstruct every
record. This is release equivalence testing, not a new accuracy experiment.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import pathlib
import shutil
import sys

from endpoint_ablation import freeze_files, verify_files
from external_benchmark import ROOT, dump, environment, measured, sha
from real_graph_compare import require

HERE = pathlib.Path(__file__).resolve().parent
EXPORTS = ('blocks.fa.gz', 'intervals.tsv.gz', 'occurrences.tsv.gz', 'edges.tsv.gz')
ARMS = (('default', 'preserved', (), 1, 1),
        ('previous_default', 'baseline', ('--no-endpoint-search',), 0, 0),
        ('endpoint_only', 'endpoint_baseline', ('--no-preserve-evidence',), 1, 0))


def payload(graph, names=None):
    result = {}
    if names is None:
        require(all((graph / name).is_file() for name in EXPORTS[:2]), 'missing canonical graph exports')
        names = [name for name in EXPORTS if (graph / name).is_file()]
    for name in names:
        digest = hashlib.sha256()
        with gzip.open(graph / name, 'rb') as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                digest.update(chunk)
        result[name] = digest.hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=pathlib.Path, default=ROOT / 'build-block-recall/block-graph')
    parser.add_argument('--experiment', type=pathlib.Path, required=True, action='append')
    parser.add_argument('--output', type=pathlib.Path, required=True)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=16)
    args = parser.parse_args()
    require(args.threads > 0 and args.timeout > 0 and args.memory_gib > 0, 'invalid resource limits')
    out, binary = args.output.resolve(), args.binary.resolve()
    require(not out.exists(), 'output already exists')
    experiments = [path.resolve() for path in args.experiment]
    require(len({path.name for path in experiments}) == len(experiments), 'duplicate experiment names')
    cases = []
    for experiment in experiments:
        require((experiment / 'complete.json').is_file() or
                (experiment / 'completion.json').is_file(), 'experiment is incomplete')
        spec = json.loads((experiment / 'protocol.json').read_text())
        require(spec.get('feature') == 'preserve_evidence', 'not an evidence experiment')
        old_command = spec['commands']['preserved']
        listing = pathlib.Path(old_command[old_command.index('-i') + 1])
        require(listing.is_absolute() and listing.is_file(), 'missing original input list')
        for path, digest in spec['input_sha256'].items():
            require(sha(pathlib.Path(path)) == digest, 'experiment input changed: ' + path)
        with (experiment / 'preserved/graph/contigs.tsv').open() as handle:
            contigs = list(csv.DictReader(handle, delimiter='\t'))
        require(contigs, 'empty graph')
        cases.append(dict(experiment=str(experiment), protocol_sha256=sha(experiment / 'protocol.json'),
                          input_list=str(listing), records=len(contigs),
                          bases=sum(int(row['length']) for row in contigs),
                          expected={old: payload(experiment / old / 'graph') for _, old, *_ in ARMS}))
    out.mkdir(parents=True)
    frozen = out / 'frozen'
    frozen.mkdir()
    before = sha(binary)
    shutil.copy2(binary, frozen / 'block-graph')
    require(before == sha(binary) == sha(frozen / 'block-graph'), 'binary changed during snapshot')
    binary = frozen / 'block-graph'
    sources = frozen / 'analysis'
    hashes = freeze_files(HERE.glob('*.py'), sources, HERE)
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
         binary_sha256=before, analysis_sha256=hashes, cases=cases, arms=ARMS,
         threads=args.threads, timeout=args.timeout, memory_gib=args.memory_gib,
         purpose='Default migration only: exact decoded-export equality; no new quality scoring'))
    results = {}
    for case in cases:
        experiment = pathlib.Path(case['experiment'])
        results[experiment.name] = {}
        for name, old, switches, endpoint, preserve in ARMS:
            require(sha(binary) == before, 'frozen binary changed')
            verify_files(sources, hashes, 'frozen analysis')
            require(sha(experiment / 'protocol.json') == case['protocol_sha256'], 'protocol changed')
            arm = out / experiment.name / name
            arm.mkdir(parents=True)
            command = [str(binary), '-i', case['input_list'], '-o', str(arm / 'graph'),
                       '-t', str(args.threads), *switches]
            print(json.dumps(dict(starting=experiment.name, arm=name)), flush=True)
            build = measured(command, arm / 'build', environment('native', binary, args.threads),
                             args.timeout, args.memory_gib)
            require(build['status'] == 'success', 'build failed')
            with (arm / 'graph/metrics.tsv').open() as handle:
                metrics = {row['metric']: float(row['value']) for row in csv.DictReader(handle, delimiter='\t')}
            expected = dict(endpoint_search=endpoint, preserve_evidence=preserve,
                            representative_consensus=1, context_rescue=0, postcommit_recheck=0,
                            rescue_posting_mode=0, verified=1, sketch_backend=1, sketch_bins=64,
                            batch_matching=2, rescue_anchor_scale=8, terminal_window=64,
                            terminal_identity=.8, min_span_tiles=0)
            for key, value in expected.items():
                require(metrics.get(key) == value, 'incorrect default: ' + key)
            actual = payload(arm / 'graph', case['expected'][old])
            require(actual == case['expected'][old], 'decoded output differs from frozen ' + old)
            audit = measured([sys.executable, '-B', str(sources / 'audit.py'), str(arm / 'graph'),
                              '--genomes', str(case['records'])], arm / 'reconstruction',
                             environment('external', binary, args.threads), args.timeout, args.memory_gib)
            require(audit['status'] == 'success', 'independent reconstruction failed')
            checked = json.loads((arm / 'reconstruction/stdout.log').read_text())
            require(checked['contigs'] == checked['input_units'] == case['records'] and
                    checked['bases'] == case['bases'] and checked['exact_reconstruction'],
                    'reconstruction did not cover every input record')
            results[experiment.name][name] = dict(matches=old, decoded_sha256=actual,
                exact_reconstruction=True, records=case['records'], bases=case['bases'], build=build)
            dump(out / 'results.json', results)
    require(sha(binary) == before, 'frozen binary changed')
    verify_files(sources, hashes, 'frozen analysis')
    dump(out / 'complete.json', dict(all_available_frozen_exports_equal=True, all_records_reconstructed=True,
         binary_sha256=before, experiments=len(cases), runs=len(cases) * len(ARMS),
         quality_reused_only_by_exact_output_equivalence=True))


if __name__ == '__main__':
    main()
