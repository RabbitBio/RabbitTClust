"""Sequential, reproducible paired Sketch ablations on ancestral-coordinate truth.

Independent random sequence seeds share the same structural-event template;
this is not a claim of broad biological accuracy. Full path reconstruction is
checked before homology scoring. Exact dedup and positional alignment are kept.
"""
import argparse
import csv
import json
import pathlib
import random
import subprocess
import sys

from external_benchmark import convert, dump, sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--binary', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--dataset', help='Use an existing truth fixture instead of generating seeds')
    p.add_argument('--seeds', default='7137,61,193')
    p.add_argument('--scale', type=int, default=5)
    p.add_argument('--stress', action='store_true', help='Generate 48 independently mutated samples per seed')
    p.add_argument('--orders', default='original', help='Comma-separated original,reverse,shuffle (seed 20261126)')
    p.add_argument('--batches', default='1,2,4,8,32')
    p.add_argument('--threads', type=int, default=128)
    p.add_argument('--tune', action='store_true', help='Also test smaller BinDash signatures and sparser KSSD')
    p.add_argument('--configs', help='Comma-separated configuration names; overrides default/tune selection')
    a = p.parse_args()
    binary, output = pathlib.Path(a.binary).resolve(), pathlib.Path(a.output).resolve()
    base = pathlib.Path(__file__).resolve().parent
    batches = list(map(int, a.batches.split(',')))
    if any(b < 1 for b in batches) or a.threads < 1 or not 1 <= a.scale <= 40:
        p.error('positive batches/threads; scale in 1..40')
    if a.dataset and a.stress:
        p.error('--stress cannot be combined with --dataset')
    orders = a.orders.split(',')
    if len(set(orders)) != len(orders) or any(v not in ['original', 'reverse', 'shuffle'] for v in orders):
        p.error('unique original/reverse/shuffle orders required')
    output.mkdir(parents=True, exist_ok=False)
    fingerprint = sha(binary)
    runner_hash = sha(base / 'external_benchmark.py')
    dump(output / 'experiment.json', dict(arguments=vars(a), binary_sha256=fingerprint,
                                         runner_sha256=runner_hash, driver_sha256=sha(__file__),
                                         stress_generator_sha256=sha(base / 'sketch_stress.py')))
    def run(args):
        result = subprocess.run([sys.executable, '-B', *map(str, args)], capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
    datasets = []
    if a.dataset:
        datasets.append(('existing', pathlib.Path(a.dataset).resolve()))
    else:
        for seed in map(int, a.seeds.split(',')):
            fixture = output / f'fixture_{seed}'
            if a.stress:
                run([base / 'sketch_stress.py', '--output', fixture, '--seed', seed])
            else:
                run([base / 'external_benchmark.py', 'synthetic', '--output', fixture,
                     '--scale', a.scale, '--seed', seed])
            datasets.append((str(seed), fixture / 'dataset'))
    ordered = []
    for label, dataset in datasets:
        for order in orders:
            if order == 'original':
                ordered.append((label, dataset))
                continue
            meta = json.loads((dataset / 'dataset.json').read_text())
            truth = json.loads((dataset / 'truth.json').read_text())
            paths = []
            for line in (dataset / 'input.list').read_text().splitlines():
                if not line.strip(): continue
                path = pathlib.Path(line)
                if not path.is_absolute() and not path.exists(): path = dataset / path
                paths.append(path.resolve())
            if meta['genomes'] != meta['contigs'] or len(truth) != len(paths):
                raise ValueError('order ablation requires one truth-mapped contig per assembly')
            indices = list(range(len(paths)))
            if order == 'reverse': indices.reverse()
            else: random.Random(20261126).shuffle(indices)
            target = output / f'{label}_{order}_dataset'
            convert([paths[i] for i in indices], target,
                    dict(order=indices, source_dataset=str(dataset), source_truth_sha256=sha(dataset / 'truth.json')))
            dump(target / 'truth.json', [truth[i] for i in indices])
            ordered.append((f'{label}_{order}', target))
    datasets = ordered
    configs = [('none', []), ('bindash4096', ['--sketch', 'bindash', '--sketch-bins', '4096']),
               ('kssd16', ['--sketch', 'kssd'])]
    if a.tune:
        configs += [('bindash64', ['--sketch', 'bindash', '--sketch-bins', '64']),
                    ('bindash256', ['--sketch', 'bindash', '--sketch-bins', '256']),
                    ('bindash1024', ['--sketch', 'bindash', '--sketch-bins', '1024']),
                    ('kssd256', ['--sketch', 'kssd', '--kssd-subk', '5', '--kssd-drlevel', '2']),
                    ('kssd4096', ['--sketch', 'kssd', '--kssd-subk', '6', '--kssd-drlevel', '3'])]
    if a.configs:
        known = dict(configs)
        known.update({f'bindash{bins}': ['--sketch', 'bindash', '--sketch-bins', str(bins)]
                      for bins in [64, 256, 1024, 4096]})
        known.update({f'batch{mode}': ['--sketch', 'bindash', '--sketch-bins', '64',
                                      '--batch-matching', mode] for mode in ['whole', 'local', 'verified']})
        known['batchverified256'] = known['batchverified'] + ['--max-edits', '256']
        known['rescue8'] = known['batchverified'] + ['--rescue-anchor-scale', '8']
        known['terminal64'] = known['batchverified'] + ['--terminal-window', '64']
        known['rescue8terminal64'] = known['rescue8'] + ['--terminal-window', '64']
        requested = a.configs.split(',')
        if len(set(requested)) != len(requested) or any(name not in known for name in requested):
            p.error('unique known configuration names required: ' + ','.join(known))
        configs = [(name, known[name]) for name in requested]
    rows = []
    for label, dataset in datasets:
        for batch in batches:
            for name, flags in configs:
                if sha(binary) != fingerprint or sha(base / 'external_benchmark.py') != runner_hash:
                    raise RuntimeError('binary or harness changed mid-experiment')
                case = output / f'{label}_{name}_b{batch}'
                run([base / 'external_benchmark.py', 'run', '--tool', 'native', '--binary', binary,
                     '--dataset', dataset, '--output', case, '--threads', a.threads,
                     '--batch', batch, '--full-paths', *flags])
                result = json.loads((case / 'result.json').read_text())
                if result['status'] != 'success':
                    raise RuntimeError(f'{case}: {result["status"]}')
                run([base / 'external_quality.py', '--tool', 'native', '--graph', case / 'graph',
                     '--dataset', dataset, '--output', case / 'quality.json'])
                quality = json.loads((case / 'quality.json').read_text())
                metrics = result['native_metrics']
                row = dict(dataset=label, config=name, batch=batch,
                           precision=quality['precision'], recall=quality['recall'], f1=quality['f1'],
                           correct=quality['correct_pairs'], wrong=quality['wrong_pairs'],
                           x_recall=quality['family']['X']['recall'],
                           seconds=result['gnu_wall_seconds'],
                           rss_kib=int(result['time']['Maximum resident set size (kbytes)']),
                           selected=metrics['sketch_selected_candidates'],
                           rejected_hits=metrics['sketch_rejected_anchor_hits'],
                           empty_features=metrics['sketch_empty_features'],
                           empty_candidates=metrics['sketch_empty_candidates'])
                rows.append(row)
                dump(output / 'summary.json', rows)
                with (output / 'summary.tsv').open('w') as f:
                    writer = csv.DictWriter(f, fieldnames=list(row), delimiter='\t')
                    writer.writeheader(); writer.writerows(rows)
                print(json.dumps(row), flush=True)


if __name__ == '__main__':
    main()
