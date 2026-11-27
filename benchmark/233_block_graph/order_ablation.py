"""Frozen matching, assembly-order-only ablation on existing coordinate truth.

MST is an exact complete-graph Kruskal tree of 64-bin genome BinDash distances.
Root: unweighted tree center, smallest original assembly ID on a tie. DFS
children: ascending (edge distance, original ID). No truth enters ordering.
Five predeclared random permutations, each paired at batch=1 and 32. This
small-fixture O(N^2) control is NOT a scalable inverted-index MST benchmark.
"""
import argparse
import csv
import json
import math
import os
import pathlib
import random
import statistics
import subprocess
import sys
import time

from external_benchmark import convert, dump, measured, sha

SEEDS = [9173, 61, 193, 2031, 8129, 701, 9001, 4021]
RANDOM_SEEDS = [11, 29, 47, 83, 131]
FROZEN_SHA = '0a8a2df37fcdc7b75ed0e5001482d1eb6e206114d05e3ca5a586cf267eb0d2ca'
FLAGS = ['--sketch', 'bindash', '--sketch-k', '20', '--sketch-bins', '64',
         '--sketch-candidates', '16', '--sketch-postings', '256',
         '--batch-matching', 'verified', '--max-edits', '128',
         '--rescue-anchor-scale', '8', '--terminal-window', '64', '--terminal-identity', '.8']


def mst_order(distances):
    n = len(distances)
    if not n or any(len(row) != n for row in distances):
        raise ValueError('nonempty square distance matrix required')
    for i in range(n):
        for j in range(n):
            d = distances[i][j]
            if not math.isfinite(d) or not 0 <= d <= 1 or abs(d-distances[j][i]) > 1e-12:
                raise ValueError('finite symmetric distances in [0,1] required')
        if distances[i][i] != 0:
            raise ValueError('zero diagonal required')
    parents = list(range(n))
    def find(x):
        while parents[x] != x:
            parents[x] = parents[parents[x]]
            x = parents[x]
        return x
    edges, adjacency = [], [[] for _ in range(n)]
    for weight, i, j in sorted((distances[i][j], i, j) for i in range(n) for j in range(i+1, n)):
        a, b = find(i), find(j)
        if a == b:
            continue
        parents[b] = a
        edges.append([i, j, weight])
        adjacency[i].append((weight, j))
        adjacency[j].append((weight, i))
        if len(edges) == n-1:
            break
    # Standard (hop eccentricity) tree center, not a phylogenetic root or medoid.
    eccentricities = []
    for root in range(n):
        stack, maximum = [(root, -1, 0)], 0
        while stack:
            node, parent, depth = stack.pop()
            maximum = max(maximum, depth)
            stack += [(child, node, depth+1) for _, child in adjacency[node] if child != parent]
        eccentricities.append(maximum)
    root = min(range(n), key=lambda i: (eccentricities[i], i))
    order, stack = [], [(root, -1)]
    while stack:
        node, parent = stack.pop()
        order.append(node)
        stack += [(child, node) for _, child in sorted(adjacency[node], reverse=True) if child != parent]
    assert sorted(order) == list(range(n)) and len(edges) == n-1
    return dict(order=order, root=root, edges=edges, eccentricities=eccentricities,
                tree_weight=sum(e[2] for e in edges),
                dfs_neighbor_distance=sum(distances[a][b] for a, b in zip(order, order[1:])),
                distinct_pair_distances=len({distances[i][j] for i in range(n) for j in range(i+1, n)}))


def compute_order(a):
    start = time.monotonic()
    paths = [line for line in pathlib.Path(a.input).read_text().splitlines() if line and not line.startswith('#')]
    if a.kind == 'mst':
        proc = subprocess.run([a.distance_binary, a.input, str(a.threads)],
                              capture_output=True, text=True, check=True)
        sketch = json.loads(proc.stdout)
        result = mst_order(sketch['distances'])
        result['sketch'] = sketch
    else:
        order = list(range(len(paths)))
        random.Random(a.random_seed).shuffle(order)
        result = dict(order=order, random_seed=a.random_seed)
    result.update(kind=a.kind, input_sha256=sha(a.input),
                  ordering_seconds=time.monotonic()-start)
    print(json.dumps(result))


def baseline(root, seed):
    return root / ('terminal_matrix' if seed in SEEDS[:5] else 'terminal_holdout')


def collect(case, seed, order, batch, ordering, reused):
    result = json.loads((case / 'result.json').read_text())
    quality = json.loads((case / 'quality.json').read_text())
    provenance = json.loads((case / 'provenance.json').read_text())
    if result['status'] != 'success' or provenance['binary_sha256'] != FROZEN_SHA:
        raise ValueError(f'invalid frozen result: {case}')
    metrics = result['native_metrics']
    for key, value in dict(sketch_backend=1, sketch_k=20, sketch_bins=64, sketch_candidates=16,
                           sketch_max_postings=256, batch_matching=2, max_edits=128,
                           rescue_anchor_scale=8, terminal_window=64, terminal_identity=.8,
                           batch_size=batch, verified=1, threads=128).items():
        if metrics[key] != value:
            raise ValueError(f'{case}: unexpected {key}={metrics[key]}')
    graph = case / 'graph'
    row = dict(seed=seed, order=order, batch=batch, reused=reused, case=str(case),
               precision=quality['precision'], recall=quality['recall'], f1=quality['f1'],
               wrong=quality['wrong_pairs'], correct=quality['correct_pairs'],
               representatives=int(metrics['representatives']), blocks=int(metrics['blocks']),
               graph_output_bytes=result['graph_output_bytes'],
               compressed_payload_bytes=sum(p.stat().st_size for p in graph.glob('*.gz')),
               terminal_checked=int(metrics['terminal_checked']),
               terminal_trimmed=int(metrics['terminal_trimmed']),
               terminal_rejected=int(metrics['terminal_rejected']),
               terminal_removed_query_bases=int(metrics['terminal_removed_query_bases']),
               graph_seconds=result['gnu_wall_seconds'],
               graph_rss_kib=int(result['time']['Maximum resident set size (kbytes)']),
               ordering_seconds=ordering.get('ordering_seconds', 0),
               ordering_rss_kib=ordering.get('rss_kib', 0))
    row['build_plus_order_seconds'] = row['graph_seconds'] + row['ordering_seconds']
    # Separate non-overlapping processes; report the larger stage peak, not a sum.
    row['stage_peak_rss_kib'] = max(row['graph_rss_kib'], row['ordering_rss_kib'])
    return row


def save(rows, out):
    by_key = {(r['seed'], r['order'], r['batch']): r for r in rows}
    for r in rows:
        one, many = by_key.get((r['seed'], r['order'], 1)), by_key.get((r['seed'], r['order'], 32))
        r['recall_b1_minus_b32_pp'] = 100*(one['recall']-many['recall']) if one and many else None
    dump(out / 'summary.json', rows)
    with (out / 'summary.tsv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(rows)


def analyze(rows):
    aggregates = []
    for order in dict.fromkeys(r['order'] for r in rows):
        for batch in [1, 32]:
            subset = [r for r in rows if r['order'] == order and r['batch'] == batch]
            if len(subset) != len(SEEDS):
                continue
            entry = dict(order=order, batch=batch)
            for key in ['precision', 'recall', 'f1', 'representatives', 'blocks',
                        'compressed_payload_bytes', 'build_plus_order_seconds', 'stage_peak_rss_kib']:
                values = [r[key] for r in subset]
                entry[key] = dict(min=min(values), median=statistics.median(values), max=max(values))
            entry['both_quality_pass'] = sum(r['precision'] >= .999 and r['recall'] >= .95 for r in subset)
            entry['precision_pass'] = sum(r['precision'] >= .999 for r in subset)
            entry['absolute_batch_gap_max_pp'] = max(abs(r['recall_b1_minus_b32_pp']) for r in subset)
            aggregates.append(entry)
    comparisons = []
    for seed in SEEDS:
        mst = next(r for r in rows if r['seed'] == seed and r['order'] == 'mst' and r['batch'] == 32)
        original = next(r for r in rows if r['seed'] == seed and r['order'] == 'original' and r['batch'] == 32)
        randoms = [r for r in rows if r['seed'] == seed and r['order'].startswith('random') and r['batch'] == 32]
        item = dict(seed=seed, mst_precision=mst['precision'], mst_recall=mst['recall'],
                    original_recall=original['recall'],
                    random_recall_min=min(r['recall'] for r in randoms),
                    random_recall_median=statistics.median(r['recall'] for r in randoms),
                    random_recall_max=max(r['recall'] for r in randoms),
                    mst_beats_random_count=sum(mst['recall'] > r['recall'] for r in randoms))
        for key in ['representatives', 'blocks', 'compressed_payload_bytes']:
            item[key+'_mst'] = mst[key]
            item[key+'_random_median'] = statistics.median(r[key] for r in randoms)
        comparisons.append(item)
    return dict(aggregates=aggregates, per_seed_mst_vs_random=comparisons,
                warning='Five random orders are descriptive controls, not evidence of statistical significance. '
                        'Eight seeds share one structural simulation template; truth is not copy-resolved orthology.')


def run_matrix(a):
    binary, helper = pathlib.Path(a.binary).resolve(), pathlib.Path(a.distance_binary).resolve()
    root, out = pathlib.Path(a.baseline_root).resolve(), pathlib.Path(a.output).resolve()
    here = pathlib.Path(__file__).resolve().parent
    if sha(binary) != FROZEN_SHA:
        raise ValueError('use the frozen terminal-v1 binary; do not change graph logic')
    sources = [binary, helper, pathlib.Path(__file__).resolve(), here/'external_benchmark.py',
               here/'external_quality.py', here/'order_distances.cpp']
    hashes = {str(p): sha(p) for p in sources}
    out.mkdir(parents=True, exist_ok=False)
    dump(out/'experiment.json', dict(arguments={k: v for k, v in vars(a).items() if k != 'function'}, fingerprints=hashes, seeds=SEEDS,
         random_seeds=RANDOM_SEEDS, matching_flags=FLAGS,
         order_definition=__doc__, adoption='All P>=99.9%, and minimum R>=95%, OR consistent median '
         'recall and substantial representative/output benefits; five-order control cannot establish significance.',
         timing='Order process includes input-list reading, genome sketching, distance, MST and DFS. '
         'Truth remapping and evaluator dataset conversion are excluded. Native graph time includes export. '
         'Original results are reused; subsecond shared-machine timings are descriptive only.'))
    rows, jobs = [], []
    for seed in SEEDS:
        base = baseline(root, seed)
        dataset = base / f'fixture_{seed}' / 'dataset'
        paths = [pathlib.Path(p) for p in (dataset/'input.list').read_text().splitlines() if p]
        truth = json.loads((dataset/'truth.json').read_text())
        meta = json.loads((dataset/'dataset.json').read_text())
        if len(paths) != len(truth) or meta['genomes'] != meta['contigs']:
            raise ValueError('requires one truth-mapped contig per assembly')
        for batch in [1, 32]:
            case = base/f'{seed}_rescue8terminal64_b{batch}'
            rows.append(collect(case, seed, 'original', batch, {}, True))
        for order in ['mst'] + [f'random{s}' for s in RANDOM_SEEDS]:
            command = [sys.executable, '-B', str(pathlib.Path(__file__).resolve()), 'order',
                       '--input', str(dataset/'input.list'), '--kind', 'mst' if order == 'mst' else 'random',
                       '--distance-binary', str(helper), '--threads', '128']
            if order != 'mst': command += ['--random-seed', order[6:]]
            folder = out/f'{seed}_{order}_ordering'
            measured_result = measured(command, folder, dict(os.environ, OMP_WAIT_POLICY='PASSIVE'), 60, 4)
            if measured_result['status'] != 'success':
                raise RuntimeError(f'ordering failed: {folder}')
            dump(folder/'resources.json', measured_result)
            ordering = json.loads((folder/'stdout.log').read_text())
            ordering['rss_kib'] = int(measured_result['time']['Maximum resident set size (kbytes)'])
            indices = ordering['order']
            assert sorted(indices) == list(range(len(paths)))
            target = out/f'{seed}_{order}_dataset'
            convert([paths[i] for i in indices], target, dict(source_dataset=str(dataset), order=indices,
                    source_truth_sha256=sha(dataset/'truth.json'), ordering=str(folder)))
            dump(target/'truth.json', [truth[i] for i in indices])
            for batch in [1, 32]: jobs.append((seed, order, batch, target, ordering))
    save(rows, out)
    # Avoid grouping all MST or all batch=1 runs in one machine-load window.
    random.Random(20261126).shuffle(jobs)
    dump(out/'schedule.json', [dict(seed=s, order=o, batch=b) for s, o, b, _, _ in jobs])
    for seed, order, batch, dataset, ordering in jobs:
        if any(sha(path) != fingerprint for path, fingerprint in hashes.items()):
            raise RuntimeError('binary, helper, or harness changed during experiment')
        case = out/f'{seed}_{order}_b{batch}'
        command = [sys.executable, '-B', str(here/'external_benchmark.py'), 'run', '--tool', 'native',
                   '--binary', str(binary), '--dataset', str(dataset), '--output', str(case),
                   '--threads', '128', '--batch', str(batch), '--full-paths', *FLAGS]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode: raise RuntimeError(result.stdout+result.stderr)
        result = subprocess.run([sys.executable, '-B', str(here/'external_quality.py'), '--tool', 'native',
                   '--graph', str(case/'graph'), '--dataset', str(dataset), '--output', str(case/'quality.json')],
                   capture_output=True, text=True)
        if result.returncode: raise RuntimeError(result.stdout+result.stderr)
        row = collect(case, seed, order, batch, ordering, False)
        rows.append(row); save(rows, out)
        print(json.dumps(row), flush=True)
    dump(out/'analysis.json', analyze(rows))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest='command', required=True)
    q = subs.add_parser('order')
    q.add_argument('--input', required=True)
    q.add_argument('--kind', choices=['mst', 'random'], required=True)
    q.add_argument('--random-seed', type=int, default=11)
    q.add_argument('--distance-binary', required=True)
    q.add_argument('--threads', type=int, default=128)
    q.set_defaults(function=compute_order)
    q = subs.add_parser('run')
    q.add_argument('--binary', required=True)
    q.add_argument('--distance-binary', required=True)
    q.add_argument('--baseline-root', required=True)
    q.add_argument('--output', required=True)
    q.set_defaults(function=run_matrix)
    a = p.parse_args()
    a.function(a)


if __name__ == '__main__':
    main()
