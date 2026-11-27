"""Assembly-order-only KSSD ablation; graph remains frozen BinDash64.

KSSD is k=20, half_subk=6, drlevel=3 (user requested; no density tuning).
Primary arms: MST-center/DFS and independent medoid-root nearest-neighbor walk.
Control: nearest-neighbor walk from the same MST center, separating traversal
from the starting assembly. Distance=1-J; empty distinct sketches have distance
1, self distance 0, with empties/zero-overlap/ties reported, never densified.
"""
import argparse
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
from order_ablation import SEEDS, FLAGS, FROZEN_SHA, mst_order, collect, save, analyze
from order_report import audit

ORDERS = ['kssd_mst', 'kssd_nn', 'kssd_nn_mstroot']


def validate(distances):
    n = len(distances)
    if not n or any(len(row) != n for row in distances):
        raise ValueError('nonempty square matrix required')
    for i in range(n):
        for j in range(n):
            value = distances[i][j]
            if not math.isfinite(value) or not 0 <= value <= 1 or abs(value-distances[j][i]) > 1e-12:
                raise ValueError('finite symmetric matrix in [0,1] required')
        if distances[i][i] != 0: raise ValueError('zero diagonal required')


def nearest_order(distances, root=None):
    validate(distances)
    n = len(distances)
    if root is None:
        root = min(range(n), key=lambda i: (math.fsum(distances[i]), i))
    if not isinstance(root, int) or not 0 <= root < n:
        raise ValueError('invalid root')
    order, remaining, ties, no_overlap = [root], set(range(n))-{root}, 0, 0
    while remaining:
        current = order[-1]
        next_node = min(remaining, key=lambda j: (distances[current][j], j))
        best = distances[current][next_node]
        ties += sum(distances[current][j] == best for j in remaining) > 1
        no_overlap += best == 1
        order.append(next_node); remaining.remove(next_node)
    return dict(order=order, root=root, nearest_choice_ties=ties,
                no_overlap_steps=no_overlap,
                path_distance=math.fsum(distances[i][j] for i, j in zip(order, order[1:])))


def make_order(distances, kind):
    validate(distances)
    n = len(distances)
    if kind not in ORDERS: raise ValueError('unknown ordering')
    if kind == 'kssd_nn':
        result = nearest_order(distances)
        result['root_rule'] = 'minimum sum 1-J distance (medoid); lowest original ID on ties'
    else:
        tree = mst_order(distances)
        if kind == 'kssd_mst': result = tree
        else:
            result = nearest_order(distances, tree['root'])
            result['mst'] = tree
        result['root_rule'] = 'unweighted MST center; lowest original ID on ties'
    pair_values = [distances[i][j] for i in range(n) for j in range(i+1, n)]
    result.update(kind=kind, distinct_pair_distances=len(set(pair_values)),
                  zero_overlap_pairs=sum(d == 1 for d in pair_values), pair_count=len(pair_values),
                  zero_overlap_fraction=sum(d == 1 for d in pair_values)/len(pair_values) if pair_values else 0,
                  path_distance=math.fsum(distances[i][j] for i, j in zip(result['order'], result['order'][1:])))
    return result


def compute_order(a):
    start = time.monotonic()
    proc = subprocess.run([a.distance_binary, a.input, str(a.threads)], capture_output=True, text=True, check=True)
    sketch = json.loads(proc.stdout)
    if (sketch['k'], sketch['half_subk'], sketch['drlevel']) != (20, 6, 3):
        raise ValueError('unexpected KSSD parameters')
    result = make_order(sketch['distances'], a.kind)
    result.update(sketch=sketch, input_sha256=sha(a.input), ordering_seconds=time.monotonic()-start)
    print(json.dumps(result), flush=True)


def summarize(rows, folder):
    result = analyze(rows)  # retains all original/random/BinDash controls as well
    comparisons = []
    for kind in ORDERS:
        for seed in SEEDS:
            one = next(r for r in rows if r['seed'] == seed and r['order'] == kind and r['batch'] == 1)
            many = next(r for r in rows if r['seed'] == seed and r['order'] == kind and r['batch'] == 32)
            original = next(r for r in rows if r['seed'] == seed and r['order'] == 'original' and r['batch'] == 32)
            randoms = [r for r in rows if r['seed'] == seed and r['order'].startswith('random') and r['batch'] == 32]
            ordering = json.loads((folder/f'{seed}_{kind}_ordering'/'stdout.log').read_text())
            comparisons.append(dict(seed=seed, order=kind, precision=many['precision'], recall=many['recall'],
                f1=many['f1'], recall_b1=one['recall'], recall_original=original['recall'],
                random_min=min(r['recall'] for r in randoms), random_max=max(r['recall'] for r in randoms),
                random_median=statistics.median(r['recall'] for r in randoms),
                beats_random_count=sum(many['recall'] > r['recall'] for r in randoms),
                sketch_min=min(ordering['sketch']['sketch_sizes']),
                sketch_median=statistics.median(ordering['sketch']['sketch_sizes']),
                sketch_max=max(ordering['sketch']['sketch_sizes']),
                empty_sketches=ordering['sketch']['empty_sketches'],
                distinct_pair_distances=ordering['distinct_pair_distances'],
                zero_overlap_fraction=ordering['zero_overlap_fraction'], root=ordering['root']))
    result['kssd_comparisons'] = comparisons
    result['warning'] += ' KSSD drlevel3 may be information-poor on these ~13 kb synthetic assemblies; '
    result['warning'] += 'this is neither an equal-memory Sketch comparison nor a complete-genome accuracy claim.'
    return result


def run_matrix(a):
    binary, helper = pathlib.Path(a.binary).resolve(), pathlib.Path(a.distance_binary).resolve()
    parent, out = pathlib.Path(a.parent_matrix).resolve(), pathlib.Path(a.output).resolve()
    here = pathlib.Path(__file__).resolve().parent
    if sha(binary) != FROZEN_SHA: raise ValueError('frozen graph binary required')
    parent_meta = json.loads((parent/'experiment.json').read_text())
    if any(sha(path) != fingerprint for path, fingerprint in parent_meta['fingerprints'].items()):
        raise ValueError('parent experiment fingerprint changed')
    rows = audit(parent)
    for row in rows: row['reused'] = True
    sources = [binary, helper, pathlib.Path(__file__).resolve(), here/'kssd_order_distances.cpp',
               here/'order_ablation.py', here/'order_report.py', here/'external_benchmark.py',
               here/'external_quality.py', here/'test_kssd_order.py',
               here.parent.parent/'RabbitSketch/src/Kssd.cpp', here.parent.parent/'RabbitSketch/src/Sketch.h',
               here.parent.parent/'RabbitSketch/src/shuffle.cpp']
    fingerprints = {str(p): sha(p) for p in sources}
    out.mkdir(parents=True, exist_ok=False)
    dump(out/'experiment.json', dict(arguments={k:v for k,v in vars(a).items() if k != 'function'},
         fingerprints=fingerprints, parent_summary_sha256=sha(parent/'full_summary.json'),
         parent_experiment_sha256=sha(parent/'experiment.json'), seeds=SEEDS, orders=ORDERS,
         kssd=dict(k=20, half_subk=6, drlevel=3, admission_probability=1/4096, shuffle_seed=348842630),
         matching_flags=FLAGS, design=__doc__,
         adoption='No defaults changed. Require P>=99.9% in all seeds and min R>=95%, or consistent '
                  'median recall and substantial representative/output improvements over original/random controls.',
         timing='Complete GNU ordering CLI + native graph; no cached-distance discount. '
                'Truth remapping excluded. Each order computed independently; all graph builds sequential, nice10.'))
    jobs = []
    for seed in SEEDS:
        original = next(r for r in rows if r['seed'] == seed and r['order'] == 'original' and r['batch'] == 1)
        provenance = json.loads((pathlib.Path(original['case'])/'provenance.json').read_text())
        dataset = pathlib.Path(provenance['dataset'])
        meta = json.loads((dataset/'dataset.json').read_text())
        if sha(dataset/'input.list') != meta['list_sha256'] or meta['genomes'] != meta['contigs']:
            raise ValueError('unaltered one-contig assembly fixture required')
        paths = [pathlib.Path(line) for line in (dataset/'input.list').read_text().splitlines() if line]
        truth = json.loads((dataset/'truth.json').read_text())
        if len(paths) != len(truth): raise ValueError('truth/assembly count mismatch')
        for kind in ORDERS:
            command = [sys.executable, '-B', str(pathlib.Path(__file__).resolve()), 'order',
                       '--distance-binary', str(helper), '--input', str(dataset/'input.list'),
                       '--kind', kind, '--threads', '128']
            folder = out/f'{seed}_{kind}_ordering'
            resources = measured(command, folder, dict(os.environ, OMP_WAIT_POLICY='PASSIVE'), 60, 4)
            if resources['status'] != 'success': raise RuntimeError(f'ordering failed: {folder}')
            dump(folder/'resources.json', resources)
            ordering = json.loads((folder/'stdout.log').read_text())
            ordering['rss_kib'] = int(resources['time']['Maximum resident set size (kbytes)'])
            ordering['process_seconds'] = resources['gnu_wall_seconds']
            indices = ordering['order']
            if sorted(indices) != list(range(len(paths))): raise ValueError('not a permutation')
            target = out/f'{seed}_{kind}_dataset'
            convert([paths[i] for i in indices], target, dict(source_dataset=str(dataset), order=indices,
                    source_truth_sha256=sha(dataset/'truth.json'), ordering=str(folder)))
            dump(target/'truth.json', [truth[i] for i in indices])
            for batch in [1, 32]: jobs.append((seed, kind, batch, target, ordering))
            print(json.dumps(dict(stage='order', seed=seed, order=kind, root=ordering['root'],
                sketch_sizes=ordering['sketch']['sketch_sizes'], empty=ordering['sketch']['empty_sketches'],
                zero_overlap_fraction=ordering['zero_overlap_fraction'])), flush=True)
    save(rows, out)
    random.Random(20261127).shuffle(jobs)
    dump(out/'schedule.json', [dict(seed=s, order=o, batch=b) for s,o,b,_,_ in jobs])
    for seed, kind, batch, dataset, ordering in jobs:
        if any(sha(path) != fingerprint for path, fingerprint in fingerprints.items()):
            raise RuntimeError('source or binary changed during experiment')
        case = out/f'{seed}_{kind}_b{batch}'
        command = [sys.executable, '-B', str(here/'external_benchmark.py'), 'run', '--tool', 'native',
                   '--binary', str(binary), '--dataset', str(dataset), '--output', str(case),
                   '--threads', '128', '--batch', str(batch), '--full-paths', *FLAGS]
        proc = subprocess.run(command, capture_output=True, text=True)
        if proc.returncode: raise RuntimeError(proc.stdout+proc.stderr)
        proc = subprocess.run([sys.executable, '-B', str(here/'external_quality.py'), '--tool', 'native',
                   '--graph', str(case/'graph'), '--dataset', str(dataset), '--output', str(case/'quality.json')],
                   capture_output=True, text=True)
        if proc.returncode: raise RuntimeError(proc.stdout+proc.stderr)
        row = collect(case, seed, kind, batch, ordering, False)
        row['ordering_process_seconds'] = ordering['process_seconds']
        row['build_plus_order_seconds'] = row['graph_seconds']+row['ordering_process_seconds']
        rows.append(row); save(rows, out)
        print(json.dumps(row), flush=True)
    expected = 112 + len(SEEDS)*len(ORDERS)*2
    if len(rows) != expected: raise ValueError('incomplete matrix')
    for row in rows:
        if not json.loads((pathlib.Path(row['case'])/'quality.json').read_text())['reconstructed']:
            raise ValueError('reconstruction failed')
    dump(out/'analysis.json', summarize(rows, out))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    q = sub.add_parser('order')
    q.add_argument('--input', required=True)
    q.add_argument('--distance-binary', required=True)
    q.add_argument('--kind', choices=ORDERS, required=True)
    q.add_argument('--threads', type=int, default=128)
    q.set_defaults(function=compute_order)
    q = sub.add_parser('run')
    q.add_argument('--binary', required=True)
    q.add_argument('--distance-binary', required=True)
    q.add_argument('--parent-matrix', required=True)
    q.add_argument('--output', required=True)
    q.set_defaults(function=run_matrix)
    a = p.parse_args()
    a.function(a)


if __name__ == '__main__':
    main()
