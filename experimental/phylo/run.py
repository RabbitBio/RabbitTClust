"""Optional FASTA-to-tree experiment; does not change RabbitTClust defaults.

Each row of --samples is one assembly (all its FASTA records form one Sketch).
Required TSV columns: taxon, path. Labels must be unique Newick-safe tokens.
Relative FASTA paths resolve against the TSV's directory.

Build this adapter with build_native.py. Dependencies: numpy, dendropy, pybind11
(build only); external CCPhylo and APPLES-2. --apples-pythonpath can provide an
isolated APPLES dependency directory without changing the host environment.
RabbitTree defaults to component-balanced backbone selection (C), followed by
DNJ and distance placement. Use --selection farthest for farthest-first selection
(D), or --mode full-dnj for all-sample DNJ. The legacy --mode balanced is still
accepted; an explicit --selection overrides the default in either backbone
mode. RabbitTClust clustering defaults are unchanged.
"""
import argparse
import csv
import gc
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

import dendropy
import numpy as np

from assemble import assemble, checked_names, check_backbone_preserved
from selection import select_backbone, random_backbone, proportional_backbone, proportional_quotas

HERE = Path(__file__).resolve().parent
sys.path.insert(0, os.environ.get('RABBIT_PHYLO_NATIVE_DIR', str(HERE / '_build')))
from _native import Store


def read_samples(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    labels, paths = [], []
    for row in rows:
        label = row['taxon']
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', label):
            raise ValueError('Unsafe/empty taxon label: ' + label)
        fasta = Path(row['path']).expanduser()
        if not fasta.is_absolute():
            fasta = path.parent / fasta
        paths.append(str(fasta.resolve(strict=True)))
        labels.append(label)
    if len(labels) < 4 or len(set(labels)) != len(labels):
        raise ValueError('At least four uniquely named input samples required')
    return paths, labels


def put(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--samples', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True, help='New output directory; existing directories are refused')
    parser.add_argument('--mode', choices=['backbone', 'full-dnj', 'balanced'], default='backbone',
                        help='backbone: selection + placement (default); full-dnj: all samples; '
                             'balanced: legacy backbone mode with a balanced default selector')
    parser.add_argument('--dnj', type=Path, required=True)
    parser.add_argument('--apples-source', type=Path)
    parser.add_argument('--apples-pythonpath', type=Path)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--bins', type=int, default=16384)
    parser.add_argument('--k', type=int, default=19)
    parser.add_argument('--hash-seed', type=int, default=42)
    parser.add_argument('--backbone-size', type=int, default=2000)
    parser.add_argument('--selection-seed', type=int, default=20261202)
    parser.add_argument('--selection', choices=['balanced', 'random', 'proportional', 'farthest'],
                        default=None, help='Backbone selector: balanced (C) by default; '
                             'farthest (D) remains optional. Ignored by full-dnj.')
    parser.add_argument('--cluster-threshold', type=float, default=.05)
    parser.add_argument('--grouping', choices=['components', 'mst'], default='components',
                        help='Exact fixed-threshold components; mst retains the prior diagnostic grouping path')
    parser.add_argument('--profile-grouping', action='store_true',
                        help='Detailed per-candidate timing (adds overhead; not for end-to-end benchmarks)')
    parser.add_argument('--query-batch', type=int, default=256, help='Memory/I/O batch only; does not change placement observations')
    parser.add_argument('--audit', action='store_true', help='Extra post-timing induced-backbone/packed-data audit artifacts')
    return parser


def resolve_selection(args):
    """Use C unless a selector is explicit, including legacy backbone commands."""
    if args.selection is not None:
        return args.selection
    return 'balanced'


def main():
    parser = build_parser()
    args = parser.parse_args()
    args.selection = resolve_selection(args)
    backbone_mode = args.mode != 'full-dnj'
    if (args.threads < 1 or args.query_batch < 1 or not 0 <= args.cluster_threshold <= 1
            or args.bins < 64 or args.bins % 64 or not 1 <= args.k <= 32):
        parser.error('Invalid threads, batch, threshold, bins, or k')
    if backbone_mode and args.apples_source is None:
        parser.error('--apples-source is required for backbone selection + placement; '
                     'use --mode full-dnj for all-sample DNJ')
    if backbone_mode and args.selection == 'farthest' and not all(
            hasattr(Store, method) for method in ['farthest_first', 'cached_matrix']):
        parser.error('Native adapter is outdated: rebuild with python experimental/phylo/build_native.py '
                     '(or update the build selected by RABBIT_PHYLO_NATIVE_DIR)')
    started = time.perf_counter()
    paths, labels = read_samples(args.samples.resolve())
    if backbone_mode and not 4 <= args.backbone_size <= len(labels):
        parser.error('Backbone size must be between 4 and input size')
    args.output.mkdir(parents=True, exist_ok=False)
    output = args.output.resolve()
    sys.setrecursionlimit(max(10000, 4 * len(labels)))
    phases = {'input_validation': time.perf_counter() - started}
    report = {'state': 'running', 'experimental': True, 'arguments': {k: str(v) if isinstance(v, Path) else v
              for k, v in vars(args).items()}, 'n': len(labels), 'phases_seconds': phases,
              'unit': 'one FASTA assembly (all contigs) per leaf',
              'distance_semantics': '16-bit BinDash, collision-corrected Jaccard -> Mash distance; zero Jaccard maps to 1'}
    put(output / 'summary.json', report)

    def phase(name, function):
        begin = time.perf_counter()
        answer = function()
        phases[name] = time.perf_counter() - begin
        print(name, f'{phases[name]:.6f}', flush=True)
        return answer

    store = Store(args.bins, args.k, args.hash_seed)
    indexed = backbone_mode and args.selection in ('balanced', 'proportional')
    phase('sketch_and_index', lambda: store.build(paths, labels, args.threads, indexed))
    report['native_sketch_seconds'] = store.sketch_seconds
    report['native_index_compaction_seconds'] = store.index_seconds
    report['sketch_time_note'] = ('Sketch timer includes construction-time posting emission' if indexed
                                 else 'No index or grouping needed by this selector')
    report['selection_method'] = args.selection if backbone_mode else 'all-samples'
    report['index_built'] = indexed
    distance_cache = None
    selection_order = None
    audit_packed_seconds = 0.0
    if args.audit:
        begin = time.perf_counter()
        store.save_packed(str(output / 'audit.packed'))
        audit_packed_seconds = time.perf_counter() - begin
    if indexed:
        components = np.array(phase('indexed_grouping', lambda: store.components(
            args.cluster_threshold, args.threads, args.grouping, args.profile_grouping)))
        (output / 'grouping.log').write_text(store.grouping_log)
        np.save(output / 'components.npy', components, allow_pickle=False)
        selector = select_backbone if args.selection == 'balanced' else proportional_backbone
        backbone = phase('selection', lambda: selector(components, args.backbone_size, args.selection_seed))
        if args.selection == 'proportional':
            put(output / 'quotas.json', proportional_quotas(components, args.backbone_size))
            report['quota_rule'] = 'Hamilton integer largest remainders; ties by canonical component ID; no minimum quota'
        report['distance_components'] = int(len(set(components.tolist())))
        phase('index_release', lambda: store.release_index(args.threads))
    elif backbone_mode and args.selection == 'random':
        backbone = phase('selection', lambda: random_backbone(len(labels), args.backbone_size, args.selection_seed))
    elif backbone_mode and args.selection == 'farthest':
        def farthest():
            nonlocal distance_cache, selection_order
            distance_cache = np.lib.format.open_memmap(output / 'selection_distances.npy', mode='w+',
                dtype='float64', shape=(args.backbone_size, len(labels)))
            priority = np.random.default_rng(args.selection_seed).permutation(len(labels)).tolist()
            selection_order = store.farthest_first(args.backbone_size, priority, distance_cache, args.threads)
            distance_cache.flush()
            return np.sort(np.array(selection_order, dtype=np.int64))
        backbone = phase('selection', farthest)
        np.save(output / 'selection_order.npy', selection_order, allow_pickle=False)
        report['farthest_rule'] = 'maximize min distance to selected centers; initial center and exact ties use one seeded permutation'
        report['selection_cache_bytes'] = int(distance_cache.nbytes)
        report['selection_distance_pairs'] = store.pair_evaluations
    else:
        backbone = np.arange(len(labels))
    queries = np.setdiff1d(np.arange(len(labels)), backbone)
    backbone_ids, query_ids = backbone.tolist(), queries.tolist()
    selected = {'backbone': [labels[i] for i in backbone_ids], 'queries': [labels[i] for i in query_ids]}
    put(output / 'labels.json', selected)
    np.save(output / 'backbone_indices.npy', backbone, allow_pickle=False)
    matrix = output / 'distances.phy'
    if distance_cache is None:
        phase('backbone_distances_and_phylip', lambda: store.matrix(str(matrix), backbone_ids, args.threads))
    else:
        phase('backbone_distances_and_phylip', lambda: store.cached_matrix(str(matrix), backbone_ids,
                                                                         selection_order, distance_cache))
        cache_rank = np.empty(len(labels), dtype=np.int64)
        cache_rank[selection_order] = np.arange(len(selection_order))
        cache_rows = cache_rank[backbone]
    if query_ids:
        def query_distances():
            values = np.lib.format.open_memmap(output / 'queries.npy', mode='w+', dtype='float64',
                                              shape=(len(query_ids), len(backbone_ids)))
            for begin in range(0, len(query_ids), args.query_batch):
                batch_ids = query_ids[begin:begin + args.query_batch]
                values[begin:begin + args.query_batch] = (
                    store.rectangle(batch_ids, backbone_ids, args.threads) if distance_cache is None
                    else distance_cache[np.ix_(cache_rows, batch_ids)].T)
            values.flush()
            del values
        phase('query_distances_and_binary', query_distances)
    report['explicit_tree_distance_pairs'] = store.pair_evaluations
    report['pair_count_note'] = ('Actual native distance evaluations, including farthest selection if used; '
        'cached distances are not counted twice. Excludes index/grouping work; see grouping.log when indexed.')
    report['distance_cache_reused'] = distance_cache is not None
    if distance_cache is not None:
        del distance_cache
    del store
    gc.collect()  # free packed/index memory before the fresh APPLES process forks
    tree_path = output / ('backbone.nwk' if query_ids else 'tree.nwk')
    command = [str(args.dnj.resolve()), 'tree', '-m', 'dnj', '-t', str(args.threads),
               '-i', str(matrix), '-o', str(tree_path)]
    def dnj():
        with (output / 'dnj.log').open('w') as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    phase('dnj', dnj)
    if query_ids:
        env = os.environ.copy()
        if args.apples_pythonpath:
            env['PYTHONPATH'] = str(args.apples_pythonpath.resolve()) + os.pathsep + env.get('PYTHONPATH', '')
        command = [sys.executable, str(HERE / 'place.py'), '--apples-source', str(args.apples_source.resolve()),
                   '--tree', str(tree_path), '--distances', str(output / 'queries.npy'),
                   '--labels', str(output / 'labels.json'), '--output', str(output / 'placements.jplace'),
                   '--threads', str(args.threads)]
        def place():
            with (output / 'apples.log').open('w') as stream:
                subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
        phase('placement_process', place)
        def finish():
            document = json.loads((output / 'placements.jplace').read_text())
            tree, stats = assemble(document, selected['backbone'], selected['queries'], audit=False)
            tree.write(path=str(output / 'tree.nwk'), schema='newick', unquoted_underscores=True)
            return stats
        report['assembly'] = phase('assembly_and_output', finish)
    def validate():
        tree = dendropy.Tree.get(path=str(output / 'tree.nwk'), schema='newick', rooting='force-unrooted',
                                 preserve_underscores=True)
        checked_names(tree, labels)
        return tree
    tree = phase('final_leaf_validation', validate)
    report['pipeline_seconds'] = time.perf_counter() - started - audit_packed_seconds
    report['validated_leaves'] = len(labels)
    report['state'] = 'complete'
    report['audit_seconds'] = audit_packed_seconds
    if args.audit and query_ids:
        begin = time.perf_counter()
        reference = dendropy.Tree.get(path=str(output / 'backbone.nwk'), schema='newick',
                                      rooting='force-unrooted', preserve_underscores=True)
        report['audit'] = check_backbone_preserved(tree, reference, selected['backbone'])
        report['audit_seconds'] += time.perf_counter() - begin
    put(output / 'summary.json', report)
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
