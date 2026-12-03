"""Binary-distance adapter to unmodified APPLES-2 placement kernels.

Workers receive only row indices and read a shared, read-only float64 memmap.
The complete ordered observation dictionary is formed locally for each query;
APPLES itself performs its normal filter, DP and placement selection. This is
not a replacement placement algorithm and does not use reference taxonomy.
"""
import argparse
import json
import logging
import multiprocessing as mp
from pathlib import Path
import sys
import time
from types import SimpleNamespace

import numpy as np

_distances = _backbone = _queries = _worker = None


def run_row(index):
    observations = dict(zip(_backbone, map(float, _distances[index])))
    result = _worker.runquery(_queries[index], None, observations)
    placement = result['placements']
    if (len(placement) != 1 or len(placement[0]['p']) != 1
            or placement[0]['p'][0][0] < 0 or placement[0]['n'] != [_queries[index]]):
        raise ValueError('APPLES failed to place query ' + _queries[index])
    return placement[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apples-source', type=Path, required=True)
    parser.add_argument('--distances', type=Path, required=True)
    parser.add_argument('--labels', type=Path, required=True)
    parser.add_argument('--tree', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, required=True)
    args = parser.parse_args()
    if args.threads < 1 or 'fork' not in mp.get_all_start_methods():
        parser.error('Positive thread count and POSIX fork are required')
    sys.path.insert(0, str(args.apples_source.resolve()))
    from apples.prepareTree import prepareTree
    from apples.PoolQueryWorker import PoolQueryWorker

    started = time.perf_counter()
    global _distances, _backbone, _queries, _worker
    labels = json.loads(args.labels.read_text())
    _backbone, _queries = labels['backbone'], labels['queries']
    if (len(set(_backbone + _queries)) != len(_backbone) + len(_queries)
            or len(_backbone) < 4):
        raise ValueError('Invalid/overlapping labels')
    _distances = np.load(args.distances, mmap_mode='r', allow_pickle=False)
    if _distances.shape != (len(_queries), len(_backbone)) or _distances.dtype != np.dtype('float64'):
        raise ValueError('Invalid distance table shape/type')
    # Validate in bounded chunks, not a second full-table allocation.
    for begin in range(0, len(_queries), 256):
        block = _distances[begin:begin + 256]
        if not np.isfinite(block).all() or (block < 0).any() or (block > 1).any():
            raise ValueError('Invalid BinDash distances')
    logging.basicConfig(level=logging.WARNING)
    options = SimpleNamespace(tree_fp=str(args.tree), reestimate_backbone=False,
                              method_name='FM', criterion_name='MLSE',
                              negative_branch=False, exclude_intplace=False,
                              minimum_alignment_overlap=.001,
                              base_observation_threshold=25, filt_threshold=.2)
    tree, names, encoded = prepareTree(options)
    if set(names) != set(_backbone):
        raise ValueError('Backbone tree and distance columns disagree')
    PoolQueryWorker.set_class_attributes(None, options, names)
    _worker = PoolQueryWorker
    prepared = time.perf_counter()
    with mp.get_context('fork').Pool(min(args.threads, max(1, len(_queries)))) as pool:
        placements = list(pool.imap(run_row, range(len(_queries)), chunksize=8))
    placed = time.perf_counter()
    document = {'tree': encoded, 'placements': placements, 'version': 3,
                'fields': ['edge_num', 'likelihood', 'like_weight_ratio', 'distal_length', 'pendant_length'],
                'metadata': {'invocation': sys.argv, 'adapter': 'read-only binary rows; unmodified APPLES kernels'}}
    args.output.write_text(json.dumps(document, separators=(',', ':'), allow_nan=False) + '\n')
    args.output.with_suffix('.timing.json').write_text(json.dumps({
        'input_and_prepare_seconds': prepared - started,
        'placement_seconds': placed - prepared,
        'jplace_write_seconds': time.perf_counter() - placed,
        'placements': len(placements)}, indent=2) + '\n')


if __name__ == '__main__':
    main()
