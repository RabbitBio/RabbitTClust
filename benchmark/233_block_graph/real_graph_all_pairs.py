"""Supplement the predeclared sample with exhaustive real-record pair agreement.

The coordinate decoder and set operations are shared with real_graph_compare.
Only one record pair's relations are live at a time. This is an offline graph
analysis, not a graph build, simulation, or truth-based precision/recall test.
"""
import argparse
import gzip
import itertools
import json
import pathlib
import shutil
import statistics
import time

import real_graph_compare as adapter
from external_benchmark import dump, sha


FIELDS = ('candidate_pairs', 'pangraph_pairs', 'common_pairs', 'candidate_only', 'pangraph_only')


def fractions(counts):
    a, b, shared = (counts[k] for k in FIELDS[:3])
    return dict(candidate_supported_fraction=shared/a if a else None,
                pangraph_covered_fraction=shared/b if b else None,
                jaccard=shared/(a+b-shared) if a+b-shared else None,
                dice=2*shared/(a+b) if a+b else None)


def load(directory, source_sha=None):
    meta = json.loads((directory/'structure.json').read_text())
    if source_sha is not None:
        adapter.require(meta['source_mapping_sha256'] == source_sha, 'different source datasets')
    with gzip.open(directory/'coordinates.json.gz', 'rt') as f:
        mapping = json.load(f)
    return meta, mapping


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=pathlib.Path, required=True)
    parser.add_argument('--candidates', type=pathlib.Path, nargs='+', required=True)
    parser.add_argument('--output', type=pathlib.Path, required=True)
    a = parser.parse_args()
    adapter.require(not a.output.exists(), 'refuse to overwrite all-pair comparison')
    started = time.monotonic()
    meta, reference = load(a.reference)
    names = sorted(reference)
    candidates = {}
    for directory in a.candidates:
        _, candidate = load(directory, meta['source_mapping_sha256'])
        adapter.require(set(candidate) == set(reference), 'different input sequence names')
        adapter.require(directory.name not in candidates, 'duplicate candidate name')
        candidates[directory.name] = candidate
    pairs = list(itertools.combinations(names, 2))
    a.output.mkdir(parents=True)
    sources = a.output/'analysis_source'
    sources.mkdir()
    for source in (pathlib.Path(__file__), pathlib.Path(adapter.__file__)):
        shutil.copy2(source, sources/source.name)
    dump(a.output/'pairs.json', pairs)
    records = {name: [] for name in candidates}
    for ordinal, (first, second) in enumerate(pairs, 1):
        right = adapter.relation_segments(reference[first], reference[second])
        nr = sum(hi-lo for lo, hi, _, _ in right)
        for name, mapping in candidates.items():
            left = adapter.relation_segments(mapping[first], mapping[second])
            nl = sum(hi-lo for lo, hi, _, _ in left)
            common = adapter.intersection(left, right)
            adapter.require(common <= min(nl, nr), 'intersection exceeds either set')
            records[name].append(dict(first=first, second=second, candidate_pairs=nl,
                pangraph_pairs=nr, common_pairs=common, candidate_only=nl-common, pangraph_only=nr-common))
        if ordinal % 100 == 0 or ordinal == len(pairs):
            print(f'all-pair coordinate analysis: {ordinal}/{len(pairs)} pairs, '
                  f'{time.monotonic()-started:.1f}s', flush=True)
    summary = {}
    for name, values in records.items():
        totals = {field: sum(v[field] for v in values) for field in FIELDS}
        totals.update(fractions(totals))
        distributions = {}
        for field in fractions(totals):
            ratios = [fractions(v)[field] for v in values]
            finite = [x for x in ratios if x is not None]
            distributions[field] = dict(min=min(finite), median=statistics.median(finite),
                                        max=max(finite), defined_pairs=len(finite)) if finite else None
        dump(a.output/(name+'.json'), dict(totals=totals, pair_distributions=distributions, per_pair=values))
        summary[name] = totals
        print(name, json.dumps(totals), flush=True)
    dump(a.output/'summary.json', dict(comparisons=summary, records=len(names), record_pairs=len(pairs),
        exhaustive=True, source_mapping_sha256=meta['source_mapping_sha256'],
        interpretation='All distinct real-record pairs; cross-tool coordinate agreement, NOT precision/recall or orthology truth.',
        insertions='Consensus insertion bases are reconstructed but not implicitly aligned between members.',
        repeat_policy='All encoded cross-record copy correspondences retained.',
        pairs_sha256=sha(a.output/'pairs.json'), adapter_sha256=sha(adapter.__file__),
        driver_sha256=sha(__file__), analysis_seconds=time.monotonic()-started))


if __name__ == '__main__':
    main()
