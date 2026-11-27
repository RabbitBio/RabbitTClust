"""Independent all-position proof of a lossless block-column relabeling.

Stronger than sampling sequence pairs: verify the column bijection and that
every original mapped position retains its old column. No biological truth.
"""
import argparse
import collections
import csv
import gzip
import json
import pathlib
import time
from external_benchmark import dump, fasta, rc, sha
from real_graph_compare import expected_records, native, require, rows


def normalized(mapping):
    result = {}
    for block, runs in mapping.items():
        merged = []
        for lo, hi, sign, offset in sorted(runs, key=lambda r: (r[2], r[3], r[0], r[1])):
            if merged and merged[-1][2:] == [sign, offset] and merged[-1][1] == lo:
                merged[-1][1] = hi
            else:
                merged.append([lo, hi, sign, offset])
        result[str(block)] = merged
    return result


def verify(source, graph, before, after):
    if (graph/'coalescing_map.tsv.gz').exists():
        with gzip.open(graph/'coalescing_map.tsv.gz', 'rt') as f: certificate = list(csv.DictReader(f, delimiter='\t'))
    else: certificate = rows(graph/'coalescing_map.tsv')
    old_blocks = list(fasta(source/'blocks.fa.gz'))
    new_blocks = list(fasta(graph/'blocks.fa.gz'))
    new_parents = collections.defaultdict(str)
    for header, sequence in new_blocks:
        _, parent, span = header.split()
        lo, hi = map(int, span.split('=')[1].split(':'))
        parent = parent.split('=')[1]
        require(lo == len(new_parents[parent]) and hi-lo == len(sequence), 'invalid packed parent')
        new_parents[parent] += sequence
    require(len(certificate) == len(old_blocks), 'certificate missing old columns')
    inverse = collections.defaultdict(list)
    for i, row in enumerate(certificate):
        old = old_blocks[i]
        new_parent = row.get('new_parent', row['new_block'])
        new = new_parents[new_parent]
        require(int(row['old_block']) == i, 'certificate duplicate/reordered old block')
        _, parent, span = old[0].split()
        a, b = map(int, span.split('=')[1].split(':'))
        require((parent.split('=')[1], a, b) == (row['old_parent'], int(row['old_start']), int(row['old_end'])), 'wrong old range')
        lo, hi = int(row['new_start']), int(row['new_end'])
        require(row['strand'] in ('+', '-') and hi-lo == b-a, 'invalid column placement')
        sign = 1 if row['strand'] == '+' else -1
        require(new[lo:hi] == (old[1] if sign == 1 else rc(old[1])), 'column bases changed')
        offset = lo-a if sign == 1 else hi-1+a
        inverse[new_parent].append((lo, hi, row['old_parent'], sign, offset))
    require(len(inverse) == len(new_parents), 'unexplained new parent')
    for block, pieces in inverse.items():
        pieces.sort()
        require(pieces[0][0] == 0 and pieces[-1][1] == len(new_parents[block]), 'incomplete new column coverage')
        require(all(a[1] == b[0] for a, b in zip(pieces, pieces[1:])), 'new columns overlap or have gaps')
    require(before.keys() == after.keys(), 'different path names')
    checked = 0
    for name, mapping in after.items():
        restored = collections.defaultdict(list)
        for block, runs in mapping.items():
            # Physical blocks are single-parent blocks after coalescing.
            for lo, hi, qs, qo in runs:
                consumed = 0
                for a, b, old, sign, offset in inverse[block]:
                    left, right = max(a, lo), min(b, hi)
                    if left >= right:
                        continue
                    x, y = (left-offset, right-offset) if sign == 1 else (offset-right+1, offset-left+1)
                    restored[old].append([x, y, qs*sign, qs*offset+qo])
                    consumed += right-left
                require(consumed == hi-lo, 'unexplained mapped positions')
                checked += consumed
        require(normalized(before[name]) == normalized(restored), 'original column assignment changed: '+name)
    return dict(exact_column_bijection=True, all_original_column_assignments_unchanged=True,
                records=len(after), mapped_positions_checked=checked,
                all_pair_homology_sets_unchanged=True,
                proof='Bijective reference-column relabeling plus identical per-original-position membership; includes repeat copies and reverse strands.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=pathlib.Path, required=True)
    p.add_argument('--graph', type=pathlib.Path, required=True)
    p.add_argument('--before-coordinates', type=pathlib.Path, required=True)
    p.add_argument('--dataset', type=pathlib.Path, required=True)
    p.add_argument('--output', type=pathlib.Path, required=True)
    a = p.parse_args(); require(not a.output.exists(), 'refuse existing output')
    started = time.monotonic()
    with gzip.open(a.before_coordinates, 'rt') as f: before = json.load(f)
    after, stats = native(a.graph, expected_records(a.dataset))
    report = verify(a.source, a.graph, before, after)
    a.output.mkdir(parents=True)
    with gzip.open(a.output/'coordinates.json.gz', 'wt', compresslevel=1) as f: json.dump(after, f, separators=(',', ':'))
    report.update(verification_seconds=time.monotonic()-started, verifier_sha256=sha(__file__),
                  source_graph=str(a.source.resolve()), graph=str(a.graph.resolve()))
    dump(a.output/'verification.json', report); dump(a.output/'structure.json', stats)
    print(json.dumps(dict(verification=report, structure=stats)), flush=True)
