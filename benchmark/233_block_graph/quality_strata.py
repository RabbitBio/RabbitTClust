"""Split coordinate-pair quality by fixed early/late assembly cohorts.

The cohort boundary is an evaluation choice, independent of the graph's build
batch size. Count transitive graph columns, not whether a direct comparison ran.
"""
import argparse
import collections
import csv
import json
import pathlib

from external_benchmark import dump, fasta, sha
from external_quality import native, pangraph


def partition_counts(counts, first_count):
    totals, squares = [0, 0], [0, 0]
    for owner, count in counts.items():
        group = int(owner >= first_count)
        totals[group] += count
        squares[group] += count * count
    return dict(within_first=(totals[0] ** 2 - squares[0]) // 2,
                within_later=(totals[1] ** 2 - squares[1]) // 2,
                cross_cohort=totals[0] * totals[1])


def evaluate(columns, names, truth, first_count):
    ids = {name: i for i, name in enumerate(names)}
    # PanSN names distinguish contigs from assemblies; repeated copies within
    # the same assembly never count as cross-assembly homology predictions.
    owner_names = list(dict.fromkeys(name.split('#')[0] for name in names))
    owners = [owner_names.index(name.split('#')[0]) for name in names]
    if not 0 < first_count < len(owner_names):
        raise ValueError('cohort split must leave assemblies in both groups')
    true_columns = collections.defaultdict(collections.Counter)
    for genome, mapping in enumerate(truth):
        for ancestral in mapping:
            true_columns[tuple(ancestral)][owners[genome]] += 1
    expected, correct, predicted = (collections.Counter() for _ in range(3))
    for counts in true_columns.values():
        expected.update(partition_counts(counts, first_count))
    del true_columns
    used = set()
    for positions in columns.values():
        raw, ancestral = collections.Counter(), collections.defaultdict(collections.Counter)
        for name, pos in positions:
            genome = ids[name]
            if not 0 <= pos < len(truth[genome]) or (genome, pos) in used:
                raise ValueError('duplicate or out-of-bounds graph coordinate')
            used.add((genome, pos))
            raw[owners[genome]] += 1
            ancestral[tuple(truth[genome][pos])][owners[genome]] += 1
        predicted.update(partition_counts(raw, first_count))
        for counts in ancestral.values():
            correct.update(partition_counts(counts, first_count))
    return {label: dict(true_pairs=expected[label], correct_pairs=correct[label],
                        predicted_pairs=predicted[label], wrong_pairs=predicted[label] - correct[label],
                        recall=correct[label] / expected[label] if expected[label] else None,
                        precision=correct[label] / predicted[label] if predicted[label] else None)
            for label in ['within_first', 'within_later', 'cross_cohort']}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tool', choices=['native', 'pangraph'], required=True)
    p.add_argument('--graph', required=True)
    p.add_argument('--dataset', required=True)
    p.add_argument('--first-count', type=int, required=True)
    p.add_argument('--output', required=True)
    a = p.parse_args()
    graph, dataset, out = map(pathlib.Path, [a.graph, a.dataset, a.output])
    if out.exists():
        raise FileExistsError(out)
    meta = json.loads((dataset / 'dataset.json').read_text())
    if meta['bases'] > 2_000_000:
        raise ValueError('limited to small truth fixtures')
    with (dataset / 'contigs.tsv').open() as f:
        names = [row['name'] for row in csv.DictReader(f, delimiter='\t')]
    sequences, columns, _ = native(graph, names) if a.tool == 'native' else pangraph(graph)
    if sequences != dict(fasta(dataset / 'input.fa')):
        raise ValueError('independent reconstruction differs from input')
    truth = json.loads((dataset / 'truth.json').read_text())
    result = dict(arguments=vars(a), reconstructed=True,
                  truth_sha256=sha(dataset / 'truth.json'),
                  strata=evaluate(columns, names, truth, a.first_count))
    dump(out, result)
    print(json.dumps(result))


if __name__ == '__main__':
    main()
