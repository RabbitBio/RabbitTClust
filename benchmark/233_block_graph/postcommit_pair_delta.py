"""Read-only ALF position-pair gains/losses for the frozen recheck ablation.

Use interval set algebra, never expand a graph or truth into per-base pairs.
No coordinates or truth are passed back to graph construction.
"""
import argparse
import datetime
import gzip
import itertools
import json
import pathlib
import shutil
import time

from external_benchmark import dump, sha
from generalization_ablation import exact_union
from public_alf_compare import restrict_to_domain, truth_domain
from real_graph_compare import intersection, relation_segments, require
from real_pair_diagnose import subtract


def count(segments):
    return sum(hi - lo for lo, hi, _, _ in segments)


def compare(before, after, truth):
    before, after, truth = map(exact_union, (before, after, truth))
    added, removed = subtract(after, before), subtract(before, after)
    retained = subtract(before, removed)
    result = dict(truth_pairs=count(truth), before_pairs=count(before), after_pairs=count(after),
                  before_correct=intersection(before, truth), after_correct=intersection(after, truth),
                  added=count(added), removed=count(removed), retained=count(retained),
                  added_correct=intersection(added, truth), removed_correct=intersection(removed, truth),
                  retained_correct=intersection(retained, truth))
    for name in ('added', 'removed', 'retained'):
        result[name + '_false'] = result[name] - result[name + '_correct']
        require(0 <= result[name + '_correct'] <= result[name], 'invalid delta correctness count')
    require(result['before_pairs'] == result['retained'] + result['removed'] and
            result['after_pairs'] == result['retained'] + result['added'], 'pair-set delta does not reconcile')
    require(result['before_correct'] == result['retained_correct'] + result['removed_correct'] and
            result['after_correct'] == result['retained_correct'] + result['added_correct'],
            'correct-pair delta does not reconcile')
    require(result['retained'] == intersection(before, after), 'retained intersection differs')
    return result


def self_test():
    overlap = compare([[0, 10, 1, 0]], [[5, 15, 1, 0]], [[0, 8, 1, 0], [12, 14, 1, 0]])
    expected = dict(added=5, removed=5, retained=5, added_correct=2, added_false=3,
                    removed_correct=5, removed_false=0, retained_correct=3, retained_false=2)
    require(all(overlap[key] == value for key, value in expected.items()), 'overlap arithmetic failed')
    crossing = compare([[0, 5, 1, 0]], [[0, 5, -1, 4]], [[0, 5, 1, 0]])
    require(crossing['retained'] == 1 and crossing['added_false'] == 4 and
            crossing['removed_correct'] == 4 and crossing['retained_correct'] == 1,
            'opposite-slope crossing arithmetic failed')
    duplicate = [[0, 5, 1, 0], [1, 4, 1, 0], [0, 5, -1, 4]]
    same = compare(duplicate, duplicate[::-1], duplicate)
    require(same['retained'] == 9 and same['added'] == same['removed'] == 0,
            'overlapping/crossing duplicates were counted twice')
    huge = compare([[0, 10**12, 1, 0]], [[1, 10**12, 1, 0]], [[0, 10**12, 1, 0]])
    require(huge['removed_correct'] == 1 and huge['retained'] == 10**12 - 1,
            'large interval arithmetic failed')


def load(path):
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', type=pathlib.Path)
    parser.add_argument('--output', type=pathlib.Path)
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    self_test()
    if args.self_test:
        print('interval overlap, crossing, duplicate and large-span tests passed')
        return
    if args.experiment is None or args.output is None:
        parser.error('--experiment and --output are required unless --self-test is used')
    started = time.monotonic()
    experiment, out = args.experiment.resolve(), args.output.resolve()
    require(not out.exists(), 'output exists; refuse to overwrite prior analysis')
    require(experiment not in out.parents, 'output must be outside the frozen experiment')
    require((experiment / 'complete.json').is_file(), 'construction/evaluation experiment is incomplete')
    spec = json.loads((experiment / 'protocol.json').read_text())
    truth_path = pathlib.Path(spec['truth']).resolve()
    inputs = [experiment / 'protocol.json', experiment / 'complete.json', truth_path]
    for arm in ('disabled', 'enabled'):
        inputs += [experiment / arm / 'coordinates.json.gz', experiment / arm / 'quality.json']
    require(all(path.is_file() for path in inputs), 'missing frozen coordinate or quality file')
    hashes = {str(path): sha(path) for path in inputs}
    require(hashes[str(truth_path)] == spec['input_sha256'][str(truth_path)], 'frozen truth changed')
    out.mkdir(parents=True, exist_ok=False)
    source_dir = out / 'analysis_source'
    source_dir.mkdir()
    source_hashes = {}
    for name in ('postcommit_pair_delta.py', 'external_benchmark.py', 'generalization_ablation.py',
                 'public_alf_compare.py', 'real_graph_compare.py', 'real_pair_diagnose.py'):
        source = pathlib.Path(__file__).resolve().with_name(name)
        before = sha(source)
        shutil.copy2(source, source_dir / name)
        require(before == sha(source) == sha(source_dir / name), 'analysis source changed while freezing')
        source_hashes[name] = before
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        experiment=str(experiment), input_sha256=hashes, source_sha256=source_hashes,
        comparison='disabled versus enabled, all distinct record pairs',
        scope='Same validated truth-covered domain as existing ALF quality.json; substitutions/copies retained',
        counts='added=enabled\\disabled; removed=disabled\\enabled; retained=intersection',
        correctness='Each change intersected with supplied ALF truth; no per-base expansion',
        interpretation='Observed public ALF development data, not independent final validation; not a new build',
        self_tests='interval overlap, opposite slopes, duplicates and trillion-base intervals passed'))
    truth, before, after = load(truth_path), load(inputs[3]), load(inputs[5])
    require(set(truth) == set(before) == set(after), 'coordinate record names differ')
    domains = {name: truth_domain(mapping) for name, mapping in truth.items()}
    before = {name: restrict_to_domain(mapping, domains[name]) for name, mapping in before.items()}
    after = {name: restrict_to_domain(mapping, domains[name]) for name, mapping in after.items()}
    qualities = {arm: json.loads((experiment / arm / 'quality.json').read_text())
                 for arm in ('disabled', 'enabled')}
    by_pair = {arm: {tuple(sorted((row['first'], row['second']))): row for row in quality['per_pair']}
               for arm, quality in qualities.items()}
    records = []
    for first, second in itertools.combinations(sorted(truth), 2):
        result = compare(relation_segments(before[first], before[second]),
                         relation_segments(after[first], after[second]),
                         relation_segments(truth[first], truth[second]))
        for arm, prefix in (('disabled', 'before'), ('enabled', 'after')):
            old = by_pair[arm][first, second]
            require(result['truth_pairs'] == old['truth_pairs'] and
                    result[prefix + '_pairs'] == old['predicted_pairs'] and
                    result[prefix + '_correct'] == old['correct_pairs'],
                    'delta inputs do not reproduce existing per-pair quality')
        records.append(dict(first=first, second=second, **result))
    require(records and all(len(by_pair[arm]) == len(records) for arm in by_pair), 'pair set differs')
    totals = {key: sum(row[key] for row in records) for key in records[0] if key not in ('first', 'second')}
    for arm, prefix in (('disabled', 'before'), ('enabled', 'after')):
        old = qualities[arm]['totals']
        require(totals['truth_pairs'] == old['truth_pairs'] and
                totals[prefix + '_pairs'] == old['predicted_pairs'] and
                totals[prefix + '_correct'] == old['correct_pairs'] and
                totals[prefix + '_pairs'] - totals[prefix + '_correct'] == old['false_pairs'],
                'delta totals do not reproduce existing quality')
    totals['net_correct_change'] = totals['added_correct'] - totals['removed_correct']
    totals['net_false_change'] = totals['added_false'] - totals['removed_false']
    totals['added_precision'] = totals['added_correct'] / totals['added'] if totals['added'] else None
    totals['recall_change_percentage_points'] = 100 * totals['net_correct_change'] / totals['truth_pairs']
    require(hashes == {path: sha(path) for path in hashes}, 'analysis inputs changed during execution')
    dump(out / 'pair_delta.json', dict(totals=totals, per_pair=records, records=len(truth),
         record_pairs=len(records), existing_quality_reproduced=True, inputs_unchanged=True,
         analysis_seconds=time.monotonic() - started,
         caveat='Graph-wide changes include indirect later-query/consensus effects, not only directly rechecked roots.'))
    print(json.dumps(totals, indent=2))


if __name__ == '__main__':
    main()
