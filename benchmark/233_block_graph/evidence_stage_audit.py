"""Trace fixed original-coordinate loss samples through actual graph construction.

The cohort is exactly the previously sampled correct pairs with a retained
endpoint shadow proposal but no pair in the old endpoint final graph. Truth is
never used by construction. Counts are deduplicated sampled position pairs, not
whole-genome losses or independent alignment events. A pair may have multiple
direct routes: each route receives its first observed failure; the pair is
assigned the furthest stage reached by any correct direct route. This does not
assert that all possible indirect homology routes have been exhaustively traced.
"""
import argparse
from collections import Counter, defaultdict
import csv
import datetime
import json
import pathlib
import re
import shutil
import sys

from alf_stage_diagnosis import local_aliases, pair_in_alignment, read_json_gz
from context_ablation import graph_payload
from endpoint_ablation import freeze_files, verify_files
from external_benchmark import dump, environment, measured, sha
from posting_snapshot_audit import find_alias
from real_graph_compare import require

HERE = pathlib.Path(__file__).resolve().parent
STRATUM = 'shared_final_correct_lost_in_contrast'
LEVELS = {'discovery': 0, 'representative_projection': 1,
          'direct_revalidation': 2, 'candidate_selection': 3,
          'commit_output': 4, 'recovered': 5, 'unresolved': -1}


def point(row, position):
    """Map one local query position to a canonical column, preserving insertions."""
    qb, qe = int(row['qb']), int(row['qe'])
    if not qb <= position < qe:
        return dict(kind='outside')
    require(row['cigar'] != '.', 'mapping row lacks CIGAR')
    reverse = row['strand'] == '-'
    q, r, step = (qe - 1 if reverse else qb), int(row['rb']), (-1 if reverse else 1)
    for count, op in re.findall(r'(\d+)([=XID])', row['cigar']):
        n = int(count)
        if op != 'D':
            distance = (position - q) * step
            if 0 <= distance < n:
                return (dict(kind='aligned', block=str(row['block']), reference=r + distance)
                        if op in '=X' else dict(kind='insertion', block=str(row['block']), boundary=r))
            q += step * n
        if op != 'I':
            r += n
    raise ValueError('query position was not consumed by mapping CIGAR')


def graph_columns(mapping, position):
    columns = set()
    for block, spans in mapping.items():
        for lo, hi, sign, offset in spans:
            column = sign * (position - offset)
            if lo <= column < hi:
                columns.add((str(block), column))
    require(len(columns) <= 1, 'one original position has multiple canonical columns')
    return columns


def has_pair(mapping, sample):
    return bool(graph_columns(mapping[sample['first']], sample['first_pos']) &
                graph_columns(mapping[sample['second']], sample['second_pos']))


def cohort(snapshot):
    records = json.loads((snapshot / 'sample_details.json').read_text())
    selected = [record for record in records if record['stratum'] == STRATUM and
                'excluded' not in record and record['modes']['shared']['selected_direct_pair'] and
                record['modes']['endpoints_on']['selected_direct_pair']]
    keys = {(r['first'], r['first_pos'], r['second'], r['second_pos']) for r in selected}
    require(len(keys) == len(selected), 'fixed sampled cohort repeats an original position pair')
    return selected


def relocate(sample, aliases):
    first, x, second, y = (sample['query_original_name'], sample['query_original_pos'],
                           sample['target_original_name'], sample['target_original_pos'])
    a, b = find_alias(aliases.get(first), x), find_alias(aliases.get(second), y)
    if a is None or b is None:
        return dict(unresolved='original position has no actual local residual alias')
    if a['space'] != b['space']:
        return dict(unresolved='original positions moved into different batches')
    if a['id'] == b['id']:
        return dict(unresolved='original positions now share one exact local fragment')
    if a['id'] < b['id']:
        a, b, x, y, first, second = b, a, y, x, second, first
    return dict(query=a['node'], target_node=b['node'], target=b['id'],
                qpoint=a['sign'] * (x - a['offset']), rpoint=b['sign'] * (y - b['offset']),
                query_original_name=first, target_original_name=second,
                historical_query_same=a['node'] == sample['query_task'],
                historical_target_same=b['id'] == sample['target'])


def outcome(stage, reason, **evidence):
    return dict(stage=stage, reason=reason, **evidence)


def route_result(source, target_piece, rows, qpoint, rpoint):
    cid, pid = source['support'], target_piece['rank']
    lineage = [r for r in rows if r['support'] == cid and r['rank'] == pid and
               (r['stage'].startswith('project') or r['stage'] == 'commit_validated')]
    target_position = point(target_piece, rpoint)
    evidence = dict(candidate=int(cid), target_piece=int(pid), target_column=target_position,
                    lineage_stages=[r['stage'] for r in lineage])
    if target_position['kind'] == 'insertion':
        return outcome('representative_projection', 'target_base_has_no_canonical_column', **evidence)
    require(target_position['kind'] == 'aligned', 'target piece does not contain requested base')
    block, reference = target_position['block'], target_position['reference']
    validates = [r for r in lineage if r['stage'] == 'commit_validated' and
                 pair_in_alignment(r, qpoint, reference, block)]
    if validates:
        final_maps = [r for r in rows if r['stage'] == 'commit_map']
        if any(pair_in_alignment(r, qpoint, reference, block) for r in final_maps):
            return outcome('commit_output', 'correct_direct_route_present_in_final_local_map', **evidence)
        rejected = [r for r in rows if r['stage'] == 'commit_overlap_rejected' and
                    pair_in_alignment(r, qpoint, reference, block)]
        if rejected:
            return outcome('candidate_selection', 'validated_correct_pair_rejected_by_overlap', **evidence)
        return outcome('unresolved', 'validated_pair_absent_from_map_without_matching_rejection', **evidence)
    stages = {r['stage'] for r in lineage}
    projected = [r for r in lineage if r['stage'] == 'projected']
    if 'project_no_shared_columns' in stages:
        return outcome('representative_projection', 'projection_has_no_shared_columns', **evidence)
    if projected and not any(str(r['block']) == block and int(r['qb']) <= qpoint < int(r['qe']) and
                             int(r['rb']) <= reference < int(r['re']) for r in projected):
        return outcome('representative_projection', 'projection_bounds_exclude_correct_pair', **evidence)
    for event, reason in (
            ('project_rejected', 'projected_interval_failed_direct_alignment'),
            ('project_terminal_rejected', 'projected_interval_failed_terminal_guard'),
            ('project_context_rejected', 'short_projection_failed_column_agreement')):
        if event in stages:
            return outcome('direct_revalidation', reason, **evidence)
    if 'commit_validated' in stages:
        return outcome('direct_revalidation', 'validated_alignment_trimmed_or_changed_correct_column', **evidence)
    if projected:
        # Rectangles do not establish column-level correspondence. Do not infer
        # an alignment rejection merely because the requested point lies inside.
        return outcome('unresolved', 'projection_seen_without_validation_outcome', **evidence)
    return outcome('unresolved', 'source_and_target_piece_lack_projection_outcome', **evidence)


def classify(sample, relocated, rows_by_query, final_mapping):
    if has_pair(final_mapping, sample):
        return outcome('recovered', 'original_pair_present_in_actual_final_graph', routes=[])
    if 'unresolved' in relocated:
        return outcome('unresolved', relocated['unresolved'], routes=[])
    q, r, target = relocated['qpoint'], relocated['rpoint'], relocated['target']
    rows = rows_by_query[relocated['query']]
    sources = [row for row in rows if row['stage'] == 'commit_source' and
               pair_in_alignment(row, q, r, target)]
    if not sources:
        search_pairs = [row for row in rows if row['target_space'].startswith('L') and
                        row['stage'] in ('accepted', 'rescue_aligned') and
                        pair_in_alignment(row, q, r, target)]
        if search_pairs and any(row['stage'] == 'commit_exact' for row in rows):
            return outcome('candidate_selection', 'exact_commit_fastpath_bypassed_correct_proposal', routes=[])
        if any(row['target_space'].startswith('L') and
               row['stage'] in ('overlap_rejected', 'rescue_attempt_overlap_rejected') and
               pair_in_alignment(row, q, r, target) for row in rows):
            return outcome('candidate_selection', 'correct_pair_rejected_before_local_commit', routes=[])
        if search_pairs:
            return outcome('unresolved', 'accepted_search_pair_lacks_commit_source_lineage',
                           actual_correct_search_rows=len(search_pairs), routes=[])
        return outcome('discovery', 'fixed_shadow_direct_pair_not_in_actual_commit_proposals',
                       actual_correct_search_rows=len(search_pairs), routes=[])
    routes = []
    for source in sources:
        targets = [row for row in rows if row['stage'] == 'commit_target' and
                   row['support'] == source['support'] and int(row['qb']) <= r < int(row['qe'])]
        for target_piece in targets:
            require(target_piece.get('coordinate_query') == relocated['target_node'],
                    'target-map CIGAR is not in the source target local coordinate system')
        if not targets:
            routes.append(outcome('unresolved', 'correct_source_lacks_target_piece_lineage',
                                  candidate=int(source['support'])))
        else:
            for target_piece in targets:
                routes.append(route_result(source, target_piece, rows, q, r))
    # A route failure before another correct route is validated cannot explain
    # the pair's final loss. Report every route but aggregate by furthest reach.
    best = max(routes, key=lambda route: LEVELS[route['stage']])
    result = outcome(best['stage'], best['reason'], routes=routes,
                     distinct_route_outcomes=sorted({r['stage'] + ':' + r['reason'] for r in routes}))
    if any(route['stage'] == 'unresolved' for route in routes):
        result['unresolved_alternative_route'] = True
    return result


def analyze(out):
    spec = json.loads((out / 'protocol.json').read_text())
    snapshot, graph = pathlib.Path(spec['snapshot']), out / 'trace_graph'
    selected = cohort(snapshot)
    old_mapping = read_json_gz(pathlib.Path(spec['old_endpoint_coordinates']))
    require(not any(has_pair(old_mapping, sample) for sample in selected),
            'fixed original endpoint-loss cohort contains a retained pair')
    final_mapping = read_json_gz(pathlib.Path(spec['coordinates']))
    aliases = local_aliases(graph)
    relocated = [relocate(sample, aliases) for sample in selected]
    queries = {r['query'] for r in relocated if 'query' in r}
    rows_by_query = defaultdict(list)
    with (graph / 'trace_search.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['query'] in queries:
                rows_by_query[row['query']].append(row)
    require(any(row['stage'] == 'commit_map' for rows in rows_by_query.values() for row in rows),
            'trace lacks required commit lineage instrumentation')
    details, counts, reasons, routes = [], Counter(), Counter(), Counter()
    for sample, local in zip(selected, relocated):
        result = classify(sample, local, rows_by_query, final_mapping)
        counts[result['stage']] += 1
        reasons[result['stage'] + ':' + result['reason']] += 1
        routes.update(route['stage'] + ':' + route['reason'] for route in result['routes'])
        details.append(dict(first=sample['first'], first_pos=sample['first_pos'],
                            second=sample['second'], second_pos=sample['second_pos'],
                            original_sample=sample['sample'], original_request=sample['request'],
                            actual_local_route=local, outcome=result))
    report = dict(sampled_original_coordinate_pairs=len(selected), deduplicated_position_pairs=len(selected),
                  first_loss_stage_by_furthest_surviving_direct_route=dict(counts),
                  reasons=dict(reasons), route_first_failure_counts=dict(routes),
                  historical_local_ids_unchanged=all(r.get('historical_query_same') and
                                                    r.get('historical_target_same') for r in relocated),
                  semantics=__doc__, graph_payload_matches_reference=True,
                  canonical_target_semantics='commit_source.block is local residual ID in its explicit L batch target_space; '
                    'commit_target, commit_validated, committed, commit_map use canonical representative IDs; '
                    'query owns the event; coordinate_query identifies the sequence for qb/qe and CIGAR; '
                    'support/rank are 1-based source proposal/target-map-piece lineage IDs except commit_map.support=created',
                  unresolved_alternative_routes=sum(bool(r['outcome'].get('unresolved_alternative_route')) for r in details))
    dump(out / 'details.json', details)
    dump(out / 'summary.json', report)
    print(json.dumps(report), flush=True)


def frozen_run(out):
    spec = json.loads((out / 'protocol.json').read_text())
    binary, graph = out / 'frozen/native', out / 'trace_graph'
    def verify():
        require(sha(binary) == spec['binary_sha256'], 'frozen binary changed')
        verify_files(out / 'frozen/source', spec['analysis_sha256'], 'frozen analysis source')
        require(all(sha(path) == digest for path, digest in spec['input_sha256'].items()),
                'frozen audit inputs changed')
    verify()
    flags = spec['fixed_flags'] + ['--endpoint-search', '--rescue-postings', 'shared',
            '--trace-contigs', ','.join(map(str, range(spec['record_count'])))]
    flags.append('--preserve-evidence' if spec['preserve_evidence'] else '--no-preserve-evidence')
    result = measured([str(binary), '-i', str(pathlib.Path(spec['dataset']) / 'input.list'),
                       '-o', str(graph), *flags], out / 'trace_cost',
                      environment('native', binary, spec['threads']), 600, 16)
    require(result['status'] == 'success', 'actual endpoint trace build failed')
    payload = graph_payload(pathlib.Path(spec['reference_graph']))
    require(graph_payload(graph) == payload, 'actual traced graph differs from supplied final reference graph')
    dump(out / 'trace_equivalence.json', dict(identical=True, payload=payload))
    analyze(out)
    verify()
    dump(out / 'complete.json', dict(inputs_unchanged=True, graph_payload_unchanged=True,
                                    no_truth_used_in_construction=True))


def self_test():
    row = dict(qb='0', qe='7', rb='10', re='15', strand='+', block='3', cigar='2=2I3=')
    require(point(row, 0) == dict(kind='aligned', block='3', reference=10), 'forward map differs')
    require(point(row, 3)['kind'] == 'insertion' and point(row, 4)['reference'] == 12,
            'insertion incorrectly assigned a canonical column')
    reverse = dict(row, strand='-')
    require(point(reverse, 6)['reference'] == 10 and point(reverse, 0)['reference'] == 14 and
            point(reverse, 3)['kind'] == 'insertion', 'reverse map differs')
    mapping = {'a': {'3': [[10, 15, 1, -10]]}, 'b': {'3': [[10, 15, -1, 20]]}}
    require(has_pair(mapping, dict(first='a', first_pos=1, second='b', second_pos=9)),
            'opposite-strand graph coordinate relation differs')
    require(not has_pair(mapping, dict(first='a', first_pos=1, second='b', second_pos=8)),
            'different canonical columns treated as shared')
    source = dict(row, support='1', rank='0')
    target = dict(qb='0', qe='7', rb='10', re='15', strand='+', block='3',
                  cigar='2=2I3=', support='1', rank='1')
    result = route_result(source, target, [], 3, 3)
    require(result['stage'] == 'representative_projection' and
            result['reason'] == 'target_base_has_no_canonical_column', 'insertion attribution differs')
    validated = dict(qb='0', qe='5', rb='10', re='15', strand='+', block='3', cigar='5=',
                     support='1', rank='1', stage='commit_validated')
    rejected = dict(validated, stage='commit_overlap_rejected', support='0', rank='0')
    require(route_result(source, target, [validated, rejected], 1, 1)['stage'] == 'candidate_selection',
            'validated overlap rejection incorrectly classified')
    projected = dict(validated, stage='projected', qb='2', qe='5', rb='12', re='15', cigar='.')
    failed = dict(projected, stage='project_rejected')
    require(route_result(source, target, [projected, failed], 1, 1)['stage'] == 'representative_projection',
            'projection clipping must precede direct-alignment rejection')
    changed = dict(validated, rb='11', re='16')
    require(route_result(source, target, [changed], 1, 1)['reason'] ==
            'validated_alignment_trimmed_or_changed_correct_column', 'changed-column attribution differs')
    print('coordinate, insertion, reverse-strand and first-loss-stage tests passed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('snapshot', 'binary', 'reference-graph', 'coordinates', 'output'):
        parser.add_argument('--' + name, type=pathlib.Path)
    parser.add_argument('--preserve-evidence', action='store_true')
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--frozen-run', type=pathlib.Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.frozen_run:
        frozen_run(args.frozen_run.resolve())
        return
    if any(getattr(args, field) is None for field in ('snapshot', 'binary', 'reference_graph', 'coordinates', 'output')):
        parser.error('--snapshot, --binary, --reference-graph, --coordinates and --output are required')
    snapshot, binary, reference, coordinates, out = [getattr(args, field).resolve() for field in
        ('snapshot', 'binary', 'reference_graph', 'coordinates', 'output')]
    require(not out.exists(), 'output already exists')
    prior = json.loads((snapshot / 'protocol.json').read_text())
    inputs = [snapshot / name for name in ('protocol.json', 'sample_details.json', 'summary.json')]
    inputs += [pathlib.Path(path) for path in prior['input_sha256']]
    inputs += [coordinates, *[reference / name for name in ('blocks.fa.gz', 'intervals.tsv.gz', 'contigs.tsv')]]
    require(all(path.is_file() for path in inputs), 'missing required audit input')
    require(all(sha(path) == digest for path, digest in prior['input_sha256'].items()),
            'previous frozen diagnostic inputs changed')
    require(not any(flag in prior['fixed_flags'] for flag in
                    ('--endpoint-search', '--preserve-evidence', '--postcommit-recheck', '--context-rescue')),
            'prior flags contain a non-isolated experimental feature')
    out.mkdir(parents=True)
    frozen = out / 'frozen'
    frozen.mkdir()
    shutil.copy2(binary, frozen / 'native')
    analysis = freeze_files(list(HERE.glob('*.py')), frozen / 'source', HERE)
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        snapshot=str(snapshot), dataset=prior['dataset'], reference_graph=str(reference), coordinates=str(coordinates),
        old_endpoint_coordinates=prior['contrast_coordinates'], fixed_flags=prior['fixed_flags'],
        record_count=prior['record_count'], threads=prior['threads'], preserve_evidence=args.preserve_evidence,
        binary_sha256=sha(frozen / 'native'), analysis_sha256=analysis,
        input_sha256={str(path): sha(path) for path in dict.fromkeys(inputs)}, semantics=__doc__))
    result = measured([sys.executable, '-B', str(frozen / 'source' / pathlib.Path(__file__).name),
                       '--frozen-run', str(out)], out / 'driver_cost',
                      environment('external', frozen / 'native', prior['threads']), 1200, 16)
    require(result['status'] == 'success', 'frozen stage audit failed; see driver_cost')
    print((out / 'summary.json').read_text(), flush=True)


if __name__ == '__main__':
    main()
