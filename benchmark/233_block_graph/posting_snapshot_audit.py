"""Read-only capacity attribution on frozen, existing public ALF experiments.

Systematic midpoint samples cover two position-pair strata: shared-final misses
and shared-final correct pairs absent from a named final contrast graph. Each sample probes one
possible direct route in the shared run's immutable local-prefix snapshot. Its
absence does not prove absence of all indirect routes. Repeated positions using
one request are sampled positions, not independent alignment events. Truth may
select shadow requests but is never committed to the production graph.
"""
import argparse
import bisect
from collections import Counter, defaultdict
import csv
import datetime
import itertools
import json
import pathlib
import shutil
import sys

from alf_stage_diagnosis import (containing, local_aliases, localized,
                                 pair_in_alignment, read_json_gz, source_rows)
from context_ablation import graph_payload
from endpoint_ablation import freeze_files, verify_files
from external_benchmark import dump, environment, historical_search_command, measured, sha
from generalization_ablation import exact_union
from postcommit_pair_delta import self_test as delta_self_test
from public_alf_compare import restrict_to_domain, truth_domain
from real_graph_compare import relation_segments, require
from real_pair_diagnose import subtract

HERE = pathlib.Path(__file__).resolve().parent
MODES = ('shared', 'target', 'expanded')
STRATA = ('shared_final_missed_truth', 'shared_final_correct_lost_in_contrast')


def midpoint_samples(groups, budget):
    """Sample distinct systematic ranks without expanding coordinate intervals."""
    total = sum(hi - lo for _, _, spans in groups for lo, hi, _, _ in spans)
    count = min(budget, total)
    ranks = [(2 * i + 1) * total // (2 * count) for i in range(count)]
    result, seen, cursor = [], 0, 0
    for first, second, spans in groups:
        for lo, hi, direction, offset in spans:
            while cursor < count and ranks[cursor] < seen + hi - lo:
                x = lo + ranks[cursor] - seen
                result.append((first, x, second, direction * x + offset))
                cursor += 1
            seen += hi - lo
    require(cursor == count and len(set(result)) == count, 'midpoint sampling failed')
    return total, result


def sampled_strata(experiment, truth_path, contrast_path, budget):
    truth = read_json_gz(truth_path)
    domains = {name: truth_domain(mapping) for name, mapping in truth.items()}
    graphs = {}
    for mode, path in (('shared', experiment / 'shared/coordinates.json.gz'), ('target', contrast_path)):
        mapping = read_json_gz(path)
        require(set(mapping) == set(truth), 'coordinate record names differ')
        graphs[mode] = {name: restrict_to_domain(mapping[name], domains[name]) for name in truth}
    groups = {stratum: [] for stratum in STRATA}
    for first, second in itertools.combinations(sorted(truth), 2):
        t = exact_union(relation_segments(truth[first], truth[second]))
        shared = exact_union(relation_segments(graphs['shared'][first], graphs['shared'][second]))
        target = exact_union(relation_segments(graphs['target'][first], graphs['target'][second]))
        missed = exact_union(subtract(t, shared))
        shared_correct = exact_union(subtract(t, missed))
        lost = exact_union(subtract(shared_correct, target))
        for label, spans in zip(STRATA, (missed, lost)):
            groups[label].append((first, second, spans))
    sampled = {label: midpoint_samples(group, budget) for label, group in groups.items()}
    quality = json.loads((experiment / 'shared/quality.json').read_text())['totals']
    require(sampled[STRATA[0]][0] == quality['missed_pairs'], 'missed stratum differs from quality')
    if contrast_path == experiment / 'target/coordinates.json.gz':
        delta = json.loads((experiment / 'pair_delta.json').read_text())['comparisons']['target']['totals']
        require(sampled[STRATA[1]][0] == delta['removed_correct'], 'lost stratum differs from exact pair delta')
    return sampled


def find_alias(index, position):
    if index is None:
        return None
    starts, entries = index
    i = bisect.bisect_right(starts, position) - 1
    return entries[i] if i >= 0 and entries[i]['lo'] <= position < entries[i]['hi'] else None


def make_requests(sampled, trace, dataset, out):
    meta = json.loads((dataset / 'dataset.json').read_text())
    aliases = local_aliases(trace)
    truth_rows = source_rows(pathlib.Path(meta['truth_maf']),
                             json.loads((dataset / 'aliases.json').read_text()))
    requests, samples, selection = {}, [], {}
    for stratum, (total, points) in sampled.items():
        exclusions = Counter()
        for ordinal, (first, x, second, y) in enumerate(points):
            info = dict(stratum=stratum, sample=ordinal, first=first, first_pos=x,
                        second=second, second_pos=y)
            a, b = find_alias(aliases.get(first), x), find_alias(aliases.get(second), y)
            exclusion = ('missing_local_alias' if a is None or b is None else
                         'same_exact_local_fragment' if a['node'] == b['node'] else
                         'different_batch_not_supported' if a['space'] != b['space'] else None)
            if exclusion:
                exclusions[exclusion] += 1
                samples.append(dict(**info, excluded=exclusion))
                continue
            if a['id'] < b['id']:
                first, x, second, y, a, b = second, y, first, x, b, a
            qrow, rrow = containing(truth_rows[first], x), containing(truth_rows[second], y)
            require(qrow['block'] == rrow['block'], 'sample is not a truth-aligned position pair')
            relations = exact_union(relation_segments(localized(qrow['mapping'], a),
                                                       localized(rrow['mapping'], b)))
            qpoint, rpoint = a['sign'] * (x - a['offset']), b['sign'] * (y - b['offset'])
            require(any(lo <= qpoint < hi and s * qpoint + off == rpoint
                        for lo, hi, s, off in relations), 'sample absent from localized truth')
            directions = {s for _, _, s, _ in relations}
            require(len(directions) == 1, 'localized truth has inconsistent orientation')
            qb, qe = min(r[0] for r in relations), max(r[1] for r in relations)
            ends = [s * p + off for lo, hi, s, off in relations for p in (lo, hi - 1)]
            rb, re = min(ends), max(ends) + 1
            reverse = int(next(iter(directions)) < 0)
            key = a['node'], b['id'], qb, qe, rb, re, reverse
            if key not in requests:
                requests[key] = dict(id='p' + str(len(requests)), task=a['node'], target=b['id'],
                                     qb=qb, qe=qe, rb=rb, re=re, reverse=reverse)
            samples.append(dict(**info, request=requests[key]['id'], qpoint=qpoint, rpoint=rpoint,
                                target=b['id'], query_task=a['node'], query_original_name=first,
                                query_original_pos=x, target_original_name=second, target_original_pos=y))
        selection[stratum] = dict(position_pairs=total, sample_points=len(points),
                                  exclusions=dict(exclusions))
    require(len(requests) <= 10000, 'too many snapshot requests')
    with (out / 'requests.tsv').open('x') as handle:
        writer = csv.DictWriter(handle, fieldnames=['id', 'task', 'target', 'qb', 'qe', 'rb', 're', 'reverse'],
                                delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(requests.values())
    dump(out / 'samples.json', samples)
    dump(out / 'selection.json', dict(strata=selection, unique_requests=len(requests),
         sampling='Fixed midpoint ranks across each complete sorted position-pair stratum',
         counts='Sample positions, not independent events; requests can be reused across samples'))
    return len(requests)


def covers(row, q, r=None):
    if row['qb'] == '.' or row['qe'] == '.':
        return False
    return int(row['qb']) <= q < int(row['qe']) and (
        r is None or (int(row['rb']) <= r < int(row['re'])))


def mode_evidence(sample, mode, events, responses, chain_budget):
    q, r, target = sample['qpoint'], sample['rpoint'], sample['target']
    label = 'endpoints_on' if mode == 'endpoints_on' else 'postings_' + mode
    target_rows = [row for row in events if row['mode'] == label and row['block'] == str(target)]
    relevant_gap = [row for row in target_rows if covers(row, q)]
    capacity = {}
    for kind in ('raw', 'shared', 'target', 'expanded', 'kept', 'keys'):
        rows = [row for row in relevant_gap if row['stage'] == 'rescue_capacity_' + kind]
        capacity[kind] = dict(postings=sum(int(row['support']) for row in rows),
                              potential_anchors=sum(int(row['rank']) for row in rows),
                              rows=len(rows))
    selected = any(row['mode'] == label and row['status'] == 'selected' and
                   pair_in_alignment(row, q, r, target) for row in responses)
    aligned = any(row['stage'] in ('aligned', 'exact', 'rescue_attempt_aligned', 'rescue_attempt_exact', 'rescue_aligned') and
                  pair_in_alignment(row, q, r, target) for row in target_rows)
    rejected = any(row['stage'] in ('overlap_rejected', 'rescue_attempt_overlap_rejected') and
                   pair_in_alignment(row, q, r, target) for row in target_rows)
    chains = [row for row in target_rows if row['stage'] in ('chain', 'rescue_attempt_chain') and covers(row, q, r)]
    return dict(selected_direct_pair=selected,
                target_visible_in_gap_shortlist=any(row['stage'] == 'rescue_sketch' for row in relevant_gap),
                capacity=capacity, aligned_direct_pair=aligned, overlap_rejected_direct_pair=rejected,
                covering_chain_ranks=[int(row['rank']) for row in chains],
                covering_chains_all_beyond_budget=bool(chains) and all(int(row['rank']) > chain_budget for row in chains),
                covering_alignment_rejection_rectangle=any(row['stage'] in ('alignment_rejected', 'rescue_attempt_alignment_rejected') and
                                                           covers(row, q, r) for row in target_rows),
                covering_terminal_rejection_rectangle=any(row['stage'] in ('terminal_rejected', 'rescue_attempt_terminal_rejected') and
                                                          covers(row, q, r) for row in target_rows),
                observed_target_stages=sorted({row['stage'] for row in target_rows}))


def loss_evidence(shared, target):
    if not shared['selected_direct_pair']:
        return 'shared_snapshot_has_no_selected_direct_route'
    if target['selected_direct_pair']:
        return 'direct_route_retained_in_frozen_contrast_snapshot'
    if target['overlap_rejected_direct_pair']:
        return 'correct_direct_alignment_observed_rejected_by_overlap'
    if target['aligned_direct_pair']:
        return 'correct_direct_alignment_observed_but_not_selected'
    if target['covering_chains_all_beyond_budget']:
        return 'covering_chain_rectangles_only_beyond_attempt_budget'
    if target['covering_terminal_rejection_rectangle']:
        return 'covering_terminal_rejection_rectangle_observed'
    if target['covering_alignment_rejection_rectangle']:
        return 'covering_alignment_rejection_rectangle_observed'
    if not target['covering_chain_ranks']:
        return 'no_covering_direct_target_chain_observed'
    return 'covering_chain_observed_without_selected_correct_direct_pair'


def summarize(out):
    protocol = json.loads((out / 'protocol.json').read_text())
    samples = json.loads((out / 'samples.json').read_text())
    events, responses = defaultdict(list), defaultdict(list)
    for name, destination in (('snapshot_probe_events.tsv', events), ('snapshot_probe.tsv', responses)):
        with (out / 'replay_graph' / name).open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                destination[row['id']].append(row)
    for key, rows in responses.items():
        def selections(mode):
            fields = ('block', 'qb', 'qe', 'rb', 're', 'strand', 'cigar', 'edits')
            return sorted(tuple(row[field] for field in fields) for row in rows
                          if row['mode'] == mode and row['status'] == 'selected')
        require(selections('normal') == selections('postings_shared'),
                'natural shared replay differs from normal selected mappings: ' + key)
    flags = protocol['fixed_flags']
    budget = int(flags[flags.index('--candidates') + 1])
    totals, details = {label: Counter() for label in STRATA}, []
    for sample in samples:
        counts = totals[sample['stratum']]
        counts['sample_positions'] += 1
        if 'excluded' in sample:
            counts['excluded_' + sample['excluded']] += 1
            details.append(sample)
            continue
        key = sample['request']
        require(key in responses, 'missing snapshot response: ' + key)
        modes = {mode: mode_evidence(sample, mode, events[key], responses[key], budget)
                 for mode in (*MODES, 'endpoints_on')}
        for mode, evidence in modes.items():
            for boolean in ('selected_direct_pair', 'target_visible_in_gap_shortlist', 'aligned_direct_pair'):
                counts[mode + '_' + boolean] += evidence[boolean]
        shared, target = modes['shared'], modes['target']
        raw, retained = shared['capacity']['raw']['postings'], shared['capacity']['kept']['postings']
        target_retained = target['capacity']['kept']['postings']
        counts['shared_target_has_raw_postings'] += raw > 0
        counts['shared_target_capacity_truncated'] += raw > retained
        counts['target_mode_restores_target_postings'] += target_retained > retained
        counts['shared_target_completely_hidden_but_target_mode_keeps_postings'] += retained == 0 < target_retained
        recovered = target['selected_direct_pair'] and not shared['selected_direct_pair']
        counts['target_new_selected_direct_pair'] += recovered
        counts['target_new_selected_direct_pair_with_restored_target_postings'] += recovered and target_retained > retained
        lost = shared['selected_direct_pair'] and not target['selected_direct_pair']
        counts['target_lost_selected_direct_pair'] += lost
        classifications = {}
        for contrast in ('target', 'endpoints_on'):
            evidence = modes[contrast]
            classifications[contrast] = loss_evidence(shared, evidence)
            counts[contrast + '_direct_route_evidence_' + classifications[contrast]] += 1
            if contrast == 'endpoints_on':
                counts['endpoints_on_new_selected_direct_pair'] += evidence['selected_direct_pair'] and not shared['selected_direct_pair']
                counts['endpoints_on_lost_selected_direct_pair'] += shared['selected_direct_pair'] and not evidence['selected_direct_pair']
        details.append(dict(**sample, modes=modes, loss_trace_evidence=classifications))
    report = dict(strata={label: dict(counts) for label, counts in totals.items()},
        selection=json.loads((out / 'selection.json').read_text()), graph_payloads_unchanged=True,
        frozen_snapshot='Three natural posting modes reuse shared sparse primary, target library, shortlist rules and chain budget',
        endpoints_on='Separate natural full search+rescue with endpoints enabled on the same shared immutable library; sparse primary and resulting gaps may change',
        final_loss_contrast=protocol['contrast_coordinates'],
        capacity_fields='support is target posting count; rank is potential query-position x target-position anchors, not actual accepted hits; keys.support is retained key count',
        loss_evidence='A correct aligned CIGAR proves the direct pair; chain and rejection rectangles only show compatible trace evidence, not a proven unique causal route',
        interpretation=__doc__, counts='Sample positions, not independent events or whole-stratum totals; do not extrapolate as exhaustive attribution')
    dump(out / 'summary.json', report)
    dump(out / 'sample_details.json', details)
    print(json.dumps(report), flush=True)


def frozen_run(out):
    protocol = json.loads((out / 'protocol.json').read_text())
    experiment, dataset = pathlib.Path(protocol['experiment']), pathlib.Path(protocol['dataset'])
    binary = out / 'frozen/native'
    flags, threads = protocol['fixed_flags'], protocol['threads']
    def verify():
        require(sha(binary) == protocol['binary_sha256'], 'frozen binary changed')
        verify_files(out / 'frozen/source', protocol['analysis_sha256'], 'frozen analysis source')
        require(all(sha(path) == digest for path, digest in protocol['input_sha256'].items()),
                'frozen diagnostic inputs changed')
    verify()
    trace = out / 'trace_graph'
    command = [str(binary), '-i', str(dataset / 'input.list'), '-o', str(trace), *flags,
               '--rescue-postings', 'shared', '--trace-contigs', ','.join(map(str, range(protocol['record_count'])))]
    command = historical_search_command(command)
    result = measured(command, out / 'trace_build', environment('native', binary, threads),
                      protocol['timeout_seconds'], protocol['memory_gib'])
    require(result['status'] == 'success', 'shared trace build failed')
    payload = graph_payload(experiment / 'shared/graph')
    require(graph_payload(trace) == payload, 'tracing changes shared graph payload')
    dump(out / 'trace_equivalence.json', dict(identical=True, payload=payload))
    sampled = sampled_strata(experiment, pathlib.Path(protocol['truth']),
                             pathlib.Path(protocol['contrast_coordinates']), protocol['samples_per_stratum'])
    requests = make_requests(sampled, trace, dataset, out)
    print(json.dumps(dict(stage='requests_prepared', unique_requests=requests)), flush=True)
    replay = out / 'replay_graph'
    command = [str(binary), '-i', str(dataset / 'input.list'), '-o', str(replay), *flags,
               '--rescue-postings', 'shared', '--snapshot-probe', str(out / 'requests.tsv')]
    command = historical_search_command(command)
    result = measured(command, out / 'replay_build', environment('native', binary, threads),
                      protocol['timeout_seconds'], protocol['memory_gib'])
    require(result['status'] == 'success', 'read-only shared shadow replay failed')
    require(graph_payload(replay) == payload, 'shadow replay changes shared graph payload')
    dump(out / 'replay_equivalence.json', dict(identical=True, payload=payload))
    summarize(out)
    verify()
    dump(out / 'complete.json', dict(inputs_unchanged=True, frozen_sources_unchanged=True,
         graph_payloads_unchanged=True, production_acceptance_changed=False, sampled_requests=requests))


def self_test():
    delta_self_test()
    total, points = midpoint_samples([('a', 'b', [[0, 4, 1, 2], [10, 14, -1, 20]])], 4)
    require(total == 8 and points == [('a', 1, 'b', 3), ('a', 3, 'b', 5),
                                      ('a', 11, 'b', 9), ('a', 13, 'b', 7)], 'rank sampling differs')
    require(midpoint_samples([], 128) == (0, []), 'empty stratum differs')
    require(len(midpoint_samples([('a', 'b', [[0, 2, 1, 0]])], 128)[1]) == 2,
            'tiny stratum duplicated sample points')
    sample = dict(qpoint=3, rpoint=7, target=2)
    row = dict(mode='postings_target', block='2', qb='0', qe='8', rb='4', re='12',
               strand='+', cigar='8=', edits='.', support='4', rank='5')
    events = [dict(row, stage='rescue_attempt_aligned'),
              dict(row, stage='rescue_attempt_overlap_rejected'),
              dict(row, stage='rescue_capacity_kept', support='6', rank='18')]
    evidence = mode_evidence(sample, 'target', events, [], 8)
    require(evidence['aligned_direct_pair'] and evidence['overlap_rejected_direct_pair'] and
            not evidence['selected_direct_pair'] and evidence['capacity']['kept']['postings'] == 6,
            'trace evidence parsing differs')
    require(loss_evidence(dict(selected_direct_pair=True), evidence) ==
            'correct_direct_alignment_observed_rejected_by_overlap', 'loss evidence precedence differs')
    print('interval arithmetic, midpoint sampling and trace-evidence self-tests passed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', type=pathlib.Path)
    parser.add_argument('--output', type=pathlib.Path)
    parser.add_argument('--contrast-coordinates', type=pathlib.Path,
                        help='Final graph for the correct-pair-loss stratum; defaults to experiment/target/coordinates.json.gz')
    parser.add_argument('--samples', type=int, choices=(128, 256), default=128,
                        help='Predeclared midpoint samples per position-pair stratum')
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--memory-gib', type=float, default=16)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--frozen-run', type=pathlib.Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.frozen_run:
        frozen_run(args.frozen_run.resolve())
        return
    if args.experiment is None or args.output is None:
        parser.error('--experiment and --output are required')
    require(args.timeout > 0 and args.memory_gib > 0, 'resource limits must be positive')
    experiment, out = args.experiment.resolve(), args.output.resolve()
    require(not out.exists() and experiment not in out.parents, 'output exists or is inside frozen experiment')
    require((experiment / 'complete.json').is_file(), 'posting experiment is incomplete')
    spec = json.loads((experiment / 'protocol.json').read_text())
    dataset, truth = pathlib.Path(spec['dataset']), pathlib.Path(spec['truth'])
    contrast = (args.contrast_coordinates or experiment / 'target/coordinates.json.gz').resolve()
    flags = spec['fixed_flags']
    require(spec['record_count'] <= spec['batch'], 'current direct-alias audit requires one initial batch')
    require('--representative-consensus' in flags and '--no-representative-consensus' not in flags,
            'consensus must remain enabled')
    require('--rescue-postings' not in flags, 'fixed flags already contain a posting mode')
    meta = json.loads((dataset / 'dataset.json').read_text())
    inputs = [experiment / 'protocol.json', experiment / 'complete.json', experiment / 'pair_delta.json',
              dataset / 'dataset.json', dataset / 'aliases.json', pathlib.Path(meta['truth_maf']), truth, contrast]
    inputs += [pathlib.Path(path) for path in spec['input_sha256']]
    for mode in ('shared', 'target'):
        inputs += [experiment / mode / name for name in ('coordinates.json.gz', 'quality.json')]
    inputs += [experiment / 'shared/graph' / name for name in ('blocks.fa.gz', 'intervals.tsv.gz')]
    require(all(path.is_file() for path in inputs), 'missing diagnostic input')
    require(all(sha(path) == digest for path, digest in spec['input_sha256'].items()),
            'original experiment inputs changed')
    binary = experiment / 'frozen/candidate'
    require(sha(binary) == spec['binary_sha256']['candidate']['sha256'], 'candidate binary changed')
    out.mkdir(parents=True, exist_ok=False)
    frozen = out / 'frozen'
    frozen.mkdir()
    shutil.copy2(binary, frozen / 'native')
    require(sha(binary) == sha(frozen / 'native'), 'binary changed while copying')
    analysis = freeze_files(list(HERE.glob('*.py')), frozen / 'source', HERE)
    threads = int(flags[flags.index('-t') + 1])
    dump(out / 'protocol.json', dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        experiment=str(experiment), dataset=str(dataset), truth=str(truth), fixed_flags=flags,
        contrast_coordinates=str(contrast),
        record_count=spec['record_count'], threads=threads, samples_per_stratum=args.samples,
        sampling='Predeclared systematic midpoint ranks over each complete sorted stratum; no chosen bad record pair',
        dataset_role='Existing public ALF development/diagnostic data, not independent final validation',
        binary_sha256=sha(frozen / 'native'), analysis_sha256=analysis,
        construction_source_sha256=spec['source_sha256'],
        input_sha256={str(path): sha(path) for path in dict.fromkeys(inputs)},
        timeout_seconds=args.timeout, memory_gib=args.memory_gib,
        production_graph='shared policy; trace/replay payloads must match original shared graph',
        shadow_modes=[*MODES, 'endpoints_on'], acceptance_policy='Unchanged; all shadow alternatives discarded',
        interpretation=__doc__))
    result = measured([sys.executable, '-B', str(frozen / 'source' / pathlib.Path(__file__).name),
                       '--frozen-run', str(out)], out / 'driver_cost',
                      environment('external', frozen / 'native', threads), 3 * args.timeout, args.memory_gib)
    require(result['status'] == 'success', 'frozen snapshot audit failed; inspect driver_cost logs')
    verify_files(HERE, analysis, 'live imported analysis source')
    print((out / 'summary.json').read_text(), flush=True)


if __name__ == '__main__':
    main()
