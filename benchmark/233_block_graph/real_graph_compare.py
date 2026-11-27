"""Real-record graph structure, independent reconstruction, coordinate agreement.

No simulation, no accuracy truth: PanGraph is a comparator, not ground truth.
Only consensus-column relations encoded in each graph are compared. Insertions
relative to a representative/consensus are reconstructed but not implicitly
aligned to other insertions. Repeated copies retain all encoded correspondences.
Coordinates are original 0-based linear-record coordinates, independent of block
IDs, splitting, order, and representative orientation. Counts use interval runs,
not per-base pair expansion. Analysis time is separate from construction time.
"""
import argparse
import bisect
import collections
import csv
import gzip
import hashlib
import json
import pathlib
import random
import re
import statistics
import time

from external_benchmark import dump, fasta, rc, sha


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with pathlib.Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def expected_records(dataset):
    result = {r['name']: (int(r['length']), r['sha256']) for r in rows(dataset/'contigs.tsv')}
    require(len(result) == len(rows(dataset/'contigs.tsv')), 'duplicate expected record names')
    return result


def add_run(mapping, block, lo, hi, sign, offset):
    if lo == hi:
        return
    runs = mapping.setdefault(str(block), [])
    if runs and runs[-1][1] == lo and runs[-1][2:] == [sign, offset]:
        runs[-1][1] = hi
    else:
        runs.append([lo, hi, sign, offset])


def check_mapping(mapping, length):
    spans = []
    for runs in mapping.values():
        for lo, hi, sign, offset in runs:
            require(lo < hi and sign in (-1, 1), 'invalid mapping run')
            a, b = (lo+offset, hi+offset) if sign == 1 else (offset-hi+1, offset-lo+1)
            require(0 <= a < b <= length, 'mapping outside original sequence')
            spans.append((a, b))
    spans.sort()
    require(all(a[1] <= b[0] for a, b in zip(spans, spans[1:])), 'multiple columns for one input position')
    return sum(b-a for a, b in spans)


def structure(lengths, owners, visit_bases, visits, input_bases):
    lengths = list(lengths)
    total = sum(lengths)
    cumulative = 0
    for value in sorted(lengths, reverse=True):
        cumulative += value
        if 2*cumulative >= total:
            n50 = value
            break
    degrees = [mask.bit_count() for mask in owners]
    require(sum(visit_bases) == input_bases, 'block occurrence bases do not reconstruct total input length')
    return dict(blocks=len(lengths), consensus_bases=total,
                block_length_min=min(lengths), block_length_median=statistics.median(lengths),
                block_length_mean=total/len(lengths), block_length_n50=n50, block_length_max=max(lengths),
                blocks_below_100=sum(n < 100 for n in lengths), blocks_below_128=sum(n < 128 for n in lengths),
                private_blocks=sum(d == 1 for d in degrees), shared_blocks=sum(d >= 2 for d in degrees),
                shared_consensus_bases=sum(n for n, d in zip(lengths, degrees) if d >= 2),
                original_bases_in_shared_blocks=sum(n for n, d in zip(visit_bases, degrees) if d >= 2),
                original_bases_in_shared_blocks_fraction=sum(n for n, d in zip(visit_bases, degrees) if d >= 2)/input_bases,
                path_visits_total=sum(visits.values()), path_visits_median=statistics.median(visits.values()),
                path_visits_min=min(visits.values()), path_visits_max=max(visits.values()))


def native(graph, expected):
    contigs = rows(graph/'contigs.tsv')
    require(set(r['name'] for r in contigs) == set(expected) and len(contigs) == len(expected), 'native path set differs')
    names = {int(r['contig']): r['name'] for r in contigs}
    for r in contigs:
        require(int(r['length']) == expected[r['name']][0], 'native input length differs')
    lengths, parent_blocks, parent_cuts = [], collections.defaultdict(list), collections.defaultdict(lambda: [0])
    for header, sequence in fasta(graph/'blocks.fa.gz'):
        # external_benchmark.fasta retains the whole header.
        block, parent, span = header.split()
        lo, hi = map(int, span.split('=')[1].split(':'))
        p = parent.split('=')[1]
        require(int(block[1:]) == len(lengths) and parent_cuts[p][-1] == lo and hi-lo == len(sequence), 'invalid native blocks')
        parent_blocks[p].append(len(lengths))
        parent_cuts[p].append(hi)
        lengths.append(len(sequence))
    mappings = {name: {} for name in names.values()}
    owners, visit_bases = [0]*len(lengths), [0]*len(lengths)
    visits, positions = collections.Counter(), collections.Counter()
    fields = ['contig', 'start', 'end', 'parent', 'ref_start', 'ref_end', 'strand', 'cigar', 'edits']
    with gzip.open(graph/'intervals.tsv.gz', 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t', fieldnames=fields):
            contig = int(row['contig']); name = names[contig]
            start, end, rb, re_ = [int(row[k]) for k in ['start', 'end', 'ref_start', 'ref_end']]
            parent = row['parent']; cuts, ids = parent_cuts[parent], parent_blocks[parent]
            require(start == positions[name] and start < end and 0 <= rb < re_ <= cuts[-1], 'native interval outside path/parent')
            require(row['strand'] in ('+', '-'), 'invalid native strand')
            sign = 1 if row['strand'] == '+' else -1
            r, q, edits = rb, 0, 0
            touched = set()
            require(re.fullmatch(r'(?:[1-9][0-9]*[=XID])+', row['cigar']) is not None, 'invalid CIGAR')
            for count, op in re.findall(r'(\d+)([=XID])', row['cigar']):
                n = int(count)
                if op in '=X':
                    offset = start+q-r if sign == 1 else end-1-q+r
                    add_run(mappings[name], parent, r, r+n, sign, offset)
                    child = bisect.bisect_right(cuts, r)-1
                    cursor = r
                    while cursor < r+n:
                        stop = min(r+n, cuts[child+1]); block = ids[child]
                        visit_bases[block] += stop-cursor; touched.add(block)
                        cursor = stop; child += 1
                elif op == 'I':
                    # An insertion at ref_end belongs to the last covered child.
                    child = bisect.bisect_right(cuts, min(r, re_-1))-1
                    visit_bases[ids[child]] += n; touched.add(ids[child])
                if op != 'I': r += n
                if op != 'D': q += n
                if op in 'XI': edits += n
            require(r == re_ and q == end-start and edits == len('' if row['edits'] == '.' else row['edits']), 'native CIGAR consumption mismatch')
            for block in touched: owners[block] |= 1 << contig
            visits[name] += len(touched)
            positions[name] = end
    require(all(positions[n] == value[0] for n, value in expected.items()), 'missing native sequence coverage')
    m = {r['metric']: float(r['value']) for r in rows(graph/'metrics.tsv')}
    require(sum(visits.values()) == m['occurrences'], 'native path visit count differs from exporter')
    stats = structure(lengths, owners, visit_bases, visits, sum(v[0] for v in expected.values()))
    stats['consensus_mapped_original_bases'] = sum(check_mapping(mappings[n], length) for n, (length, _) in expected.items())
    stats['reconstruction'] = 'native --verify plus separate full independent audit; this extractor validates coordinates'
    return mappings, stats


def pangraph(graph_file, expected):
    with gzip.open(graph_file, 'rt') if str(graph_file).endswith('.gz') else open(graph_file) as f:
        graph = json.load(f)
    require({p['name'] for p in graph['paths'].values()} == set(expected) and len(graph['paths']) == len(expected), 'PanGraph path set differs')
    block_ids = {b: i for i, b in enumerate(graph['blocks'])}
    lengths = [len(b['consensus']) for b in graph['blocks'].values()]
    owners, visit_bases = [0]*len(lengths), [0]*len(lengths)
    mappings, visits = {}, collections.Counter()
    total_nodes = set()
    for ordinal, (path_id, path) in enumerate(graph['paths'].items()):
        require(not path['circular'], 'linear comparison cannot silently reinterpret circular paths')
        name = path['name']; mapping = {}; digest = hashlib.sha256(); position = 0
        for node_id in path['nodes']:
            node = graph['nodes'][str(node_id)]
            require(str(node['path_id']) == path_id and node_id not in total_nodes, 'invalid/repeated PanGraph node')
            total_nodes.add(node_id)
            start, end = node['position']
            require(start == position and end > start and node['strand'] in ('+', '-'), 'invalid PanGraph path interval')
            block_id = str(node['block_id']); block = graph['blocks'][block_id]
            edits = block['alignments'][str(node_id)]
            consensus = bytearray(block['consensus'].encode())
            substituted = set()
            for substitution in edits['subs']:
                pos, alt = substitution['pos'], substitution['alt']
                require(0 <= pos < len(consensus) and len(alt) == 1 and pos not in substituted, 'invalid substitution')
                substituted.add(pos); consensus[pos] = ord(alt)
            deletions = sorted((d['pos'], d['pos']+d['len']) for d in edits['dels'])
            require(all(0 <= lo < hi <= len(consensus) for lo, hi in deletions), 'invalid deletion')
            require(all(a[1] <= b[0] for a, b in zip(deletions, deletions[1:])), 'overlapping deletions')
            inserted = collections.defaultdict(bytearray)
            for insertion in edits['inss']:
                require(0 <= insertion['pos'] <= len(consensus), 'invalid insertion')
                inserted[insertion['pos']].extend(insertion['seq'].encode())
            boundaries = sorted({0, len(consensus), *inserted, *(x for d in deletions for x in d)})
            parts = []; q = 0; di = 0
            sign = 1 if node['strand'] == '+' else -1
            for i, lo in enumerate(boundaries):
                if lo in inserted:
                    parts.append(inserted[lo]); q += len(inserted[lo])
                if i+1 == len(boundaries): break
                hi = boundaries[i+1]
                while di < len(deletions) and deletions[di][1] <= lo: di += 1
                if di < len(deletions) and deletions[di][0] <= lo: continue
                parts.append(consensus[lo:hi])
                offset = start+q-lo if sign == 1 else end-1-q+lo
                add_run(mapping, block_id, lo, hi, sign, offset)
                q += hi-lo
            decoded = b''.join(parts).decode()
            require(q == end-start and len(decoded) == q, 'PanGraph edit length mismatch')
            if sign == -1: decoded = rc(decoded)
            digest.update(decoded.encode()); position = end
            index = block_ids[block_id]; owners[index] |= 1 << ordinal; visit_bases[index] += q
            visits[name] += 1
        require(position == path['tot_len'] and (position, digest.hexdigest()) == expected[name], 'PanGraph independent reconstruction differs: '+name)
        check_mapping(mapping, position); mappings[name] = mapping
    require(len(total_nodes) == len(graph['nodes']), 'unused PanGraph nodes')
    stats = structure(lengths, owners, visit_bases, visits, sum(v[0] for v in expected.values()))
    stats['consensus_mapped_original_bases'] = sum(check_mapping(mappings[n], length) for n, (length, _) in expected.items())
    stats['reconstruction'] = 'all original lengths and SHA256 digests, independently decoded from JSON edits'
    stats['independent_reconstruction_passed'] = True
    return mappings, stats


def relation_segments(first, second):
    """A segment [a0,a1,sign,offset] encodes b=sign*a+offset."""
    result = collections.defaultdict(list)
    for block in first.keys() & second.keys():
        aa, bb = sorted(first[block]), sorted(second[block])
        for lo, hi, sa, oa in aa:
            for rlo, rhi, sb, ob in bb:
                if rlo >= hi: break
                left, right = max(lo, rlo), min(hi, rhi)
                if left >= right: continue
                a0, a1 = (left+oa, right+oa) if sa == 1 else (oa-right+1, oa-left+1)
                sign = sa*sb; offset = ob-sign*oa
                result[(sign, offset)].append((a0, a1))
    segments = []
    for (sign, offset), intervals in result.items():
        merged = []
        for lo, hi in sorted(intervals):
            if merged and lo <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], hi)
            else: merged.append([lo, hi])
        segments.extend([lo, hi, sign, offset] for lo, hi in merged)
    return sorted(segments)


def intersection(left, right):
    """Exact base-coordinate pair intersection, including opposite-slope crossings."""
    count = 0; active = []; j = 0
    for lo, hi, sa, oa in left:
        while j < len(right) and right[j][0] < hi:
            active.append(right[j]); j += 1
        active = [r for r in active if r[1] > lo]
        for rlo, rhi, sb, ob in active:
            begin, end = max(lo, rlo), min(hi, rhi)
            if begin >= end: continue
            if sa == sb:
                if oa == ob: count += end-begin
            else:
                numerator, denominator = ob-oa, sa-sb
                if numerator % denominator == 0 and begin <= numerator//denominator < end:
                    count += 1
    return count


def make_pairs(names, seed=20261127):
    """Predeclared 100 pairs for 100 records, with every record represented."""
    names = sorted(names); n = len(names); rng = random.Random(seed)
    perm = list(range(n)); rng.shuffle(perm)
    selected = {tuple(sorted((perm[i], perm[(i+1) % n]))) for i in range(0, n, 2)}
    selected.discard((0, 0))
    pool = [(i, j) for i in range(n) for j in range(i+1, n) if (i, j) not in selected]
    rng.shuffle(pool)
    target = min(n, n*(n-1)//2)
    selected.update(pool[:max(0, target-len(selected))])
    return [[names[i], names[j]] for i, j in sorted(selected)]


def compare(reference, candidate, pairs):
    results = []
    for a, b in pairs:
        left = relation_segments(candidate[a], candidate[b])
        right = relation_segments(reference[a], reference[b])
        nl, nr = sum(hi-lo for lo, hi, _, _ in left), sum(hi-lo for lo, hi, _, _ in right)
        shared = intersection(left, right)
        require(shared <= min(nl, nr), 'intersection exceeds either set')
        results.append(dict(first=a, second=b, candidate_pairs=nl, pangraph_pairs=nr,
                            common_pairs=shared, candidate_only=nl-shared, pangraph_only=nr-shared))
    totals = {k: sum(r[k] for r in results) for k in ['candidate_pairs', 'pangraph_pairs', 'common_pairs', 'candidate_only', 'pangraph_only']}
    a, b, common = (totals[k] for k in ['candidate_pairs', 'pangraph_pairs', 'common_pairs'])
    totals.update(candidate_supported_fraction=common/a if a else None,
                  pangraph_covered_fraction=common/b if b else None,
                  jaccard=common/(a+b-common) if a+b-common else None,
                  dice=2*common/(a+b) if a+b else None)
    return dict(totals=totals, per_pair=results)


def extract(a):
    output = pathlib.Path(a.output); require(not output.exists(), 'refuse to overwrite extraction')
    graph, dataset = pathlib.Path(a.graph), pathlib.Path(a.dataset)
    started = time.monotonic(); expected = expected_records(dataset)
    mapping, stats = native(graph, expected) if a.tool == 'native' else pangraph(graph, expected)
    output.mkdir(parents=True)
    with gzip.open(output/'coordinates.json.gz', 'wt', compresslevel=1) as f:
        json.dump(mapping, f, separators=(',', ':'))
    stats.update(tool=a.tool, graph=str(graph.resolve()), records=len(expected), input_bases=sum(v[0] for v in expected.values()),
                 source_mapping_sha256=sha(dataset/'contigs.tsv'), analysis_seconds=time.monotonic()-started,
                 coordinate_adapter_sha256=sha(__file__), quality_truth=False)
    dump(output/'structure.json', stats)
    print(json.dumps(stats), flush=True)


def run_compare(a):
    output = pathlib.Path(a.output); require(not output.exists(), 'refuse to overwrite comparison')
    with gzip.open(pathlib.Path(a.reference)/'coordinates.json.gz', 'rt') as f: reference = json.load(f)
    reference_meta = json.loads((pathlib.Path(a.reference)/'structure.json').read_text())
    pairs = json.loads(pathlib.Path(a.pairs).read_text())
    output.mkdir(parents=True)
    results = {}
    for directory in a.candidates:
        path = pathlib.Path(directory)
        metadata = json.loads((path/'structure.json').read_text())
        require(metadata['source_mapping_sha256'] == reference_meta['source_mapping_sha256'], 'different source datasets')
        with gzip.open(path/'coordinates.json.gz', 'rt') as f: candidate = json.load(f)
        require(set(candidate) == set(reference), 'different input sequence names')
        result = compare(reference, candidate, pairs)
        results[path.name] = result['totals']; dump(output/(path.name+'.json'), result)
        print(path.name, json.dumps(result['totals']), flush=True)
        del candidate
    dump(output/'summary.json', dict(comparisons=results, record_pairs=len(pairs),
         interpretation='Cross-tool encoded-coordinate agreement only, NOT precision/recall or orthology truth.',
         insertions='Consensus insertion bases are reconstructed but not implicitly aligned between members.',
         repeat_policy='All encoded cross-record copy correspondences retained.',
         pairs_sha256=sha(a.pairs), adapter_sha256=sha(__file__)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    p = sub.add_parser('extract')
    p.add_argument('--tool', choices=['native', 'pangraph'], required=True)
    p.add_argument('--graph', required=True); p.add_argument('--dataset', required=True); p.add_argument('--output', required=True)
    p = sub.add_parser('pairs')
    p.add_argument('--dataset', required=True); p.add_argument('--output', required=True)
    p = sub.add_parser('compare')
    p.add_argument('--reference', required=True); p.add_argument('--candidates', nargs='+', required=True)
    p.add_argument('--pairs', required=True); p.add_argument('--output', required=True)
    a = parser.parse_args()
    if a.action == 'extract': extract(a)
    elif a.action == 'compare': run_compare(a)
    else:
        require(not pathlib.Path(a.output).exists(), 'refuse to overwrite pair selection')
        dump(pathlib.Path(a.output), make_pairs(expected_records(pathlib.Path(a.dataset))))
