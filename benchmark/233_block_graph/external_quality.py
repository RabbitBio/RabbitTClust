"""Independent original-coordinate evaluation of *encoded* graph relations.

Pangraph/native block consensus columns include substitutions. GFA node columns
encode identical shared bases only; alternative alleles are not implicitly
aligned. Report that distinction instead of equating GFA sharing with all
biological homology. Ancestral-family truth is not copy-resolved orthology.
"""
import argparse
import collections
import csv
import gzip
import importlib.util
import itertools
import json
import pathlib

from external_benchmark import dump, fasta, rc


def pangraph(path, include_columns=True):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        graph = json.load(f)
    sequences, columns, visits = {}, collections.defaultdict(list), collections.Counter()
    for path_id, route in graph['paths'].items():
        if route['circular']:
            raise ValueError('only linear input is supported by this evaluator')
        name = route['name']
        if name in sequences:
            raise ValueError('duplicate path name')
        parts, start = [], 0
        for node_id in route['nodes']:
            node = graph['nodes'][str(node_id)]
            block = graph['blocks'][str(node['block_id'])]
            lo, hi = node['position']
            assert lo == start and str(node['path_id']) == path_id
            edits = block['alignments'][str(node_id)]
            consensus = block['consensus']
            subs = {s['pos']: s['alt'] for s in edits['subs']}
            deleted = set()
            for deletion in edits['dels']:
                deleted.update(range(deletion['pos'], deletion['pos'] + deletion['len']))
            inserted = collections.defaultdict(str)
            for insertion in edits['inss']:
                inserted[insertion['pos']] += insertion['seq']
            bases, positions = [], []
            for r in range(len(consensus) + 1):
                ins = inserted[r]
                bases.extend(ins)
                positions.extend([None] * len(ins))
                if r < len(consensus) and r not in deleted:
                    bases.append(subs.get(r, consensus[r]))
                    positions.append((node['block_id'], r))
            decoded = ''.join(bases)
            assert len(decoded) == hi - lo
            if node['strand'] == '-':
                decoded, positions = rc(decoded), positions[::-1]
            elif node['strand'] != '+':
                raise ValueError('invalid strand')
            if include_columns:
                for q, column in enumerate(positions):
                    if column is not None:
                        columns[column].append((name, lo + q))
            parts.append(decoded)
            visits[name] += 1
            start = hi
        sequence = ''.join(parts)
        assert len(sequence) == route['tot_len']
        sequences[name] = sequence
    return sequences, columns, dict(blocks=len(graph['blocks']), path_visits=dict(visits))


def gfa(path, include_columns=True):
    segments, paths, edges = {}, {}, set()
    with open(path) as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'S':
                if fields[1] in segments or fields[2] == '*':
                    raise ValueError('duplicate or sequence-free segment')
                segments[fields[1]] = fields[2]
            elif fields[0] == 'P':
                if fields[1] in paths or fields[3] not in ('*', '0M') and any(x != '0M' for x in fields[3].split(',')):
                    raise ValueError('duplicate path or nonzero overlap')
                paths[fields[1]] = fields[2].split(',')
            elif fields[0] == 'L':
                _, left, ls, right, rs, overlap = fields[:6]
                if ls not in '+-' or rs not in '+-' or overlap not in ('0M', '*'):
                    raise ValueError('unsupported GFA link overlap or orientation')
                flip = {'+': '-', '-': '+'}
                edges.add((left + ls, right + rs))
                edges.add((right + flip[rs], left + flip[ls]))
            elif fields[0] == 'W':
                raise ValueError('W paths require an explicit coordinate adapter; do not silently ignore')
    if not paths:
        raise ValueError('no GFA P paths')
    sequences, columns, visits = {}, collections.defaultdict(list), {}
    for name, nodes in paths.items():
        parts, offset = [], 0
        if any((left, right) not in edges for left, right in zip(nodes, nodes[1:])):
            raise ValueError('GFA path is inconsistent with graph links')
        for step in nodes:
            node, orientation = step[:-1], step[-1]
            sequence = segments[node]
            if orientation not in '+-':
                raise ValueError('invalid GFA step orientation')
            if include_columns:
                for r in range(len(sequence)):
                    q = r if orientation == '+' else len(sequence) - 1 - r
                    columns[(node, r)].append((name, offset + q))
            parts.append(sequence if orientation == '+' else rc(sequence))
            offset += len(sequence)
        sequences[name] = ''.join(parts)
        visits[name] = len(nodes)
    return sequences, columns, dict(blocks=len(segments), path_visits=visits)


def native(path, names):
    module_path = pathlib.Path(__file__).resolve().parents[2] / 'tests' / 'block_graph_integration.py'
    spec = importlib.util.spec_from_file_location('native_decoder', module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sequences, columns, occurrences = module.read_graph(path)
    return ({names[g]: sequence for g, sequence in sequences.items()},
            {key: [(names[g], p) for g, p in positions] for key, positions in columns.items()},
            dict(blocks=len({r['block'] for r in occurrences}),
                 path_visits=dict(collections.Counter(names[int(r['contig'])] for r in occurrences))))


def maf(path, expected):
    """Strict standard MAF projection; reject malformed/padded nonstandard rows.

    Never guess away N padding or re-align a broken export to the known truth.
    Each row must match its declared source coordinates before it can be scored.
    """
    columns, seen = collections.defaultdict(list), set()
    block, width = -1, None
    with open(path) as f:
        for line in f:
            fields = line.split()
            if not fields or fields[0].startswith('#'):
                continue
            if fields[0] == 'a':
                block += 1
                width = None
            elif fields[0] == 's':
                if block < 0 or len(fields) != 7:
                    raise ValueError('invalid MAF row')
                _, name, start, size, strand, length, text = fields
                start, size, length = int(start), int(size), int(length)
                if name not in expected or length != len(expected[name]) or strand not in '+-':
                    raise ValueError('MAF source metadata mismatch')
                if start < 0 or size < 0 or start + size > length:
                    raise ValueError('MAF coordinates out of range')
                ungapped = text.replace('-', '').upper()
                original = expected[name] if strand == '+' else rc(expected[name])
                if len(ungapped) != size or ungapped != original[start:start + size]:
                    raise ValueError(f'MAF sequence/coordinate mismatch: block={block}, name={name}, '
                                     f'start={start}, declared_size={size}, ungapped_size={len(ungapped)}')
                if width is not None and len(text) != width:
                    raise ValueError('MAF rows have unequal column widths')
                width = len(text)
                q = 0
                for col, base in enumerate(text):
                    if base != '-':
                        position = start + q if strand == '+' else length - 1 - start - q
                        if (name, position) in seen:
                            raise ValueError('MAF covers an input base more than once')
                        seen.add((name, position))
                        columns[(block, col)].append((name, position))
                        q += 1
    if len(seen) != sum(map(len, expected.values())):
        raise ValueError('MAF does not cover all input bases')
    return columns


def score(columns, names, truth):
    """Exact pair counts without expanding pairs (each input base has one column).

    For a column with assembly multiplicities n_i, cross-assembly pairs are
    ((sum n_i)^2 - sum n_i^2)/2. Applying the same identity within ancestral
    coordinate groups gives the exact true-positive count. Rejecting duplicate
    input positions makes columns disjoint, so no pair-set intersection is needed.
    """
    ids = {name: i for i, name in enumerate(names)}
    # PanSN sample ownership, not graph-path count, defines an assembly.
    owners = [name.split('#')[0] for name in names]
    true_columns = collections.defaultdict(collections.Counter)
    for g, mapping in enumerate(truth):
        for ancestral in mapping:
            true_columns[tuple(ancestral)][owners[g]] += 1
    def pair_count(counts):
        return (sum(counts.values()) ** 2 - sum(n * n for n in counts.values())) // 2
    family_true, family_correct = collections.Counter(), collections.Counter()
    for ancestral, counts in true_columns.items():
        family_true[ancestral[0]] += pair_count(counts)
    expected = sum(family_true.values())
    del true_columns
    used = set()
    predicted = correct = 0
    examples, preview_budget = set(), 10000
    for positions in columns.values():
        positions = [(ids[name], p) for name, p in positions]
        ancestral_counts = collections.defaultdict(collections.Counter)
        owner_counts = collections.Counter()
        for g, p in positions:
            if not 0 <= p < len(truth[g]):
                raise ValueError('prediction outside input coordinate range')
            if (g, p) in used:
                raise ValueError('an input base appears in multiple graph columns')
            used.add((g, p))
            owner_counts[owners[g]] += 1
            ancestral_counts[tuple(truth[g][p])][owners[g]] += 1
        column_pairs = pair_count(owner_counts)
        column_correct = 0
        for ancestral, counts in ancestral_counts.items():
            count = pair_count(counts)
            column_correct += count
            family_correct[ancestral[0]] += count
        predicted += column_pairs
        correct += column_correct
        # Illustrative errors only: a fixed global preview budget cannot turn a
        # heavily collapsed repeat into a quadratic diagnostic task.
        if column_pairs > column_correct and len(examples) < 10 and preview_budget:
            for (g, p), (h, q) in itertools.combinations(positions, 2):
                preview_budget -= 1
                if owners[g] != owners[h] and tuple(truth[g][p]) != tuple(truth[h][q]):
                    examples.add(tuple(sorted(((g, p), (h, q)))))
                if len(examples) == 10 or not preview_budget:
                    break
    precision = correct / predicted if predicted else 0
    recall = correct / expected if expected else 0
    # Per-family cross-assembly pair recovery reveals whether core sequence masks
    # the novel shared X element. Identical X copies intentionally share ancestry.
    family = {}
    for label, count in sorted(family_true.items()):
        family[label] = dict(true_pairs=count, correct_pairs=family_correct[label],
                             recall=family_correct[label] / count if count else None)
    return dict(precision=precision, recall=recall,
                f1=2 * precision * recall / (precision + recall) if precision + recall else 0,
                true_pairs=expected, predicted_pairs=predicted, correct_pairs=correct,
                wrong_pairs=predicted - correct, family=family,
                wrong_pair_examples=[list(p) for p in sorted(examples)],
                truth_semantics='cross-assembly ancestral-family coordinates; duplicate copies are co-homologous, not copy-resolved orthology')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tool', choices=['native', 'pangraph', 'pggb'], required=True)
    p.add_argument('--graph', required=True)
    p.add_argument('--dataset', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--maf', help='For PGGB, validate and score the POA MAF instead of GFA sharing')
    a = p.parse_args()
    out, dataset, graph = pathlib.Path(a.output), pathlib.Path(a.dataset), pathlib.Path(a.graph)
    if out.exists():
        raise FileExistsError(out)
    # This base-resolution evaluator is deliberately limited to small truth sets.
    meta = json.loads((dataset / 'dataset.json').read_text())
    if meta['bases'] > 2_000_000:
        raise ValueError('quality evaluator limited to small truth fixtures')
    expected = dict(fasta(dataset / 'input.fa'))
    with (dataset / 'contigs.tsv').open() as f:
        names = [r['name'] for r in csv.DictReader(f, delimiter='\t')]
    if a.tool == 'native':
        sequences, columns, summary = native(graph, names)
    else:
        sequences, columns, summary = (pangraph if a.tool == 'pangraph' else gfa)(graph)
    if sequences != expected:
        raise ValueError('independent reconstruction differs from input FASTA')
    if a.maf:
        if a.tool != 'pggb':
            raise ValueError('--maf applies only to PGGB')
        columns = maf(a.maf, expected)
    truth = json.loads((dataset / 'truth.json').read_text())
    result = dict(tool=a.tool, reconstructed=True, contigs=len(sequences), bases=sum(map(len, sequences.values())),
                  relation='validated POA MAF alignment columns' if a.maf else
                  'identical shared GFA node bases; alternative alleles are not aligned here' if a.tool == 'pggb'
                  else 'block consensus columns, including substitutions; insertions have no implied column',
                  **summary, **score(columns, names, truth))
    dump(out, result)
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
