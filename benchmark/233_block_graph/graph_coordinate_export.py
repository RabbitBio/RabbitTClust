"""Strict GFA1 / cached block-column projection for the real-data comparison.

Binary runs retain original coordinates and strand. No pairwise realignment or
cross-allele inference is performed. The downstream comparator retains only
identical A/C/G/T position pairs, equally for block graphs and sequence graphs.
"""
import argparse
import collections
import gzip
import hashlib
import json
import pathlib
import struct
import time

from external_benchmark import dump, fasta, rc, sha
from real_graph_compare import check_mapping, require, structure

MAGIC = b'BGCRUN01'
U64 = struct.Struct('<Q')
RUN = struct.Struct('<qqqq')
NORMALIZE = str.maketrans('RYSWKMBDHV', 'N'*10)


def header(out, count):
    out.write(MAGIC)
    out.write(U64.pack(count))


def record(out, name, length, runs):
    encoded = name.encode()
    out.write(U64.pack(len(encoded)))
    out.write(encoded)
    out.write(U64.pack(length))
    out.write(U64.pack(len(runs)))
    for run in runs:
        out.write(RUN.pack(*run))


def cached(path, sequences, output):
    with gzip.open(path, 'rt') as f:
        maps = json.load(f)
    require(set(maps) == set(sequences), 'cached coordinate path set mismatch')
    lengths = collections.defaultdict(int)
    for mapping in maps.values():
        for block, runs in mapping.items():
            lengths[block] = max(lengths[block], max(r[1] for r in runs))
    starts, pos = {}, 0
    for block, length in sorted(lengths.items()):
        starts[block] = pos
        pos += length
    total = mapped = 0
    with output.open('wb') as out:
        header(out, len(maps))
        for name, seq in sequences.items():
            mapping = maps[name]
            mapped += check_mapping(mapping, len(seq))
            runs = [(lo+starts[b], hi+starts[b], sign, offset-sign*starts[b])
                    for b, rr in mapping.items() for lo, hi, sign, offset in rr]
            record(out, name, len(seq), runs)
            total += len(runs)
    return dict(type='cached independently audited block columns', runs=total,
                mapped_bases=mapped, column_space=pos,
                note='Substitutions included here; identical-ACGT filtering occurs during comparison. Unaligned insertions are not inferred.')


def gfa(path, sequences, output):
    nodes, seqs, starts, owners, visit_bases, edges = {}, [], [], [], [], set()
    column = 0
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            x = line.rstrip('\n').split('\t')
            if x[0] == 'S':
                require(len(x) >= 3 and x[1] not in nodes and x[2] != '*', 'invalid GFA segment')
                seq = x[2].upper()
                require(seq and set(seq) <= set('ACGTRYSWKMBDHVN'), 'unsupported GFA sequence alphabet')
                nodes[x[1]] = len(seqs)
                starts.append(column)
                seqs.append(seq)
                column += len(seq)
                owners.append(0)
                visit_bases.append(0)
            elif x[0] == 'W':
                raise ValueError('GFA W paths need an explicit adapter; never silently ignore')
            elif x[0] not in ('H', 'L', 'P', ''):
                raise ValueError('unsupported GFA record: '+x[0])
    def step(s):
        require(s and s[-1] in '+-' and s[:-1] in nodes, 'invalid GFA path step')
        return 2*nodes[s[:-1]] + (s[-1] == '-')
    with opener(path, 'rt') as f:
        for line in f:
            x = line.rstrip('\n').split('\t')
            if x[0] == 'L':
                require(len(x) >= 6 and x[5] == '0M', 'nonzero/unknown GFA link overlap')
                a, b = step(x[1]+x[2]), step(x[3]+x[4])
                edges.add((a, b))
                edges.add((b ^ 1, a ^ 1))
    seen, visits, audits = set(), {}, []
    total_runs = 0
    with output.open('wb') as out, opener(path, 'rt') as f:
        header(out, len(sequences))
        for line in f:
            x = line.rstrip('\n').split('\t')
            if x[0] != 'P':
                continue
            require(len(x) >= 4 and x[1] in sequences and x[1] not in seen, 'unexpected/duplicate GFA path')
            name = x[1]
            require(x[3] == '*' or all(y == '0M' for y in x[3].split(',')), 'nonzero path overlap')
            steps = [step(s) for s in x[2].split(',')]
            require(all((a, b) in edges for a, b in zip(steps, steps[1:])), 'path edge missing from GFA')
            ordinal = len(seen)
            seen.add(name)
            runs, parts, pos = [], [], 0
            for value in steps:
                node, reverse = value//2, value % 2
                seq, lo = seqs[node], starts[node]
                length = len(seq)
                sign = -1 if reverse else 1
                offset = pos+length-1+lo if reverse else pos-lo
                runs.append((lo, lo+length, sign, offset))
                parts.append(rc(seq) if reverse else seq)
                owners[node] |= 1 << ordinal
                visit_bases[node] += length
                pos += length
            actual = ''.join(parts)
            expected = sequences[name]
            exact = actual == expected
            normalized = actual == expected.translate(NORMALIZE)
            require(exact or normalized, 'GFA reconstruction differs beyond IUPAC-to-N normalization: '+name)
            require(pos == len(expected), 'GFA reconstructed length differs')
            audits.append(dict(name=name, length=pos, exact=exact, iupac_to_n=normalized,
                original_sha256=hashlib.sha256(expected.encode()).hexdigest(),
                reconstructed_sha256=hashlib.sha256(actual.encode()).hexdigest()))
            visits[name] = len(steps)
            record(out, name, pos, runs)
            total_runs += len(runs)
    require(seen == set(sequences), 'missing GFA paths')
    stats = structure([len(s) for s in seqs], owners, visit_bases, visits,
                      sum(map(len, sequences.values())))
    stats.update(type='GFA1 node-offset sharing', column_space=column, runs=total_runs,
        unvisited_segments=sum(o == 0 for o in owners),
        exact_reconstruction_paths=sum(a['exact'] for a in audits),
        normalized_reconstruction_paths=sum(a['iupac_to_n'] for a in audits),
        reconstructed_paths=len(audits), reconstruction=audits)
    return stats


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input-fasta', required=True, type=pathlib.Path)
    p.add_argument('--graph', required=True, type=pathlib.Path)
    p.add_argument('--kind', choices=['gfa', 'cached'], required=True)
    p.add_argument('--output', required=True, type=pathlib.Path)
    a = p.parse_args()
    require(not a.output.exists(), 'refuse to overwrite coordinate export')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    seqs = dict(fasta(a.input_fasta))
    stats = (gfa if a.kind == 'gfa' else cached)(a.graph, seqs, a.output)
    stats.update(source=str(a.graph.resolve()), source_sha256=sha(a.graph),
                 input_sha256=sha(a.input_fasta), elapsed_seconds=time.monotonic()-start,
                 binary_sha256=sha(a.output), binary_bytes=a.output.stat().st_size)
    dump(a.output.with_suffix('.json'), stats)
    print(json.dumps({k:v for k,v in stats.items() if k != 'reconstruction'}), flush=True)


if __name__ == '__main__':
    main()
