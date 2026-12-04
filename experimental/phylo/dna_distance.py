"""Exact pairwise-deletion p-distances from an established DNA alignment.

ACGT bases use two bit planes and a validity plane. Joint validity is an AND;
differences are the OR of the two XOR planes, masked by joint validity. Integer
popcounts count columns in blocks without changing nucleotide distance rules.

No taxonomy, markers, search, calibration, or missing-distance imputation is
used here. Input must already be projected onto alignment columns, NOT A2M.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np


def read_alignment(path):
    labels, sequences = [], []
    name, parts = None, []
    with Path(path).open() as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    labels.append(name)
                    sequences.append(''.join(parts))
                fields = line[1:].split()
                if not fields:
                    raise ValueError('Empty FASTA identifier')
                name, parts = fields[0], []
            elif name is None:
                raise ValueError('Sequence before FASTA identifier')
            else:
                parts.append(line)
    if name is not None:
        labels.append(name)
        sequences.append(''.join(parts))
    if not labels or len(set(labels)) != len(labels):
        raise ValueError('Empty alignment or duplicate FASTA identifiers')
    return labels, sequences


def _bits(mask):
    return int.from_bytes(np.packbits(mask, bitorder='little').tobytes(), 'little')


def encode_alignment(sequences):
    """Collapse EXACTLY equivalent distance evidence, not similar sequences."""
    if not sequences:
        raise ValueError('Empty alignment')
    width = len(sequences[0])
    if not width or width > np.iinfo(np.uint32).max or any(len(s) != width for s in sequences):
        raise ValueError('Nonempty equal-length sequences of uint32-countable width required')
    allowed = set('ACGTRYSWKMBDHVN-?.')
    patterns, lookup, inverse = [], {}, []
    for sequence in sequences:
        if not sequence.isascii():
            raise ValueError('Non-ASCII character in DNA alignment')
        sequence = sequence.upper()
        if set(sequence) - allowed:
            raise ValueError('Non-nucleotide character in DNA alignment')
        row = np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)
        a, c, g, t = (row == base for base in b'ACGT')
        pattern = (_bits(a | c | g | t), _bits(c | t), _bits(g | t))
        index = lookup.get(pattern)
        if index is None:
            index = len(patterns)
            lookup[pattern] = index
            patterns.append(pattern)
        inverse.append(index)
    return patterns, np.asarray(inverse, dtype=np.intp), width


def count_patterns(patterns):
    size = len(patterns)
    observed = np.zeros((size, size), dtype=np.uint32)
    mismatch = np.zeros_like(observed)
    for i, (vi, li, hi) in enumerate(patterns):
        observed[i, i] = vi.bit_count()
        for j in range(i):
            vj, lj, hj = patterns[j]
            joint = vi & vj
            n = joint.bit_count()
            m = (((li ^ lj) | (hi ^ hj)) & joint).bit_count()
            observed[i, j] = observed[j, i] = n
            mismatch[i, j] = mismatch[j, i] = m
    return mismatch, observed


def from_counts(mismatch, observed):
    if mismatch.shape != observed.shape or observed.ndim != 2 or observed.shape[0] != observed.shape[1]:
        raise ValueError('Square count matrices required')
    if not np.isfinite(mismatch).all() or not np.isfinite(observed).all() or (mismatch < 0).any() or (observed < 0).any():
        raise ValueError('Finite nonnegative counts required')
    if (mismatch > observed).any():
        raise ValueError('Mismatches cannot exceed comparable columns')
    distances = np.full(observed.shape, np.nan, dtype=np.float64)
    np.divide(mismatch, observed, out=distances, where=observed > 0)
    # Undefined OFF-diagonal pairs stay NaN, including duplicate all-missing rows.
    np.fill_diagonal(distances, 0)
    return distances


def pairwise_p_distance(sequences):
    started = time.perf_counter()
    patterns, inverse, width = encode_alignment(sequences)
    encoded = time.perf_counter()
    compact_m, compact_n = count_patterns(patterns)
    counted = time.perf_counter()
    mismatch = compact_m[np.ix_(inverse, inverse)]
    observed = compact_n[np.ix_(inverse, inverse)]
    distances = from_counts(mismatch, observed)
    finished = time.perf_counter()
    metadata = dict(samples=len(sequences), columns=width, unique_evidence_patterns=len(patterns),
        encoding_seconds=encoded-started, counting_seconds=counted-encoded,
        expansion_and_division_seconds=finished-counted, seconds=finished-started,
        missing_pairs=int(np.isnan(distances).sum()//2),
        rule='Only jointly observed ACGT columns; constants included; no overlap => NaN off diagonal',
        exact_evidence_deduplication=True)
    return distances, mismatch, observed, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('alignment', type=Path)
    parser.add_argument('output', type=Path, help='New directory; observed distances only, no imputation')
    args = parser.parse_args()
    started = time.perf_counter()
    labels, sequences = read_alignment(args.alignment)
    input_seconds = time.perf_counter()-started
    distances, mismatch, observed, metadata = pairwise_p_distance(sequences)
    args.output.mkdir(parents=True, exist_ok=False)
    np.save(args.output / 'raw_observed.npy', distances, allow_pickle=False)
    np.save(args.output / 'mismatches.npy', mismatch, allow_pickle=False)
    np.save(args.output / 'overlap_bases.npy', observed, allow_pickle=False)
    (args.output / 'labels.txt').write_text('\n'.join(labels)+'\n')
    metadata.update(input_seconds=input_seconds, total_seconds=time.perf_counter()-started,
                    timing='From saved aligned DNA, not genome FASTA-to-tree')
    (args.output / 'metrics.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(json.dumps(metadata))


if __name__ == '__main__':
    main()
