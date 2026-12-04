"""Conservative CDS phase masks for fixed nucleotide-profile coordinates.

Reference CDS FASTAs are already in coding orientation. Phases are counted in
that orientation BEFORE removing alignment gaps and HMM insert columns. A
profile column is mappable only when all observed reference phases agree and
at least two complete reference CDSs support it. No taxonomy, tree, variable-
site filter, or target score is used. Conflicting columns remain unassigned.

These masks describe reference CDS coordinates; they do not certify that an
arbitrary query sequence is free of frameshifts or alignment errors.
"""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from dna_distance import read_alignment


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def cds_coordinates(location):
    """Return zero-based genomic coordinates in CDS 5'-to-3' order.

    Only complete ranges, join, and complement are supported. In particular,
    uncertain/partial locations must not silently supply a phase.
    """
    location = location.replace(' ', '')
    if location.startswith('complement(') and location.endswith(')'):
        return cds_coordinates(location[11:-1])[::-1]
    if location.startswith('join(') and location.endswith(')'):
        inner = location[5:-1]
        fields, begin, depth = [], 0, 0
        for i, c in enumerate(inner):
            depth += (c == '(') - (c == ')')
            if depth < 0:
                raise ValueError('Unbalanced CDS location')
            if c == ',' and depth == 0:
                fields.append(inner[begin:i]); begin = i + 1
        if depth:
            raise ValueError('Unbalanced CDS location')
        fields.append(inner[begin:])
        answer = [x for f in fields for x in cds_coordinates(f)]
        if len(answer) != len(set(answer)):
            raise ValueError('Overlapping CDS segments')
        return answer
    match = re.fullmatch(r'(\d+)\.\.(\d+)', location)
    if match is None:
        raise ValueError('Unsupported or partial CDS location: ' + location)
    start, end = map(int, match.groups())
    if start < 1 or end < start:
        raise ValueError('Invalid CDS interval')
    return list(range(start - 1, end))


def validate_cds(header, sequence):
    fields = dict(re.findall(r'\[([^=\]]+)=([^\]]*)\]', header))
    if fields.get('gbkey') != 'CDS' or fields.get('codon_start', '1') != '1':
        raise ValueError('Complete CDS with codon_start=1 required')
    for key in ('partial', 'pseudo', 'exception', 'transl_except', 'ribosomal_slippage'):
        if key in fields and fields[key].lower() not in ('false', 'no', '0'):
            raise ValueError('Unsupported CDS qualifier: ' + key)
    sequence = sequence.upper()
    if not sequence or set(sequence) - set('ACGT') or len(sequence) % 3:
        raise ValueError('Complete unambiguous triplet-length CDS required')
    coordinates = cds_coordinates(fields.get('location', ''))
    if len(coordinates) != len(sequence):
        raise ValueError('CDS annotation length differs from reference sequence')
    return coordinates


def hmm_map(path):
    """HMMER3 DNA state -> original reference MSA column (zero-based)."""
    headers, columns, in_model = {}, [], False
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == 'HMM':
            if fields[1:] != list('ACGT'):
                raise ValueError('DNA HMM alphabet required')
            in_model = True
        elif not in_model and len(fields) >= 2:
            headers[fields[0]] = fields[1]
        elif in_model and fields[0].isdigit():
            # State index, four DNA emission scores, original MSA map index,
            # then consensus/RF/MM/CS annotations in HMMER3/f.
            if len(fields) != 10 or int(fields[0]) != len(columns) + 1:
                raise ValueError('Malformed HMMER3 DNA match-state row')
            columns.append(int(fields[5]) - 1)
    if headers.get('MAP') != 'yes' or headers.get('ALPH') != 'DNA':
        raise ValueError('DNA HMM with original alignment MAP required')
    if not columns or len(columns) != int(headers.get('LENG', '0')):
        raise ValueError('HMM length/map mismatch')
    if columns[0] < 0 or any(b <= a for a, b in zip(columns, columns[1:])):
        raise ValueError('HMM map must be strictly increasing')
    return np.asarray(columns, dtype=np.int64)


def aligned_phases(aligned, reference):
    aligned, reference = aligned.upper(), reference.upper()
    if aligned.replace('-', '').replace('.', '') != reference:
        raise ValueError('Reference MSA changed the oriented CDS sequence')
    phase, pos = np.zeros(len(aligned), dtype=np.uint8), 0
    for j, c in enumerate(aligned):
        if c not in '-.':
            phase[j] = pos % 3 + 1
            pos += 1
    return phase


def unanimous_phases(rows, minimum_references=2):
    rows = np.asarray(rows, dtype=np.uint8)
    if rows.ndim != 2 or minimum_references < 2 or (rows > 3).any():
        raise ValueError('Phase rows 0..3 and at least two references required')
    votes = np.stack([(rows == k).sum(axis=0) for k in (1, 2, 3)], axis=1)
    good = ((votes > 0).sum(axis=1) == 1) & (votes.sum(axis=1) >= minimum_references)
    return np.where(good, votes.argmax(axis=1) + 1, 0).astype(np.uint8), votes


def library_phases(library):
    library = Path(library)
    profiles = json.loads((library / 'profiles.json').read_text())['profiles']
    references = json.loads((library / 'references.json').read_text())['references']
    metadata = {(r['accession'], g): v for r in references for g, v in r.get('selected', {}).items()}
    output, details, offset = [], [], 0
    for profile in profiles:
        gene = profile['gene']
        raw = library / 'reference_dna' / (gene + '.fna')
        alignment = library / 'alignments' / (gene + '.afa')
        model = library / 'profiles' / (gene + '.hmm')
        for path, key in ((raw, 'reference_fasta_sha256'), (alignment, 'alignment_sha256'), (model, 'hmm_sha256')):
            if digest(path) != profile[key]:
                raise ValueError('Changed library source: ' + str(path))
        ids, sequences = read_alignment(raw)
        sources = dict(zip(ids, sequences))
        aligned_ids, aligned = read_alignment(alignment)
        if set(ids) != set(aligned_ids) or len({len(s) for s in aligned}) != 1:
            raise ValueError('Reference alignment membership/width mismatch')
        mapping = hmm_map(model)
        if len(mapping) != profile['columns'] or mapping[-1] >= len(aligned[0]):
            raise ValueError('Profile columns do not match original reference alignment')
        rows, reversed_cds = [], 0
        for name, sequence in zip(aligned_ids, aligned):
            record = metadata[name, gene]
            coordinates = validate_cds(record['header'], sources[name])
            if len(coordinates) != record['length']:
                raise ValueError('Reference CDS provenance length mismatch')
            reversed_cds += coordinates[0] > coordinates[-1]
            rows.append(aligned_phases(sequence, sources[name])[mapping])
        phase, votes = unanimous_phases(rows)
        details.append(dict(gene=gene, start=offset, stop=offset+len(phase), references=len(rows),
            reverse_reference_cds=reversed_cds, mappable=int((phase > 0).sum()),
            phase12=int(((phase == 1) | (phase == 2)).sum()), phase3=int((phase == 3).sum()),
            conflicting=int(((votes > 0).sum(axis=1) > 1).sum()),
            insufficient_reference_support=int((votes.sum(axis=1) < 2).sum()),
            original_msa_columns_0based=mapping.tolist(), votes=votes.tolist()))
        output.append(phase); offset += len(phase)
    return np.concatenate(output), details


def matched_random_mask(phase, observations, markers, seed):
    """Sample per marker AND exact column observed-ACGT count, without replacement.

    Includes constant sites and permits overlap with the phase12 selection.
    Conditioning on exact missingness can force some selections; report that
    overlap instead of secretly excluding phase12 columns from the control.
    """
    phase, observations = np.asarray(phase), np.asarray(observations)
    if phase.ndim != 1 or phase.shape != observations.shape or not np.isin(phase, [0,1,2,3]).all():
        raise ValueError('Matching phase and observation vectors required')
    if not np.isfinite(observations).all() or (observations < 0).any():
        raise ValueError('Nonnegative finite observation counts required')
    selected, covered = np.zeros(len(phase), dtype=bool), np.zeros(len(phase), dtype=bool)
    rng = np.random.default_rng(seed)
    for marker in markers:
        begin, end = marker['start'], marker['stop']
        if not (0 <= begin < end <= len(phase)) or covered[begin:end].any():
            raise ValueError('Disjoint valid marker ranges required')
        covered[begin:end] = True
        bins = defaultdict(list)
        for j in range(begin, end):
            if phase[j]: bins[int(observations[j])].append(j)
        for key in sorted(bins):
            choices = np.asarray(bins[key], dtype=np.int64)
            count = int(np.isin(phase[choices], [1, 2]).sum())
            if count: selected[rng.choice(choices, count, replace=False)] = True
    if not covered.all():
        raise ValueError('Marker ranges must cover every profile column')
    return selected


def select_codon_columns(sequences, phase, mode='12'):
    """Filter already accepted columns, without assigning uncertain phases.

    '12' keeps only confidently mapped first/second positions. 'not3' removes
    confidently mapped third positions but preserves phase-unknown columns
    exactly as accepted by the original per-base quality mask. In particular,
    unknown does not mean first/second and no missing base is filled in.
    """
    phase = np.asarray(phase)
    if phase.ndim != 1 or not np.isin(phase, [0,1,2,3]).all() or not sequences:
        raise ValueError('Nonempty sequence rows and valid phase vector required')
    if mode not in ('12', 'not3'):
        raise ValueError('Codon column mode must be 12 or not3')
    mask = np.isin(phase, [1,2]) if mode=='12' else phase!=3
    if not mask.any() or any(len(s)!=len(phase) or not s.isascii() for s in sequences):
        raise ValueError('Profile/sequence width mismatch or empty selected columns')
    selected = [np.frombuffer(s.upper().encode('ascii'),dtype=np.uint8)[mask].tobytes().decode('ascii') for s in sequences]
    if any(not any(c in 'ACGT' for c in s) for s in selected):
        raise ValueError('Phase selection leaves a sample without DNA evidence; refusing to drop it')
    return selected, mask


def select_phase12(sequences, phase):
    """Backward-compatible strict first/second-position projection."""
    return select_codon_columns(sequences, phase, '12')
