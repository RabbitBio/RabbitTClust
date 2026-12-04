"""Column-level retention of partial DNA marker evidence.

No search, external dependencies, taxonomy, or tree scoring. Existing whole
marker calls are immutable; partial single-locus calls may add observations.
"""
from collections import defaultdict


def overlap(a, b):
    return max(0, min(a['end'], b['end']) - max(a['start'], b['start'])) if a['contig'] == b['contig'] else 0


def partial_hits(hits, accepted, genes=None):
    """Keep old acceptance rules except the whole-marker coverage cutoff.

    Multiple nonredundant segments are left unresolved in this first version;
    this is conservative and does not assert that every such segment is a copy.
    """
    grouped = defaultdict(list)
    for hit in hits:
        gene = hit['gene']
        if gene not in accepted and (genes is None or gene in genes) and hit['evalue'] <= 1e-7:
            grouped[gene].append(hit)
    chosen, skipped = {}, {}
    for gene, rows in sorted(grouped.items()):
        if any(h['coverage'] >= .70 for h in rows):
            skipped[gene] = 'not_a_coverage_only_rejection'
            continue
        loci = []
        for hit in sorted(rows, key=lambda h: (-h['score'], h['contig'], h['start'], h['strand'])):
            if not any(hit['strand'] == old['strand'] and overlap(hit, old) >=
                       .5 * min(hit['end']-hit['start'], old['end']-old['start']) for old in loci):
                loci.append(hit)
        if len(loci) != 1:
            skipped[gene] = 'multiple_segments_unresolved'
        elif any(overlap(loci[0], old) > 20 for old in accepted.values()):
            skipped[gene] = 'existing_marker_overlap'
        else:
            chosen[gene] = loci[0]
    conflicts = set()
    for a, ahit in chosen.items():
        for b, bhit in chosen.items():
            if a < b and overlap(ahit, bhit) > 20:
                conflicts.update((a, b))
    for gene in conflicts:
        chosen.pop(gene)
        skipped[gene] = 'partial_marker_overlap'
    return chosen, skipped


def read_stockholm(path):
    sequences, posterior = defaultdict(list), defaultdict(list)
    rf = []
    complete = False
    with open(path) as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == '//':
                complete = True
                break
            if fields[:2] == ['#=GC', 'RF']:
                rf.append(fields[2])
            elif fields[0] == '#=GR' and fields[2] == 'PP':
                posterior[fields[1]].append(fields[3])
            elif not fields[0].startswith('#'):
                if len(fields) != 2:
                    raise ValueError('Malformed Stockholm sequence row')
                sequences[fields[0]].append(fields[1])
    sequences = {name: ''.join(parts) for name, parts in sequences.items()}
    posterior = {name: ''.join(parts) for name, parts in posterior.items()}
    rf = ''.join(rf)
    if not complete or not rf or set(sequences) != set(posterior):
        raise ValueError('Missing sequence-level alignment evidence')
    if any(len(s) != len(rf) for s in list(sequences.values()) + list(posterior.values())):
        raise ValueError('Inconsistent Stockholm coordinate lengths')
    return sequences, posterior, rf


def supported_columns(aligned, posterior, rf, original, width, start=0, end=None):
    """Return profile column -> original oriented residue, never interval-fill.

    HMMER PP codes 9/* are fixed here as the high-confidence bins. Insertions,
    gaps, ambiguous nucleotides and lower-confidence assignments stay missing.
    An untrimmed path must reconstruct every original nucleotide exactly.
    """
    end = width if end is None else end
    if len(aligned) != len(posterior) or len(aligned) != len(rf) or not 0 <= start <= end <= width:
        raise ValueError('Invalid alignment coordinates')
    residue, column = 0, 0
    result = {}
    original = original.upper()
    for base, confidence, state in zip(aligned, posterior, rf):
        match_state = state not in '.-'
        has_residue = base not in '.-'
        if has_residue:
            if residue >= len(original) or base.upper() != original[residue]:
                raise ValueError('Alignment does not reconstruct original DNA')
            if match_state and start <= column < end and base.upper() in 'ACGT' and confidence in '9*':
                result[column] = residue
            residue += 1
        if match_state:
            column += 1
    if residue != len(original) or column != width:
        raise ValueError('Untrimmed path/profile width mismatch')
    return result


def add_columns(old, original, mapping):
    result = list(old)
    for col, residue in mapping.items():
        base = original[residue].upper()
        if result[col] != '-' or base not in 'ACGT':
            raise ValueError('Partial evidence may only fill missing ACGT columns')
        result[col] = base
    return ''.join(result)
