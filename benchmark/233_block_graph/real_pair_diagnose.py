"""Real-pair graph disagreement audit; never treats PanGraph as truth.

Whole-genome alignment is independently constructed with MUMmer4. All exact
coordinate comparisons include substitutions and exclude gap-only columns.
Short disagreement runs are NOT necessarily short homologous regions.
"""
import argparse
import bisect
import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import statistics
import subprocess
import shutil
import time
from external_benchmark import dump, fasta, legacy_command, rc, sha
from real_graph_compare import intersection, relation_segments, require, rows

FIRST = 'g000016#1#c000000'
SECOND = 'g000084#1#c000000'


def union(segments):
    groups = collections.defaultdict(list)
    for lo, hi, s, off in segments: groups[s, off].append((lo, hi))
    result = []
    for (s, off), spans in groups.items():
        out = []
        for lo, hi in sorted(spans):
            if out and lo <= out[-1][1]: out[-1][1] = max(hi, out[-1][1])
            else: out.append([lo, hi])
        result.extend([lo, hi, s, off] for lo, hi in out)
    return sorted(result)


def subtract(left, right):
    """Exact interval set subtraction, including opposite diagonal crossings."""
    result = []; active = []; j = 0
    for lo, hi, sa, oa in left:
        while j < len(right) and right[j][0] < hi:
            active.append(right[j]); j += 1
        active = [r for r in active if r[1] > lo]
        cuts = []
        for rlo, rhi, sb, ob in active:
            a, b = max(lo, rlo), min(hi, rhi)
            if a >= b: continue
            if sa == sb:
                if oa == ob: cuts.append((a, b))
            elif (ob-oa) % (sa-sb) == 0:
                x = (ob-oa)//(sa-sb)
                if a <= x < b: cuts.append((x, x+1))
        pos = lo
        for a, b in sorted(cuts):
            if pos < a: result.append([pos, a, sa, oa])
            pos = max(pos, b)
        if pos < hi: result.append([pos, hi, sa, oa])
    return union(result)


def delta_segments(path, sequences, allow_ambiguous=False):
    """NUCmer delta: positive deletion consumes reference; negative query.

    Opt-in ambiguity audit: this pinned MUMmer randomizes reference N bases
    (src/umd/nucmer.cc, sequence_info). Its error count cannot be reconstructed
    exactly from raw IUPAC input. All known-base errors must still agree; only
    the number of non-ACGT aligned columns bounds the allowed discrepancy.
    Callers using this mode must mask ambiguous coordinates from BOTH methods.
    """
    segments = []; stats = []; header = None
    lines = iter(path.read_text().splitlines())
    next(lines); require(next(lines) == 'NUCMER', 'not nucmer delta')
    for line in lines:
        if not line: continue
        if line.startswith('>'):
            header = line[1:].split(); continue
        fields = list(map(int, line.split()))
        require(len(fields) == 7 and header is not None, 'invalid alignment header')
        r0, r1, q0, q1, errors, _, _ = fields
        require(r0 <= r1, 'unexpected reverse reference')
        direction = 1 if q0 <= q1 else -1
        r, q = r0-1, q0-1; local = []; gaps = 0
        while True:
            delta = int(next(lines))
            if delta == 0: break
            size = abs(delta)-1
            if size: local.append([r, r+size, direction, q-direction*r])
            r += size; q += direction*size; gaps += 1
            if delta > 0: r += 1
            else: q += direction
        size = r1-r
        require(size >= 0 and q+direction*size == q1-1+direction, 'delta consumption mismatch')
        if size: local.append([r, r+size, direction, q-direction*r])
        matches = 0; aligned = 0; ambiguous = 0; known_errors = 0
        for lo, hi, s, off in local:
            a = sequences[0][lo:hi]
            b = sequences[1][lo+off:hi+off] if s == 1 else rc(sequences[1][off-hi+1:off-lo+1])
            require(len(a) == len(b), 'alignment outside original sequence')
            for x,y in zip(a,b):
                matches += x == y
                if x not in 'ACGT' or y not in 'ACGT': ambiguous += 1
                else: known_errors += x != y
            aligned += hi-lo
        if allow_ambiguous:
            require(known_errors+gaps <= errors <= known_errors+gaps+ambiguous,
                    'delta error count outside independently checked ambiguity bounds')
        else:
            require(aligned+gaps-matches == errors, 'independent delta mismatch/error check failed')
        segments.extend(local)
        stats.append(dict(reference_start=r0-1, reference_end=r1, query_start=min(q0,q1)-1,
                          query_end=max(q0,q1), strand=direction, aligned_pairs=aligned,
                          gap_columns=gaps, edit_distance=errors, identity=matches/(aligned+gaps)))
        if allow_ambiguous:
            stats[-1].update(ambiguous_aligned_columns=ambiguous, known_base_errors=known_errors,
                            literal_edit_distance=aligned+gaps-matches)
    return union(segments), stats


def execute(command, directory, name):
    started = time.monotonic()
    dump(directory/(name+'.command.json'), command)
    with (directory/(name+'.stdout')).open('w') as out, (directory/(name+'.stderr')).open('w') as err:
        proc = subprocess.run(['/usr/bin/time','-v',*command], stdout=out, stderr=err)
    require(proc.returncode == 0, name+' failed')
    return time.monotonic()-started


def prepare(a):
    require(not a.output.exists(), 'refuse existing diagnostic directory')
    a.output.mkdir(parents=True)
    selected = {}
    for name, sequence in fasta(a.dataset/'input.fa'):
        name = name.split()[0]
        if name in (FIRST, SECOND): selected[name] = sequence
    require(len(selected) == 2, 'missing real pair')
    for label, name in [('reference', FIRST), ('query', SECOND)]:
        (a.output/(label+'.fa')).write_text('>'+name+'\n'+selected[name]+'\n')
    command = [str((a.mummer/'nucmer').resolve()), '--maxmatch', '-l', '20', '-c', '65', '-t', '8',
               '-p', str((a.output/'whole').resolve()), str((a.output/'reference.fa').resolve()), str((a.output/'query.fa').resolve())]
    wall = execute(command, a.output, 'nucmer')
    command = [str((a.mummer/'delta-filter').resolve()), '-1', '-i', '90', str((a.output/'whole.delta').resolve())]
    wall_filter = execute(command, a.output, 'one_to_one')
    # stdout is a delta file; no shell redirection or naming ambiguity.
    dump(a.output/'provenance.json', dict(first=FIRST, second=SECOND,
         sequence_sha256={n: hashlib.sha256(s.encode()).hexdigest() for n,s in selected.items()},
         nucmer_seconds=wall, filter_seconds=wall_filter, tool_release='MUMmer 4.0.1',
         nucmer_binary_sha256=sha(a.mummer/'.libs/nucmer') if (a.mummer/'.libs/nucmer').exists() else sha(a.mummer/'nucmer'),
         tool_source='https://github.com/mummer4/mummer/releases/tag/v4.0.1',
         independent_of_graph_construction=True, quality_truth=False))


def mappings(path):
    with gzip.open(path/'coordinates.json.gz', 'rt') as f: return json.load(f)


def trace(a):
    command = json.loads((a.source.parent/'build/command.json').read_text())
    command[0] = str(a.binary.resolve())
    command[command.index('-o')+1] = str((a.output/'trace_graph').resolve())
    command += ['--trace-contigs', '16,84']
    command = legacy_command(command)
    require(not (a.output/'trace_graph').exists(), 'refuse existing trace')
    wall = execute(command, a.output, 'trace')
    def payload(path):
        h = hashlib.sha256()
        with gzip.open(path, 'rb') as f:
            while chunk := f.read(1<<20): h.update(chunk)
        return h.hexdigest()
    checked = {}
    for name in ('blocks.fa.gz', 'intervals.tsv.gz'):
        before, after = payload(a.source/name), payload(a.output/'trace_graph'/name)
        require(before == after, 'tracing changed baseline graph: '+name)
        checked[name] = before
    dump(a.output/'trace_equivalence.json', dict(full_100_context=True, traced_contigs=[16,84],
         decompressed_payloads_identical=checked, trace_seconds=wall, binary_sha256=sha(a.binary),
         performance_measurement=False))


def analyze(a):
    require(not (a.output/'difference_summary.json').exists(), 'refuse existing analysis')
    native = mappings(a.native); pangraph = mappings(a.pangraph)
    left, right = relation_segments(native[FIRST], native[SECOND]), relation_segments(pangraph[FIRST], pangraph[SECOND])
    pg_only, own_only = subtract(right, left), subtract(left, right)
    require(sum(r[1]-r[0] for r in pg_only) == sum(r[1]-r[0] for r in right)-intersection(left,right), 'PG subtraction failed')
    require(sum(r[1]-r[0] for r in own_only) == sum(r[1]-r[0] for r in left)-intersection(left,right), 'native subtraction failed')
    sequences = (next(fasta(a.output/'reference.fa'))[1], next(fasta(a.output/'query.fa'))[1])
    wga, wga_stats = delta_segments(a.output/'whole.delta', sequences)
    one, one_stats = delta_segments(a.output/'one_to_one.stdout', sequences)
    summary = {}
    for label, segments in [('pangraph_only', pg_only), ('native_only', own_only)]:
        n = sum(r[1]-r[0] for r in segments); matches = 0; record = []
        for lo, hi, s, off in segments:
            first = sequences[0][lo:hi]
            second = sequences[1][lo+off:hi+off] if s == 1 else rc(sequences[1][off-hi+1:off-lo+1])
            require(len(first) == len(second), 'difference coordinate error')
            equal = sum(x == y for x,y in zip(first,second)); matches += equal
            support = intersection([[lo,hi,s,off]], wga)
            unique = intersection([[lo,hi,s,off]], one)
            record.append([lo,hi,s,off,hi-lo,equal/(hi-lo),support,unique])
        with gzip.open(a.output/(label+'.tsv.gz'), 'wt', compresslevel=1) as f:
            f.write('first_start\tfirst_end\tstrand\tsecond_offset\tcoordinate_pairs\tcolumn_identity\tmummer_supported\tmummer_one_to_one_supported\n')
            for row in record: f.write('\t'.join(map(str,row))+'\n')
        summary[label] = dict(coordinate_pairs=n, contiguous_diagonal_runs=len(segments),
            run_length_median=statistics.median(r[1]-r[0] for r in segments),
            pairs_in_runs_shorter_than_128=sum(r[1]-r[0] for r in segments if r[1]-r[0]<128),
            column_identity=matches/n, mummer_supported=sum(r[-2] for r in record),
            mummer_one_to_one_supported=sum(r[-1] for r in record))
    summary.update(first=FIRST, second=SECOND, common_coordinate_pairs=intersection(left,right),
        native_coordinate_pairs=sum(r[1]-r[0] for r in left), pangraph_coordinate_pairs=sum(r[1]-r[0] for r in right),
        mummer_alignments=len(wga_stats), mummer_one_to_one_alignments=len(one_stats),
        interpretation='Encoded correspondence disagreements, not errors; WGA support is independent evidence, not ground truth. Short disagreement runs are not necessarily short homology intervals.')
    dump(a.output/'mummer_alignments.json', wga_stats)
    dump(a.output/'difference_summary.json', summary)
    print(json.dumps(summary), flush=True)


def multiple_targets(segments):
    marks = []
    for lo,hi,s,off in union(segments): marks.extend([(lo,1,s,off),(hi,-1,s,off)])
    active = set(); pos = None; result = []
    for x,change,s,off in sorted(marks):
        if pos is not None and pos < x and len(active) >= 2:
            # Two opposite diagonals agree at at most one integer position.
            crossing = None
            if len(active) == 2:
                (s1,o1),(s2,o2) = tuple(active)
                if s1 != s2 and (o2-o1) % (s1-s2) == 0:
                    crossing = (o2-o1)//(s1-s2)
            if crossing is not None and pos <= crossing < x:
                if pos < crossing: result.append([pos,crossing,1,0])
                if crossing+1 < x: result.append([crossing+1,x,1,0])
            else: result.append([pos,x,1,0])
        if change == 1: active.add((s,off))
        else: active.remove((s,off))
        pos = x
    return union(result)


def ambiguity(a):
    require(not (a.output/'wga_ambiguity.json').exists(), 'refuse existing ambiguity audit')
    sequences = (next(fasta(a.output/'reference.fa'))[1],next(fasta(a.output/'query.fa'))[1])
    wga,_ = delta_segments(a.output/'whole.delta',sequences)
    first = multiple_targets(wga)
    second = multiple_targets([[lo+off,hi+off,s,-s*off] if s == 1 else
                                [off-hi+1,off-lo+1,s,-s*off] for lo,hi,s,off in wga])
    result = {}
    for label in ('pangraph_only','native_only'):
        pairs = overlapping = 0
        with gzip.open(a.output/(label+'.tsv.gz'),'rt') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                lo,hi,s,off = map(int,(row['first_start'],row['first_end'],row['strand'],row['second_offset']))
                spans = [[max(lo,x),min(hi,y),1,0] for x,y,_,_ in first if x<hi and y>lo]
                for x,y,_,_ in second:
                    a0,a1 = (x-off,y-off) if s == 1 else (off-y+1,off-x+1)
                    if a0<hi and a1>lo: spans.append([max(lo,a0),min(hi,a1),1,0])
                pairs += hi-lo; overlapping += sum(y-x for x,y,_,_ in union(spans))
        result[label] = dict(coordinate_pairs=pairs, pairs_with_multiple_WGA_targets_on_either_side=overlapping,
                             fraction=overlapping/pairs)
    result['interpretation'] = 'Locations with multiple distinct coordinate partners in unfiltered --maxmatch WGA: repeat/copy or local-alignment ambiguity indicator, not proof of wrong homology. Separate from one-to-one filtering.'
    dump(a.output/'wga_ambiguity.json',result); print(json.dumps(result),flush=True)


def finalize(a):
    require(not (a.output/'completion.json').exists(), 'refuse existing completion')
    documents = {name: json.loads((a.output/(name+'.json')).read_text()) for name in
                 ('provenance','trace_equivalence','difference_summary','trace_diagnosis','wga_ambiguity')}
    diagnosis = documents['trace_diagnosis']; difference = documents['difference_summary']
    require(sum(diagnosis['direct_evidence_partition'].values())+
            diagnosis['pg_only_pairs_without_ED1a_native_reference_column'] ==
            difference['pangraph_only']['coordinate_pairs'], 'incomplete partition')
    fates = diagnosis['correct_aligned_coordinate_fates']
    for phase in ('','rescue_attempt_'):
        require(fates.get(phase+'aligned',0) == fates.get(phase+'overlap_rejected',0),
                'correct aligned positions have unaccounted fate')
    here = pathlib.Path(__file__).resolve().parent
    source = a.output/'analysis_source'; source.mkdir()
    for path in (here/'real_pair_diagnose.py',here/'real_pair_trace_analysis.py',here/'real_graph_compare.py',
                 here/'external_benchmark.py',here/'test_real_pair_diagnose.py',
                 here.parents[1]/'src/block_graph.cpp',here.parents[1]/'src/block_graph.h',
                 here.parents[1]/'src/block_graph_main.cpp'):
        shutil.copy2(path,source/path.name)
    documents.update(complete=True, full_100_baseline_payload_unchanged=True,
        coordinates='0-based half-open original linear sequence coordinates',
        simulated_or_stress_data_used=False, source_sha256={p.name:sha(p) for p in source.iterdir()},
        interpretation='Direct search evidence partitions the disagreements, not their biological correctness or unique causal origin. Missing direct edges can be compensated through other members. No retrieval or acceptance rule changed.')
    dump(a.output/'completion.json',documents)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=['prepare','analyze','trace','ambiguity','finalize'])
    p.add_argument('--output', type=pathlib.Path, required=True)
    p.add_argument('--dataset', type=pathlib.Path)
    p.add_argument('--mummer', type=pathlib.Path)
    p.add_argument('--native', type=pathlib.Path)
    p.add_argument('--pangraph', type=pathlib.Path)
    p.add_argument('--source', type=pathlib.Path)
    p.add_argument('--binary', type=pathlib.Path)
    a = p.parse_args()
    {'prepare': prepare, 'analyze': analyze, 'trace': trace, 'ambiguity': ambiguity, 'finalize':finalize}[a.action](a)
