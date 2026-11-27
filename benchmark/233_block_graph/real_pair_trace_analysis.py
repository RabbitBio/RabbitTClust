"""Read-only direct-search evidence audit in the unchanged full-100 context.

An absent direct query->representative edge is NOT by itself a lost homology:
the graph can connect members indirectly. Categories below describe observed
direct-search coverage for PG-only coordinate pairs, not causal error truth.
"""
import argparse
import bisect
import collections
import csv
import gzip
import json
import pathlib
import re
from external_benchmark import dump, fasta
from real_graph_compare import require
from real_pair_diagnose import FIRST, SECOND, mappings, subtract


def position_spans(mapping):
    result = []
    for parent, runs in mapping.items():
        for lo, hi, s, off in runs:
            a,b = (lo+off,hi+off) if s == 1 else (off-hi+1,off-lo+1)
            result.append((a,b,int(parent),s,off))
    return sorted(result)


def overlap(a,b,c,d): return max(a,c), min(b,d)


def bounded_query(lo,hi,s,off,rb,re):
    a,b = (rb-off,re-off) if s == 1 else (off-re+1,off-rb+1)
    return overlap(lo,hi,a,b)


def event_alignment(row, node_sign, node_offset):
    reverse = row['strand'] == '-'
    q = int(row['qe'])-1 if reverse else int(row['qb']); r = int(row['rb'])
    direction = -1 if reverse else 1
    out = []
    for n, op in re.findall(r'(\d+)([=XID])', row['cigar']):
        n = int(n)
        if op in '=X':
            x = node_sign*q+node_offset
            y = node_sign*(q+direction*(n-1))+node_offset
            sign = node_sign*direction
            out.append((min(x,y),max(x,y)+1,sign,r-sign*x))
        if op != 'D': q += direction*n
        if op != 'I': r += n
    return out


def main(a):
    require(not (a.output/'trace_diagnosis.json').exists(), 'refuse existing diagnosis')
    require((a.output/'trace_equivalence.json').exists(), 'baseline equivalence missing')
    graph = a.output/'trace_graph'; mapping = mappings(a.native)
    names = {}
    with (graph/'contigs.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'): names[int(row['contig'])] = row['name']
    origins = {}; tiles = {16: [], 84: []}; aliases = collections.defaultdict(list)
    with (graph/'trace_origins.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            node = row['node']; contig,lo,hi = map(int,(row['contig'],row['start'],row['end']))
            origins[node] = (contig,lo,hi,row['strand'])
            if node.startswith('T') and contig in tiles:
                tiles[contig].append((lo,hi,node))
                if contig == 84: aliases[node].append((1,lo))
    for values in tiles.values(): values.sort()
    tracefile = graph/'trace_search.tsv'
    # A selected sequence may share a canonical residual first seen elsewhere.
    # Follow its exact-dedup alias instead of attributing the first origin only.
    with tracefile.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['query'] not in aliases or not row['query'].startswith('T'): continue
            if row['stage'] != 'exact' or not row['target_space'].startswith('L'): continue
            require(int(row['rb']) == 0, 'non-full local exact alias')
            base = origins[row['query']][1]
            sign = 1 if row['strand'] == '+' else -1
            offset = base+int(row['qb']) if sign == 1 else base+int(row['qe'])-1
            aliases[row['target_space']+row['block']].append((sign,offset))
    events = collections.defaultdict(list); stage_counts = collections.Counter()
    selected_coverage = collections.defaultdict(list)
    with tracefile.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['target_space'] != 'R' or row['query'] not in aliases: continue
            block = int(row['block'])
            if block == 4294967295: continue
            # Primary snapshot events are distinct from the local projected
            # commit events. Only the former diagnose retrieval stages.
            snapshot = row['query'].startswith('T')
            stage = row['stage']; stage_counts[stage] += 1
            level = 0
            if stage in ('sketch','rescue_sketch'): level = 1
            elif stage in ('hits','rescue_attempt_hits'): level = 2
            elif stage in ('chain','rescue_attempt_chain'): level = 3
            elif stage in ('candidate','rescue_attempt_candidate'): level = 4
            elif stage in ('aligned','rescue_aligned','rescue_attempt_aligned','exact','rescue_attempt_exact',
                           'overlap_rejected','rescue_attempt_overlap_rejected','accepted','rescue_attempt_accepted'): level = 5
            elif stage == 'committed': level = 6
            if not level: continue
            if not snapshot and stage != 'committed': continue
            for ns,no in set(aliases[row['query']]):
                key = (row['query'],ns,no,stage.startswith('rescue_attempt_'))
                if stage in ('accepted','rescue_attempt_accepted'):
                    qb,qe = int(row['qb']),int(row['qe'])
                    x,y = (qb+no,qe+no) if ns == 1 else (no-qe+1,no-qb+1)
                    selected_coverage[key].append([x,y,1,0])
                if level >= 5:
                    for lo,hi,s,off in event_alignment(row,ns,no):
                        events[block].append((lo,hi,level,s,off,0,0,int(row['support']),int(row['rank']),stage,key))
                else:
                    qb,qe = int(row['qb']),int(row['qe'])
                    lo,hi = (qb+no,qe+no) if ns == 1 else (no-qe+1,no-qb+1)
                    s = ns*(1 if row['strand'] == '+' else -1)
                    events[block].append((lo,hi,level,s,None,int(row['rb']),int(row['re']),int(row['support']),int(row['rank']),stage,key))
    from real_pair_diagnose import union
    selected_coverage = {key:union(value) for key,value in selected_coverage.items()}
    pg_only = []
    with gzip.open(a.output/'pangraph_only.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            pg_only.append(tuple(map(int,(row['first_start'],row['first_end'],row['strand'],row['second_offset']))))
    spans = position_spans(mapping[FIRST]); starts = [r[0] for r in spans]
    expected = []; missing_column = 0
    for lo,hi,s,off in pg_only:
        j = max(0,bisect.bisect_right(starts,lo)-1); covered = 0
        while j < len(spans) and spans[j][0] < hi:
            a0,a1,parent,rs,ro = spans[j]; j += 1
            x,y = overlap(lo,hi,a0,a1)
            if x >= y: continue
            qlo,qhi = (x+off,y+off) if s == 1 else (off-y+1,off-x+1)
            expected.append((qlo,qhi,parent,rs*s,-rs*s*off-rs*ro))
            covered += y-x
        missing_column += hi-lo-covered
    tile_starts = [r[0] for r in tiles[84]]
    categories = ['no_direct_sketch_evidence','sketch_without_position_hit','position_hit_without_covering_chain',
                  'chain_without_attempt','attempt_without_exact_coordinate_alignment',
                  'correct_aligned_coordinates_not_in_final_graph','correct_committed_coordinates_not_in_final_graph']
    counts = collections.Counter(); sparse_support = collections.Counter(); dense_support = collections.Counter()
    ranks = collections.Counter(); details = []; aligned_fates = collections.Counter()
    snapshot_count = next(int(r['snapshot_representatives']) for r in
                          csv.DictReader((graph/'trace_batches.tsv').open(),delimiter='\t') if int(r['batch']) == 2)
    for lo,hi,parent,s,off in expected:
        require(parent < snapshot_count, 'expected ED1a representative not visible to query snapshot')
        marks = [(lo,0,0),(hi,0,0)]; sparse = dense = 0; rank = None
        fate_spans = collections.defaultdict(list)
        for a0,a1,level,es,eo,rb,re,support,erank,stage,key in events[parent]:
            x,y = overlap(lo,hi,a0,a1)
            if x >= y: continue
            if level >= 5:
                if es != s or eo != off: continue
            elif level >= 2:
                if es != s: continue
                x,y = bounded_query(x,y,s,off,rb,re)
                if x >= y: continue
            marks += [(x,level,1),(y,level,-1)]
            if level >= 5: fate_spans[stage].append([x,y,1,0])
            if stage.endswith('overlap_rejected'):
                outside = subtract([[x,y,1,0]],selected_coverage.get(key,[]))
                fate_spans['overlap_rejected_outside_selected_query_coverage'].extend(outside)
                inside = subtract([[x,y,1,0]],outside)
                fate_spans['overlap_rejected_inside_selected_query_coverage'].extend(inside)
            if 'hits' in stage:
                if stage.startswith('rescue'): dense = max(dense,support)
                else: sparse = max(sparse,support)
            if 'chain' in stage: rank = erank if rank is None else min(rank,erank)
        ti = max(0,bisect.bisect_right(tile_starts,lo)-1)
        while ti < len(tiles[84]) and tiles[84][ti][0] < hi:
            a0,a1,_ = tiles[84][ti]; ti += 1
            if a1-a0 < 128:
                x,y = overlap(lo,hi,a0,a1)
                if x < y: marks += [(x,7,1),(y,7,-1)]
        active = [0]*8; pos = lo; local = collections.Counter()
        for x,level,change in sorted(marks):
            if x > pos:
                best = max((i for i in range(8) if active[i]), default=0)
                label = 'working_tile_shorter_than_128' if best == 7 else categories[best]
                local[label] += x-pos
            active[level] += change; pos = x
        counts.update(local)
        for stage, values in fate_spans.items():
            aligned_fates[stage] += sum(y-x for x,y,_,_ in union(values))
        sparse_support[min(sparse,3)] += hi-lo; dense_support[min(dense,3)] += hi-lo
        ranks[str(rank) if rank is not None else 'none'] += hi-lo
        details.append([lo,hi,parent,s,off,sparse,dense,rank,json.dumps(dict(local),sort_keys=True)])
    require(sum(counts.values())+missing_column == sum(hi-lo for lo,hi,_,_ in pg_only), 'stage counts do not partition PG-only coordinates')
    with gzip.open(a.output/'direct_stage_evidence.tsv.gz','wt',compresslevel=1) as f:
        writer = csv.writer(f,delimiter='\t')
        writer.writerow(['query_start','query_end','expected_parent','expected_sign','expected_offset',
                         'max_sparse_position_hits','max_dense_position_hits','best_covering_chain_rank','direct_evidence_pairs'])
        writer.writerows(details)
    # Boundary flags refer to difference runs, not whole homologous regions.
    cuts = collections.defaultdict(list)
    for h,_ in fasta(graph/'blocks.fa.gz'):
        _,p,span = h.split(); x,y = map(int,span.split('=')[1].split(':'))
        cuts[p.split('=')[1]].extend([x,y])
    final_bounds = {}
    for name in (FIRST,SECOND):
        points = set()
        for parent,runs in mapping[name].items():
            boundaries = sorted(set(cuts[parent]))
            for lo,hi,s,off in runs:
                for r in boundaries[bisect.bisect_left(boundaries,lo):bisect.bisect_right(boundaries,hi)]:
                    points.add(r+off if s == 1 else off-r+1)
        final_bounds[name] = sorted(points)
    boundary_summary = {}
    work_bounds = [sorted({x for lo,hi,_ in tiles[c] for x in (lo,hi)}) for c in (16,84)]
    for label in ('pangraph_only','native_only'):
        counter = collections.Counter()
        with gzip.open(a.output/(label+'.tsv.gz'),'rt') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                lo,hi,s,off = map(int,(row['first_start'],row['first_end'],row['strand'],row['second_offset']))
                qlo,qhi = (lo+off,hi+off) if s == 1 else (off-hi+1,off-lo+1)
                for kind,bound in [('working_tile',work_bounds),
                                   ('final_block',[final_bounds[FIRST],final_bounds[SECOND]])]:
                    cross = any(bisect.bisect_right(values,x) < bisect.bisect_left(values,y)
                                for values,x,y in zip(bound,[lo,qlo],[hi,qhi]))
                    near = any(bisect.bisect_left(values,x-5) < bisect.bisect_right(values,x+5)
                               for values,coords in zip(bound,[(lo,hi),(qlo,qhi)]) for x in coords)
                    if cross: counter[kind+'_crossing_run_pairs'] += hi-lo
                    if near: counter[kind+'_endpoint_within_5bp_run_pairs'] += hi-lo
        boundary_summary[label] = dict(counter)
    report = dict(direction='FORC_028 query -> canonical columns occupied by ED1a',
        all_expected_targets_visible_in_snapshot=True, snapshot_representatives=snapshot_count,
        pg_only_pairs_without_ED1a_native_reference_column=missing_column,
        direct_evidence_partition=dict(counts), sparse_hit_support_pairs=dict(sparse_support),
        dense_hit_support_pairs=dict(dense_support), best_chain_rank_pairs=dict(ranks),
        traced_stage_event_counts=dict(stage_counts), boundaries=boundary_summary,
        correct_aligned_coordinate_fates=dict(aligned_fates),
        caveat=__doc__, parameters_changed=False,
        hit_count_note='Recorded index hits after candidate/posting filters, not exhaustive shared k-mer counts. Dense hits only exist where rescue actually ran.')
    dump(a.output/'trace_diagnosis.json',report); print(json.dumps(report),flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=pathlib.Path,required=True)
    p.add_argument('--native',type=pathlib.Path,required=True)
    main(p.parse_args())
