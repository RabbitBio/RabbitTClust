"""Experimental extra DNA evidence; fixed rules, no reference labels or scores.

The marker-only tree partitions the input into connected clades. One marker-
distance medoid per clade supplies spatially separated candidate intervals.
Paired unique flanks locate homologous candidates, never determine acceptance
alone. Only directly aligned interior columns enter the unchanged p-distance.
This is a heuristic DNA homology prototype, not an orthology guarantee.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import sys
import time

import dendropy
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _locus_extension import discover, align_interiors
from _marker_seed import extract_regions


def tree_groups(labels,initial,matrix,budget=32):
    if budget<1 or len(labels)!=len(set(labels)):
        raise ValueError('Unique labels and a positive group budget required')
    tree=dendropy.Tree.get(path=str(initial),schema='newick',preserve_underscores=True,rooting='force-unrooted')
    tree.deroot();tree.suppress_unifurcations()
    if sorted(n.taxon.label for n in tree.leaf_node_iter())!=sorted(labels):
        raise ValueError('Initial tree must contain every input exactly once')
    matrix=np.asarray(matrix)
    if matrix.shape!=(len(labels),len(labels)) or not np.isfinite(matrix).all() or not np.allclose(matrix,matrix.T):
        raise ValueError('Finite symmetric marker distance matrix required')
    lookup={s:i for i,s in enumerate(labels)}
    nodes=list(tree.preorder_node_iter());adj={n:[] for n in nodes}
    for n in nodes:
        if n.parent_node is not None:
            adj[n].append(n.parent_node);adj[n.parent_node].append(n)
    leaf_bits={n:(1<<lookup[n.taxon.label]) if n.is_leaf() else 0 for n in nodes}
    components=[(set(nodes),(1<<len(labels))-1)]
    while len(components)<min(budget,len(labels)):
        # Cut a most balanced EDGE of the largest connected component, not
        # the next rooted child. A ladder must not yield 31 singleton groups
        # and one enormous group merely because of an arbitrary Newick root.
        choice=min(range(len(components)),key=lambda j:(-components[j][1].bit_count(),components[j][1]))
        component,all_bits=components.pop(choice);total=all_bits.bit_count()
        root=min(component,key=lambda n:lookup[n.taxon.label] if n.is_leaf() else len(labels))
        order=[root];parent={root:None}
        for n in order:
            for child in adj[n]:
                if child in component and child is not parent[n]: parent[child]=n;order.append(child)
        below={}
        for n in reversed(order):
            below[n]=leaf_bits[n]
            for c in adj[n]:
                if parent.get(c) is n: below[n]|=below[c]
        choices=[n for n in order[1:] if 0<below[n].bit_count()<total]
        cut=min(choices,key=lambda n:(abs(total-2*below[n].bit_count()),
            min(below[n],all_bits^below[n]),max(below[n],all_bits^below[n])))
        side={cut};stack=[cut]
        while stack:
            n=stack.pop()
            for c in adj[n]:
                if c in component and c not in side and not (n is cut and c is parent[cut]):
                    side.add(c);stack.append(c)
        components.extend([(side,below[cut]),(component-side,all_bits^below[cut])])
    members=sorted(([i for i in sorted(range(len(labels)),key=lambda j:labels[j]) if bits>>i&1]
        for _,bits in components),key=lambda v:labels[v[0]])
    ids=np.empty(len(labels),dtype=int);sources=[]
    for group,indices in enumerate(members):
        ids[indices]=group
        # Inference uses observed marker distances, not classification labels.
        costs=matrix[np.ix_(indices,indices)].sum(axis=1)
        sources.append(min(zip(costs,indices),key=lambda v:(v[0],labels[v[1]]))[1])
    return tree,ids,sources,members


def four_sides(tree,labels):
    """Leaf bitsets on the four incident sides of each binary internal edge."""
    lookup={s:i for i,s in enumerate(labels)};nodes=list(tree.preorder_node_iter());adj={n:[] for n in nodes}
    for n in nodes:
        if n.parent_node is not None:
            adj[n].append(n.parent_node);adj[n.parent_node].append(n)
    all_bits=(1<<len(labels))-1;desc={}
    for n in tree.postorder_node_iter():
        desc[n]=(1<<lookup[n.taxon.label]) if n.is_leaf() else sum(desc[c] for c in n.child_node_iter())
    def side(a,b):
        return desc[b] if b.parent_node is a else all_bits^desc[a]
    result=[]
    for a in nodes:
        b=a.parent_node
        if b is None or len(adj[a])!=3 or len(adj[b])!=3: continue
        result.append([side(a,n) for n in adj[a] if n is not b]+[side(b,n) for n in adj[b] if n is not a])
    return result


def priority(indices,group_ids,rank,identifier):
    counts=Counter(int(group_ids[i]) for i in indices)
    return (-len(counts),-sum(min(4,v) for v in counts.values()),-len(indices),rank,identifier)


class Occupied:
    """Any overlap in any shared sample rejects a second locus, flanks included."""
    def __init__(self): self.intervals=defaultdict(list)

    def overlaps(self,sample,hit):
        _,contig,start,end,_,_=hit;v=self.intervals[(sample,contig)]
        p=bisect_left(v,(start,-1))
        return (p>0 and v[p-1][1]>start) or (p<len(v) and v[p][0]<end)

    def add(self,sample,hit):
        _,contig,start,end,_,_=hit;v=self.intervals[(sample,contig)]
        p=bisect_left(v,(start,-1));v.insert(p,(start,end))


def extend(labels,paths,calls,initial,matrix,output,threads=128,budget=256):
    """Read original FASTAs afresh. Return extra fixed-coordinate DNA columns."""
    start=time.perf_counter();output=Path(output);output.mkdir(exist_ok=False)
    if len(labels)!=len(paths) or len(calls)!=len(labels) or threads<1 or budget<1:
        raise ValueError('Invalid extension inputs')
    settings=dict(flank_length=13,interior_length=256,source_stride=1024,
        candidates_per_source=1024,source_groups=32,locus_budget=budget,
        alignment_candidate_budget=2*budget,minimum_samples=8,maximum_edit_fraction=.25,
        minimum_aligned_reference_fraction=.8,indel_neighbourhood_mask=2,
        partition_rule='largest connected component / most balanced unrooted edge')
    begin=time.perf_counter();tree,groups,sources,members=tree_groups(labels,initial,matrix,settings['source_groups'])
    timings={'partition':time.perf_counter()-begin}
    exclusions=[[(h['contig'],h['start'],h['end']) for h in items] for items in calls]
    begin=time.perf_counter()
    found=discover(paths,exclusions,sources,settings['flank_length'],settings['interior_length'],
        settings['source_stride'],settings['candidates_per_source'],threads)
    timings['candidate_generation_index_and_scan']=time.perf_counter()-begin
    candidates=found.pop('candidates');by_locus=defaultdict(dict)
    for sample,rows in enumerate(found.pop('hits')):
        for hit in rows: by_locus[hit[0]][sample]=hit
    minimum=min(settings['minimum_samples'],len(labels))
    # A coordinate template is not an observed row. If its source assembly
    # has multiple flank occurrences, that SAMPLE remains missing; do not
    # discard unique, directly verifiable observations in other assemblies.
    eligible=[c for c,rows in by_locus.items() if len(rows)>=minimum]
    eligible.sort(key=lambda c:priority(by_locus[c],groups,candidates[c]['rank'],c))
    begin=time.perf_counter();occupied=Occupied();selected=[];overlap_rejected=0
    for c in eligible:
        rows=by_locus[c]
        if any(occupied.overlaps(i,h) for i,h in rows.items()): overlap_rejected+=1;continue
        selected.append(c)
        for i,h in rows.items(): occupied.add(i,h)
        if len(selected)==settings['alignment_candidate_budget']: break
    timings['coverage_ranking_and_nonoverlap']=time.perf_counter()-begin
    begin=time.perf_counter();requests=[[] for _ in labels];locations=[[] for _ in labels]
    for c in selected:
        for i,h in by_locus[c].items():
            requests[i].append(tuple(h[1:]));locations[i].append(c)
    extracted=extract_regions(paths,requests,threads)
    keys={};refs=[];queries=[];destinations=[]
    for i,(regions,cs) in enumerate(zip(extracted,locations)):
        for sequence,c in zip(regions,cs):
            reference=candidates[c]['sequence'];key=(c,sequence)
            if key not in keys:
                keys[key]=len(refs);refs.append(reference);queries.append(sequence)
            destinations.append((i,c,keys[key]))
    result=align_interiors(refs,queries,settings['flank_length'],threads,settings['maximum_edit_fraction'])
    aligned=defaultdict(dict);reasons=Counter()
    for i,c,j in destinations:
        reasons[result['reason'][j]]+=1
        if result['rows'][j]: aligned[c][i]=result['rows'][j]
    accepted=[c for c in selected if len(aligned[c])>=minimum]
    accepted.sort(key=lambda c:priority(aligned[c],groups,candidates[c]['rank'],c));accepted=accepted[:budget]
    timings['extraction_and_direct_alignment']=time.perf_counter()-begin
    width=settings['interior_length'];empty='-'*width
    extra=[''.join(aligned[c].get(i,empty) for c in accepted) for i in range(len(labels))]
    begin=time.perf_counter();sides=four_sides(tree,labels);edge_coverage=np.zeros(len(sides),dtype=int)
    locus_records=[];variable_total=0
    for c in accepted:
        bits=sum(1<<i for i in aligned[c]);covered=[e for e,ss in enumerate(sides) if all(bits&s for s in ss)]
        edge_coverage[covered]+=1
        # This is diagnostic only: no variable-column filtering is performed.
        variable=sum(len(set(col)-{'-'})>1 for col in zip(*aligned[c].values()));variable_total+=variable
        source=candidates[c]
        locus_records.append(dict(id=c,source_sample=labels[source['sample']],source_contig=source['contig'],
            source_sample_observed=source['sample'] in aligned[c],
            source_start=source['start'],source_end=source['end'],samples=len(aligned[c]),
            groups=sorted(set(int(groups[i]) for i in aligned[c])),four_side_edges=len(covered),
            variable_columns=variable,coordinates={labels[i]:dict(contig=h[1],start=h[2],end=h[3],reverse=h[5])
                for i,h in by_locus[c].items() if i in aligned[c]}))
    with (output/'extra.fna').open('x') as stream:
        for label,row in zip(labels,extra): stream.write('>'+label+'\n'+row+'\n')
    (output/'loci.json').write_text(json.dumps(locus_records,indent=2)+'\n')
    (output/'groups.json').write_text(json.dumps(dict(
        source_samples=[labels[i] for i in sources],groups=[[labels[i] for i in v] for v in members]),indent=2)+'\n')
    timings['coverage_diagnostics_and_output']=time.perf_counter()-begin
    summary=dict(settings=settings,timings=timings,seconds=time.perf_counter()-start,
        candidate_loci=len(candidates),eligible_loci=len(eligible),overlap_rejected=overlap_rejected,
        aligned_candidate_loci=len(selected),accepted_loci=len(accepted),new_columns=width*len(accepted),
        variable_columns=variable_total,observed_bases=sum(sum(c in 'ACGT' for c in s) for s in extra),
        loci_with_missing_template_sample=sum(not r['source_sample_observed'] for r in locus_records),
        sample_locus_alignment_outcomes=dict(reasons),unique_direct_alignments=len(refs),
        groups_per_locus=[len(r['groups']) for r in locus_records],samples_per_locus=[r['samples'] for r in locus_records],
        binary_initial_edges=len(sides),edges_with_four_side_evidence=int((edge_coverage>0).sum()),
        edges_with_three_independent_loci=int((edge_coverage>=3).sum()),native_discovery=found,
        extra_alignment_sha256=hashlib.sha256((output/'extra.fna').read_bytes()).hexdigest(),
        reference_tree_used=False,original_marker_columns_changed=False,
        note='Exact flanks are ascertainment only, not alignment columns. No variant-only filtering. '
             'Repeated anchors, cross-contig/reversed-order pairs and marker overlaps are missing. '
             'An ambiguous template sample is missing but does not invalidate other samples. '
             'Source-coordinate pairwise projection omits insertion columns; homology is heuristic.')
    (output/'metrics.json').write_text(json.dumps(summary,indent=2)+'\n')
    return extra,summary
