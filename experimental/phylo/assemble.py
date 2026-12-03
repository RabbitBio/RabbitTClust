"""Assemble jplace insertions without arbitrarily resolving ties/polytomies.

Distal coordinates run from the child end of each original backbone edge.
Only exactly equal coordinates share a vertex. Full leaf and coordinate checks
are mandatory; the expensive induced-backbone audit can be timed separately.
"""
import collections
import math
import re

import dendropy


def checked_names(tree, expected):
    names = [node.taxon.label for node in tree.leaf_node_iter()]
    if len(names) != len(set(names)) or set(names) != set(expected):
        raise ValueError({'duplicate_leaves': len(names) - len(set(names)),
                          'missing': sorted(set(expected) - set(names)),
                          'unexpected': sorted(set(names) - set(expected))})
    return names


def edge_lengths(tree, labels):
    index = {label: i for i, label in enumerate(labels)}
    full = (1 << len(labels)) - 1
    masks, lengths = {}, collections.defaultdict(float)
    for node in tree.postorder_node_iter():
        mask = (1 << index[node.taxon.label]) if node.is_leaf() else 0
        for child in node.child_node_iter():
            mask |= masks[child]
        masks[node] = mask
        if node.parent_node is not None and mask not in (0, full):
            key = mask ^ full if mask & 1 else mask
            lengths[key] += node.edge_length or 0.0
    return dict(lengths)


def check_backbone_preserved(full_tree, backbone_tree, backbone_labels):
    induced = full_tree.extract_tree_with_taxa_labels(backbone_labels, suppress_unifurcations=True)
    checked_names(induced, backbone_labels)
    before, after = (edge_lengths(t, backbone_labels) for t in (backbone_tree, induced))
    if before.keys() != after.keys():
        raise ValueError('Placement assembly changed the induced backbone topology')
    maximum = max((abs(before[k] - after[k]) for k in before), default=0.0)
    if not all(math.isclose(before[k], after[k], rel_tol=1e-10, abs_tol=1e-12) for k in before):
        raise ValueError('Placement assembly changed backbone branch lengths')
    return {'backbone_splits_and_tip_edges_preserved': True,
            'backbone_edge_length_max_abs_difference': maximum}


def assemble(jplace, backbone_labels, query_labels, audit=True):
    backbone_set, query_set = set(backbone_labels), set(query_labels)
    if (backbone_set & query_set or len(backbone_set) != len(backbone_labels)
            or len(query_set) != len(query_labels)):
        raise ValueError('Duplicate or overlapping backbone/query labels')
    fields = {name: i for i, name in enumerate(jplace['fields'])}
    for key in ['edge_num', 'distal_length', 'pendant_length']:
        if key not in fields:
            raise ValueError('Missing placement field ' + key)
    encoded = re.sub(r'\{(\d+)\}', r'[&placement_edge=\1]', jplace['tree'])
    if '{' in encoded or '}' in encoded:
        raise ValueError('Unsupported edge annotation')
    tree = dendropy.Tree.get(data=encoded, schema='newick', rooting='force-unrooted', preserve_underscores=True)
    checked_names(tree, backbone_labels)
    original = tree.clone(depth=2) if audit else None
    edges = {}
    for node in tree.preorder_node_iter():
        value = node.annotations.get_value('placement_edge')
        if value is not None:
            eid = int(value)
            if eid in edges or node.parent_node is None:
                raise ValueError('Duplicate edge ID or unsupported root-stem edge')
            length = node.edge_length
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError('Invalid backbone edge length')
            edges[eid] = (node, node.parent_node, length)
        node.annotations.clear()
    grouped = collections.defaultdict(lambda: collections.defaultdict(list))
    seen, stats = set(), collections.Counter()
    for placement in jplace['placements']:
        if len(placement['p']) != 1:
            raise ValueError('Exactly one APPLES placement per query required')
        if 'n' in placement:
            names = placement['n']
        else:
            if any(multiplicity != 1 for _, multiplicity in placement['nm']):
                raise ValueError('Multiplicity must be one per input assembly')
            names = [name for name, _ in placement['nm']]
        p = placement['p'][0]
        eid = int(p[fields['edge_num']])
        if eid not in edges or float(p[fields['edge_num']]) != eid:
            raise ValueError('Invalid placement edge; queries cannot be silently dropped')
        child, parent, length = edges[eid]
        distal, pendant = (float(p[fields[k]]) for k in ['distal_length', 'pendant_length'])
        if not all(math.isfinite(x) for x in (distal, pendant)):
            raise ValueError('Nonfinite placement coordinate')
        if distal < -1e-12 or distal > length + 1e-12 or pendant < -1e-12:
            raise ValueError('Out-of-range placement coordinate')
        bounded, clipped_pendant = min(length, max(0.0, distal)), max(0.0, pendant)
        stats['roundoff_range_corrections'] += int(bounded != distal or clipped_pendant != pendant) * len(names)
        distal, pendant = bounded, clipped_pendant
        for name in names:
            if name not in query_set or name in seen:
                raise ValueError('Unexpected or duplicate query ' + name)
            seen.add(name)
            grouped[eid][distal].append((name, pendant))
            stats['placements'] += 1
            stats['zero_pendant_placements'] += int(pendant == 0)
            stats['zero_backbone_edge_placements'] += int(length == 0)
            stats['distal_endpoint_placements'] += int(distal == 0)
            stats['proximal_endpoint_placements'] += int(distal == length and length > 0)
            stats['interior_placements'] += int(0 < distal < length)
    if seen != query_set:
        raise ValueError('Missing query placements: ' + repr(sorted(query_set - seen)))

    def attach(node, entries):
        for name, pendant in sorted(entries):
            # Names were validated globally. Avoid a linear namespace lookup for
            # every insertion (quadratic for many newly placed queries).
            taxon = dendropy.Taxon(label=name)
            tree.taxon_namespace.add_taxon(taxon)
            node.new_child(taxon=taxon, edge_length=pendant)

    for eid in sorted(grouped):
        child, parent, length = edges[eid]
        current, previous = child, 0.0
        parent.remove_child(child)
        for distal, entries in sorted(grouped[eid].items()):
            if length > 0 and distal == length:
                attach(parent, entries)
                continue
            if distal == 0 and not current.is_leaf():
                junction = current
            else:
                junction = dendropy.Node()
                current.edge_length = distal - previous
                junction.add_child(current)
                current, previous = junction, distal
            attach(junction, entries)
            stats['shared_attachment_vertices'] += int(len(entries) > 1)
        current.edge_length = length - previous
        parent.add_child(current)
    checked_names(tree, list(backbone_labels) + list(query_labels))
    if audit:
        stats.update(check_backbone_preserved(tree, original, backbone_labels))
    stats.update(leaves=len(backbone_labels) + len(query_labels), backbone_leaves=len(backbone_labels),
                 query_leaves=len(query_labels), multifurcating_vertices=sum(
                     len(node.child_nodes()) + int(node.parent_node is not None) > 3
                     for node in tree.preorder_node_iter() if not node.is_leaf()))
    return tree, dict(stats)
