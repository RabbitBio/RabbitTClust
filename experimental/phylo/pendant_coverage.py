"""Coverage-only pendant-block selection and topology reachability bounds.

This module never reads a reference tree or taxonomy. It selects a single
frozen set of disjoint, edge-attached blocks, not arbitrary connected tree
components (which can have multiple attachments). The reachability predicate
is necessary, NOT sufficient, for a quartet to change when attachments and
the rest of the tree are fixed.
"""
import math

import numpy as np


def pendant_candidates(tree, labels, presence, minimum_leaves=4, maximum_leaves=128,
                       minimum_loci=3, coverage=0.8):
    if len(labels) != len(set(labels)) or len(labels) < 4:
        raise ValueError('Unique input labels required')
    presence = np.asarray(presence)
    if presence.ndim != 2 or presence.shape[0] != len(labels) or presence.dtype != np.bool_:
        raise ValueError('Boolean sample-by-locus presence matrix required')
    if not (4 <= minimum_leaves <= maximum_leaves < len(labels)) or minimum_loci < 1 or not (0 < coverage <= 1):
        raise ValueError('Invalid frozen local-block rule')
    tree = tree.clone(depth=2)
    tree.deroot(); tree.suppress_unifurcations()
    if sorted(n.taxon.label for n in tree.leaf_node_iter()) != sorted(labels):
        raise ValueError('Tree must contain every input exactly once')
    # Sorted label bits make selection independent of Newick root/traversal.
    ordered = sorted(labels); lookup = {s:i for i,s in enumerate(ordered)}
    source = {s:i for i,s in enumerate(labels)}
    observed = presence[[source[s] for s in ordered]]
    all_bits = (1 << len(labels)) - 1
    below, sides = {}, set()
    for node in tree.postorder_node_iter():
        bits = ((1 << lookup[node.taxon.label]) if node.is_leaf()
                else sum(below[c] for c in node.child_node_iter()))
        below[node] = bits
        if node.parent_node is not None:
            sides.add(bits); sides.add(all_bits ^ bits)
    candidates = []
    for bits in sides:
        size = bits.bit_count()
        if not minimum_leaves <= size <= maximum_leaves:
            continue
        indices = [i for i in range(len(labels)) if bits >> i & 1]
        supported = np.flatnonzero(observed[indices].sum(axis=0) >= math.ceil(coverage * size))
        if len(supported) >= minimum_loci:
            candidates.append(dict(labels=[ordered[i] for i in indices],
                                   supporting_loci=supported.tolist()))
    candidates.sort(key=lambda b:(-len(b['labels']), -len(b['supporting_loci']), b['labels']))
    return candidates


def disjoint_blocks(candidates):
    used, result = set(), []
    for block in candidates:
        members = set(block['labels'])
        if len(members) != len(block['labels']):
            raise ValueError('Duplicate block member')
        if members & used:
            continue
        used.update(members); result.append(block)
    return result


def reachable_quartets(labels, quartets, blocks):
    """Union of the >=3-in-one-block predicate; also works as a pool bound."""
    quartets = np.asarray(quartets)
    if len(labels) != len(set(labels)) or quartets.ndim != 2 or quartets.shape[1] != 4:
        raise ValueError('Unique labels and four-index rows required')
    if not np.issubdtype(quartets.dtype, np.integer) or (quartets < 0).any() or (quartets >= len(labels)).any():
        raise ValueError('Quartet index outside label set')
    if len(quartets) and (np.diff(np.sort(quartets, axis=1), axis=1) == 0).any():
        raise ValueError('Each quartet must have four different leaves')
    lookup = {s:i for i,s in enumerate(labels)}
    reachable = np.zeros(len(quartets), dtype=bool)
    for block in blocks:
        membership = np.zeros(len(labels), dtype=bool)
        membership[[lookup[s] for s in block['labels'] if s in lookup]] = True
        reachable |= membership[quartets].sum(axis=1) >= 3
    return reachable
