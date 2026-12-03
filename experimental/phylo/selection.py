"""Frozen distance-component water filling, independent of reference trees."""
import collections
import heapq

import numpy as np


def balanced_order(extra_order, components, required, seed):
    rng = np.random.default_rng(seed + 1000000)
    groups = collections.defaultdict(list)
    for index in extra_order:
        groups[int(components[index])].append(int(index))
    for group in groups.values():
        group.reverse()
    present = collections.Counter(int(components[i]) for i in required)
    heap = [(present[group], float(rng.random()), group) for group in sorted(groups)]
    heapq.heapify(heap)
    output = []
    while heap:
        count, priority, group = heapq.heappop(heap)
        output.append(groups[group].pop())
        if groups[group]:
            heapq.heappush(heap, (count + 1, priority, group))
    return np.array(output, dtype=np.int64)


def select_backbone(components, budget, seed):
    if not 4 <= budget <= len(components):
        raise ValueError('Backbone size must be between 4 and the number of samples')
    order = np.random.default_rng(seed).permutation(len(components))
    return np.sort(balanced_order(order, components, [], seed)[:budget])


def random_backbone(size, budget, seed):
    """Uniform subset without consulting components or reference taxonomy."""
    if not 4 <= budget <= size:
        raise ValueError('Backbone size must be between 4 and the number of samples')
    return np.sort(np.random.default_rng(seed).permutation(size)[:budget])


def proportional_quotas(components, budget):
    """Hamilton quotas: floor(B*n_c/N), then largest INTEGER remainders.

    Ties are resolved by ascending canonical component ID, independent of seed.
    There is no minimum quota: small components can receive zero representatives.
    """
    groups, counts = np.unique(components, return_counts=True)
    if not 4 <= budget <= len(components):
        raise ValueError('Backbone size must be between 4 and the number of samples')
    numerators = counts.astype(np.int64) * int(budget)
    quotas, remainder = np.divmod(numerators, len(components))
    priority = np.lexsort((groups, -remainder))
    quotas[priority[:int(budget - quotas.sum())]] += 1
    return {int(group): int(quota) for group, quota in zip(groups, quotas)}


def proportional_backbone(components, budget, seed):
    quotas = proportional_quotas(components, budget)
    selected = []
    for index in np.random.default_rng(seed).permutation(len(components)):
        group = int(components[index])
        if quotas[group]:
            selected.append(int(index))
            quotas[group] -= 1
    if len(selected) != budget:
        raise AssertionError('Proportional quotas were not fulfilled')
    return np.sort(np.array(selected, dtype=np.int64))
