"""Exact copy-alias refinements followed by finite affine Boolean gauges.

Every candidate is an exact restriction of its source polynomial. Refining
a forced-copy block keeps some source bits separate: this may avoid merged
couplers above a coefficient cap. No optimizer or new auxiliary is used.
Full-cube semantic auditing still gates publication.
"""
from itertools import product
import numpy as np
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import quotient_candidate, restrict_coefficients, complement_shared_leaf


def partitions(items):
    """Canonical set partitions of a small copy class."""
    items = tuple(items)
    if not items:
        yield (); return
    first, *rest = items
    for partition in partitions(rest):
        yield ((first,), *partition)
        for j in range(len(partition)):
            yield (*partition[:j], (first, *partition[j]), *partition[j + 1:])


def refinements(modulus, entry, extra):
    """All exact partitions at one additional-native-variable budget."""
    base = quotient_candidate(modulus, entry); old = base['aliases']; groups = {}
    for source, (index, _, _) in enumerate(old):
        if index is not None:
            groups.setdefault(index, []).append(source)
    if (type(extra) is not int or not 0 <= extra <= 2
            or any(len(group) > 5 for group in groups.values())):
        raise ValueError('reviewed small copy classes and at most two refinements required')
    blocks = [groups[i] for i in range(base['variables'])]
    choices = [sorted(partitions(group), key=lambda x: (len(x), x)) for group in blocks]

    def walk(i, remaining, selected):
        if i == len(blocks):
            if not remaining:
                yield tuple(selected)
            return
        for choice in choices[i]:
            cost = len(choice) - 1
            if cost <= remaining:
                yield from walk(i + 1, remaining - cost, [*selected, choice])

    for partition in walk(0, extra, []):
        mapping = {}; cursor = 0
        for group_partition in partition:
            for subgroup in group_partition:
                for source in subgroup:
                    mapping[source] = cursor
                cursor += 1
        aliases = [(None, b, s) if i is None else (mapping[j], b, s)
                   for j, (i, b, s) in enumerate(old)]
        decoders = []
        for weights in ((*entry[2], *([0] * len(entry[3]))),
                        (*([0] * len(entry[2])), *entry[3])):
            offset = 0; new = [0] * cursor
            for weight, (i, b, s) in zip(weights, aliases):
                offset += weight * b
                if i is not None:
                    new[i] += weight * s
            decoders.append((offset % modulus, [w % modulus for w in new]))
        q = restrict_coefficients(entry[6], aliases, cursor)
        auxiliaries = sum(not a and not b for a, b in zip(decoders[0][1], decoders[1][1]))
        yield dict(base, variables=cursor, aliases=aliases, coefficients=q,
            left_offset=decoders[0][0], left_weights=decoders[0][1],
            right_offset=decoders[1][0], right_weights=decoders[1][1],
            auxiliary_bits=auxiliaries,
            copy_class_partitions=[[list(s) for s in p] for p in partition],
            additional_native_variables_over_full_quotient=extra)


def best_capped_gauge(leaf, cap=2, batch=4096):
    """Every Boolean complement mask, exact batched integer norm arithmetic."""
    n = leaf['variables']
    if not 0 < n <= 21 or not 1 <= cap <= 64 or not 1 <= batch <= 8192:
        raise ValueError('explicit finite gauge width and coefficient guard')
    constant, linear, pairs = _zero_auxiliary_terms(leaf['coefficients'], n)
    paircap = max(map(abs, pairs.values()), default=0)
    if paircap > cap:
        return dict(status='coupler_magnitude_excludes_all_literal_gauges',
                    masks_enumerated=0, paircap=paircap, candidate=None)
    linear = np.asarray(linear, dtype=np.int64)
    A = np.zeros((n, n), dtype=np.int64)
    for (i, j), value in pairs.items():
        A[i, j] = A[j, i] = value
    pairnnz = sum(v != 0 for v in pairs.values()); pairl1 = sum(map(abs, pairs.values()))
    winner = None; eligible = 0
    for start in range(0, 1 << n, batch):
        words = np.arange(start, min(start + batch, 1 << n), dtype=np.int64)
        bits = (words[:, None] >> np.arange(n)) & 1
        neighbors = bits @ A
        constants = constant + bits @ linear + np.sum(bits * neighbors, axis=1) // 2
        if np.any(constants < 0):
            raise ValueError('source-restricted energy is negative')
        singles = np.abs(linear + neighbors)
        caps = np.maximum(np.maximum(singles.max(axis=1), paircap), constants)
        ids = np.flatnonzero(caps <= cap)
        eligible += len(ids)
        if not len(ids):
            continue
        nnz = np.count_nonzero(singles[ids], axis=1) + pairnnz + (constants[ids] != 0)
        l1 = singles[ids].sum(axis=1) + pairl1 + constants[ids]
        order = np.lexsort((words[ids], l1, nnz, caps[ids])); j = int(order[0]); i = int(ids[j])
        rank = (int(caps[i]), int(nnz[j]), int(l1[j]), int(words[i]))
        if winner is None or rank < winner:
            winner = rank
    candidate = complement_shared_leaf(leaf, winner[-1]) if winner else None
    if candidate is not None:
        q = candidate['coefficients']
        actual = (max(map(abs, q)), sum(v != 0 for v in q), sum(map(abs, q)), winner[-1])
        if actual != winner:
            raise ValueError('batched gauge norm differs from exact substitution')
    return dict(status='all_literal_gauges_enumerated', masks_enumerated=1 << n,
                eligible_masks=eligible, best_rank=winner, candidate=candidate)
