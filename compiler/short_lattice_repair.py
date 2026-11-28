"""Exact one/two-direction repair by active-facet bitset intersections.

This is exhaustive only for the supplied signed unit directions, not the
whole integer lattice. Exclusion traces retain the rows covering each left
direction's right partners so a separate auditor can replay the finite claim.
"""
import time
import numpy as np


def canonical_directions(*bases):
    rows = set()
    width = None
    for basis in bases:
        a = np.asarray(basis)
        if a.ndim != 2 or not np.issubdtype(a.dtype, np.integer):
            raise ValueError('literal integer direction rows required')
        if width is not None and width != a.shape[1]:
            raise ValueError('direction dimensions differ')
        width = a.shape[1]
        for row in a:
            values = tuple(map(int, row))
            nonzero = next((v for v in values if v), 0)
            if nonzero:
                rows.add(values if nonzero > 0 else tuple(-v for v in values))
    if not rows or len(rows) > 1024 or width > 2048:
        raise ValueError('bounded nonzero direction set required')
    return np.asarray(sorted(rows), dtype=np.int64)


def native_cap_rows(directions, point, cap):
    D, q = np.asarray(directions), np.asarray(point)
    if D.ndim != 2 or q.shape != (D.shape[1],) or not 1 <= cap <= 128:
        raise ValueError('matching native directions, point and coefficient cap required')
    # The constant is not a physical QUBO coefficient; deliberately uncapped.
    return np.vstack((-D[:, :-1].T, D[:, :-1].T)), np.r_[cap - q[:-1], cap + q[:-1]]


def enumerate_repairs(rows, slack, seconds=30, maximum_pairs=4096):
    A = np.asarray(rows)
    s = np.asarray(slack)
    if (A.ndim != 2 or s.shape != (len(A),) or not np.issubdtype(A.dtype, np.integer)
            or not np.issubdtype(s.dtype, np.integer) or not 1 <= A.shape[1] <= 1024
            or len(A) > 20000 or not .01 <= seconds <= 90 or not 1 <= maximum_pairs <= 20000
            or max((abs(int(v)) for v in A.flat), default=0) > 10**7
            or max((abs(int(v)) for v in s), default=0) > 10**9):
        raise ValueError('bounded exact facet signatures required')
    began = time.monotonic()
    A = A.astype(np.int64)
    s = s.astype(np.int64)
    image = np.c_[A, -A]
    count = image.shape[1]
    extent = np.max(np.abs(A), axis=1)
    relevant = np.flatnonzero(s < 2 * extent)
    # Floating arithmetic affects ordering only, never inequality decisions.
    relevant = relevant[np.argsort(s[relevant] / (extent[relevant] + 1), kind='stable')]
    singles = []
    single_witnesses = []
    for j in range(count):
        bad = np.flatnonzero(s + image[:, j] < 0)
        single_witnesses.append(int(bad[0]) if len(bad) else None)
        if not len(bad):
            singles.append(j)
    result = dict(signed_directions=count, relevant_rows=len(relevant), single_repairs=singles,
                  zero_move_feasible=bool(np.all(s >= 0)),
                  single_exclusion_rows=single_witnesses, pair_repairs=[], left_exclusion_rows=[],
                  complete=False, finite_family_only=True)
    cache = {}
    all_bits = (1 << count) - 1
    for left in range(count):
        if time.monotonic() - began >= seconds:
            break
        partners = all_bits ^ ((1 << left) - 1)
        used = []
        for r in relevant:
            row = int(r)
            threshold = -int(s[row]) - int(image[row, left])
            key = (row, threshold)
            mask = cache.get(key)
            if mask is None:
                mask = int.from_bytes(np.packbits(image[row] >= threshold, bitorder='little').tobytes(), 'little')
                if len(cache) >= 100000:
                    cache.clear()
                cache[key] = mask
            next_partners = partners & mask
            if next_partners != partners:
                used.append(row)
            partners = next_partners
            if not partners:
                break
        result['left_exclusion_rows'].append(used)
        while partners:
            bit = partners & -partners
            result['pair_repairs'].append([left, bit.bit_length() - 1])
            partners ^= bit
            if len(result['pair_repairs']) >= maximum_pairs:
                result.update(solution_limit_reached=True, seconds=time.monotonic() - began)
                return result
    result.update(complete=len(result['left_exclusion_rows']) == count,
                  seconds=time.monotonic() - began)
    return result
