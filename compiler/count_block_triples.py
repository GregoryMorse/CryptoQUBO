"""Exact solver-free three-count functional recognition with tensor trade cuts.

The carry may be ANY function of three existing0..3counts plus ANY old
physical affine parity. Small row trades reject whole triples at once.
No assumption about a count-bit readout or a local QUBO cell is made.
"""
from itertools import combinations
import time
import numpy as np
from compiler.count_relation_ports import GroupProblem


def rejected_triples(C, rows):
    partitions = []
    for j in range(C.shape[1]):
        pieces = tuple(sorted(sum(1 << k for k, row in enumerate(rows) if C[row, j] == q)
                              for q in sorted(set(map(int, C[rows, j])))))
        partitions.append(None if any(p.bit_count() & 1 for p in pieces) else pieces)
    classes = sorted({p for p in partitions if p is not None})
    lookup = {p: i for i, p in enumerate(classes)}
    # The last class is the always-surviving individually odd partition.
    labels = np.asarray([lookup.get(p, len(classes)) for p in partitions], dtype=int)
    reject = np.zeros((len(classes)+1,)*3, dtype=bool)
    for a, x in enumerate(classes):
        for b in range(a, len(classes)):
            y = classes[b]
            join = tuple(p & q for p in x for q in y if p & q)
            if any(p.bit_count() & 1 for p in join):
                continue
            for c in range(b, len(classes)):
                z = classes[c]
                if any((p & q).bit_count() & 1 for p in join for q in z):
                    continue
                for order in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                    reject[order] = True
    return reject[labels[:, None, None], labels[None, :, None], labels[None, None, :]]


def search(B, target, forms, *, seconds=90, maximum_trades=4096):
    if not .1 <= seconds <= 150 or not 1 <= maximum_trades <= 10000:
        raise ValueError('bounded three-count trade search required')
    context = GroupProblem(B, target)
    B = context.B
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    if not 3 <= len(forms) <= 128:
        raise ValueError('bounded bank of at least three0..3counts required')
    canonical = set()
    for f in forms:
        if len(f) != A.shape[1] or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('bounded exact affine count source required')
        canonical.add(min(tuple(f), (3-f[0], *[-v for v in f[1:]])))
    forms = sorted(canonical)
    C = A @ np.asarray(forms, dtype=np.int64).T
    if np.any((C < 0) | (C > 3)) or len(forms) < 3:
        raise ValueError('three-count bank fails full-care range/distinctness')
    n = len(forms)
    alive = np.zeros((n, n, n), dtype=bool)
    for i, j, k in combinations(range(n), 3):
        alive[i, j, k] = True
    report = dict(status='three_count_trade_budget_NOT_infeasibility', point=None,
                  count_forms=[list(f) for f in forms], declared_distinct_count_triples=int(alive.sum()),
                  cuts=[], exact_group_solve_calls=0, complete_iterator=False, solver_calls=0,
                  scope='ANY function ofthree DISTINCT counts fromTHIS bank,moduloANY old-coordinate phase. '
                        'A functional point is NOT yet a QUBO leaf.')
    started = time.monotonic()
    while np.any(alive) and len(report['cuts']) < maximum_trades and time.monotonic()-started < seconds:
        flat = int(np.flatnonzero(alive.ravel())[0])
        i, rem = divmod(flat, n*n)
        j, k = divmod(rem, n)
        keys = C[:, i]+4*C[:, j]+16*C[:, k]
        result = context.solve(keys)
        report['exact_group_solve_calls'] += 1
        if result['point'] is not None:
            report.update(status='exact_FULL_CARE_three_count_function_NEEDS_local_QUBO',
                          point=dict(count_forms=[list(forms[t]) for t in (i, j, k)],
                                     source_indices=[i, j, k], **result['point']))
            break
        rows = result['witness_rows']
        reject = rejected_triples(C, rows)
        if not reject[i, j, k]:
            raise ValueError('tensor trade did not reject its own source triple')
        removed = np.flatnonzero((alive & reject).ravel())
        report['cuts'].append(dict(rows=rows, removed_triple_flat_indices=list(map(int, removed)),
                                    original_physical_and_carry_parities_replayed=True))
        alive &= ~reject
    report['remaining_triples'] = int(alive.sum())
    if not np.any(alive):
        report.update(complete_iterator=True, status='finite_three_count_function_bank_excluded_by_exact_row_trades')
    report['seconds'] = time.monotonic()-started
    return report


def replay(B, target, result):
    B = np.asarray(B, dtype=np.int64)
    if not result.get('complete_iterator') or result.get('point') is not None:
        raise ValueError('complete negative three-count receipt required')
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    forms = result['count_forms']
    if not 3 <= len(forms) <= 128 or any(len(f) != A.shape[1] or any(type(v) is not int for v in f) for f in forms):
        raise ValueError('bounded exact source count forms required')
    C = A @ np.asarray(forms, dtype=np.int64).T
    if np.any((C < 0) | (C > 3)):
        raise ValueError('source count range failed')
    n = len(forms)
    expected = {i*n*n+j*n+k for i, j, k in combinations(range(n), 3)}
    covered = set()
    for cut in result['cuts']:
        rows = cut['rows']
        if (not rows or len(set(rows)) != len(rows) or any(type(i) is not int or not 0 <= i < len(B) for i in rows)
                or np.any(B[rows].sum(axis=0) % 2) or sum(target >> i & 1 for i in rows) % 2 != 1):
            raise ValueError('original row trade does not annihilate physical coordinates/separate carry')
        # Independent direct XOR of literal one-hot GROUP KEYS for each
        # removed triple,not the searcher's partition/tensor table.
        for flat in cut['removed_triple_flat_indices']:
            if type(flat) is not int or flat not in expected or flat in covered:
                raise ValueError('invalid or repeated triple coverage')
            i, rem = divmod(flat, n*n)
            j, k = divmod(rem, n)
            parity = 0
            for row in rows:
                parity ^= 1 << int(C[row, i]+4*C[row, j]+16*C[row, k])
            if parity:
                raise ValueError('literal group parity does not validate triple rejection')
            covered.add(flat)
    if covered != expected or len(covered) != result['declared_distinct_count_triples']:
        raise ValueError('three-count coverage incomplete')
    return dict(status='independently_verified_finite_three_count_exclusion',
                covered_distinct_count_triples=len(covered), row_trades=len(result['cuts']),
                proof_method='direct literal group-key XOR,independent of partition tensor code',
                scope='Only this count bank and three-count input architecture,not all compact QUBOs.')
