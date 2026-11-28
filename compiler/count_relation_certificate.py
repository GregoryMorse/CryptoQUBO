"""Independent moment-tile replay of finite count/port exclusion receipts.

For a row-parity trade D,all four quadrant counts of a Boolean port pair
are even iff the count-group size,its two first moments and its pair
moment are even. This checker uses those matrix moments,NOT the searcher's
signature-table cut implementation. It checks original-coordinate/carry
parities and full coverage of every declared count/port combination.
"""
from itertools import combinations_with_replacement
import numpy as np


def rejected_pairs(V, counts, rows):
    reject = np.ones((V.shape[1], V.shape[1]), dtype=bool)
    for value in sorted(set(map(int, counts[rows]))):
        selected = [i for i in rows if counts[i] == value]
        if len(selected) & 1:
            return np.zeros_like(reject)
        X = np.asarray(V[selected], dtype=np.uint16)
        first = (X.sum(axis=0) & 1).astype(bool)
        second = ((X.T @ X) & 1).astype(bool)
        reject &= ~first[:, None] & ~first[None, :] & ~second
    return reject


def replay(B, target, result):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or not result.get('complete_iterator') or result.get('positives')
            or result.get('count_blocks', 1) not in (1, 2)):
        raise ValueError('complete negative finite-family receipt on exact Boolean care required')
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    forms, wires = result['count_forms'], result['wire_forms']
    if (not 1 <= len(forms) <= 128 or not 2 <= len(wires) <= 320
            or forms != sorted(forms) or wires != sorted(wires)
            or len({tuple(f) for f in forms}) != len(forms) or len({tuple(f) for f in wires}) != len(wires)):
        raise ValueError('distinct bounded canonical source banks required')
    def values(bank, height):
        if any(len(f) != A.shape[1] or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20 for f in bank):
            raise ValueError('invalid exact affine port source')
        V = A @ np.asarray(bank, dtype=np.int64).T
        if np.any((V < 0) | (V > height)):
            raise ValueError('source forms fail complete-care range')
        return V
    C, V = values(forms, 3), values(wires, 1)
    blocks = result.get('count_blocks', 1)
    expected = [(i,) for i in range(len(forms))] if blocks == 1 else list(combinations_with_replacement(range(len(forms)), 2))
    if len(result['records']) != len(expected) or len(expected) > 10000:
        raise ValueError('receipt omits count combinations')
    pair_count = len(wires)*(len(wires)-1)//2
    if result['declared_port_pairs_per_count'] != pair_count:
        raise ValueError('declared port-pair coverage is inconsistent')
    cuts = 0
    duals_checked = set()
    for index, (record, indices) in enumerate(zip(result['records'], expected)):
        if (record['count_index'] != index or not record.get('completed') or record.get('remaining_pairs') != 0
                or record.get('blocked_positive_pairs') or len(record['cuts']) > 2048
                or 'count_forms' in record and record['count_forms'] != [forms[i] for i in indices]):
            raise ValueError('incomplete or mismatched count-job coverage')
        counts = sum((4**k * C[:, i] for k, i in enumerate(indices)), np.zeros(len(B), dtype=np.int64))
        alive = np.triu(np.ones((len(wires), len(wires)), dtype=bool), k=1)
        for cut in record['cuts']:
            rows = cut['rows']
            if (not 1 <= len(rows) <= 128 or len(set(rows)) != len(rows)
                    or any(type(i) is not int or not 0 <= i < len(B) for i in rows)):
                raise ValueError('invalid row-parity trade support')
            key = tuple(rows)
            if key not in duals_checked:
                if (np.any(B[rows].sum(axis=0) % 2)
                        or sum(target >> i & 1 for i in rows) % 2 != 1):
                    raise ValueError('row trade does not annihilate physical coordinates and separate carry')
                duals_checked.add(key)
            previous = int(alive.sum())
            alive &= ~rejected_pairs(V, counts, rows)
            if previous-int(alive.sum()) != cut['removed_pairs']:
                raise ValueError('independent moment replay disagrees with claimed batch removal')
            cuts += 1
            if cuts > 100000:
                raise ValueError('finite certificate replay work guard reached')
        if np.any(alive):
            raise ValueError('row trades do not cover every declared port pair')
    return dict(status='independently_verified_finite_count_relation_exclusion', count_blocks=blocks,
                count_jobs=len(expected), port_pairs_per_count=pair_count,
                count_port_combinations_covered=len(expected)*pair_count,
                exact_row_trades_replayed=cuts, distinct_physical_duals_replayed=len(duals_checked),
                every_source_form_range_verified_on_complete_care=True,
                every_declared_combination_covered=True,
                proof_method='independent first/second-moment tiles of each original-row trade',
                scope='Only the declared count/readout banks and count-block count;NOT all compact QUBOs.')
