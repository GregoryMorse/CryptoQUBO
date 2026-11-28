"""Select count+two-Boolean-port relations modulo arbitrary old-wire parity.

An exact row-parity contradiction rejects MANY port pairs at once. This
targets arbitrary local truth tables,not only count-bit readouts or MAJ.
A positive is FUNCTIONAL LABELABILITY ONLY;local QUBO synthesis still
has to close it. Every negative cut is replayed on original physical rows.
"""
import time
import numpy as np


class GroupProblem:
    def __init__(self, B, target, *, maximum_groups=64):
        B = np.asarray(B, dtype=np.int64)
        if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
                or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)):
            raise ValueError('bounded literal physical chart/carry required')
        self.B = B
        self.target = target
        if type(maximum_groups) is not int or maximum_groups not in (64, 128, 256):
            raise ValueError('explicit64/128/256 bounded grouping family required')
        self.maximum_groups = maximum_groups
        self.words = list(map(int, B.astype(np.uint64) @ (np.uint64(1) << np.arange(B.shape[1], dtype=np.uint64))))

    def solve(self, keys):
        keys = np.asarray(keys)
        if keys.shape != (len(self.B),) or keys.dtype.kind not in 'iu' or np.any((keys < 0) | (keys >= self.maximum_groups)):
            raise ValueError('aligned exact grouping within the explicitly declared class budget required')
        representatives = [-1] * self.maximum_groups
        basis = {}
        for i, (word, key) in enumerate(zip(self.words, keys)):
            key = int(key)
            if representatives[key] == -1:
                representatives[key] = i
                continue
            ref = representatives[key]
            row, rhs, trace = word ^ self.words[ref], ((self.target >> i) ^ (self.target >> ref)) & 1, (1 << i) ^ (1 << ref)
            while row:
                pivot = row.bit_length()-1
                if pivot not in basis:
                    basis[pivot] = row, rhs, trace
                    break
                a, b, c = basis[pivot]
                row ^= a
                rhs ^= b
                trace ^= c
            if not row and rhs:
                selected = [j for j in range(len(self.B)) if trace >> j & 1]
                group_counts = np.bincount(keys[selected].astype(np.int64), minlength=self.maximum_groups)
                if (np.any(self.B[selected].sum(axis=0) % 2) or np.any(group_counts % 2)
                        or (trace & self.target).bit_count() % 2 != 1):
                    raise ValueError('group-relation dual failed original-coordinate/group/carry replay')
                return dict(point=None, witness_rows=selected)
        phase_word = 0
        for pivot, (row, rhs, _trace) in sorted(basis.items()):
            phase_word |= (rhs ^ ((row & phase_word).bit_count() & 1)) << pivot
        table = {}
        for key, ref in enumerate(representatives):
            if ref != -1:
                table[key] = ((self.target >> ref) & 1) ^ ((self.words[ref] & phase_word).bit_count() & 1)
        for i, (word, key) in enumerate(zip(self.words, keys)):
            if (((self.target >> i) & 1) ^ ((word & phase_word).bit_count() & 1)) != table[int(key)]:
                raise ValueError('relation positive failed complete original-care replay')
        return dict(point=dict(phase=[0, *[phase_word >> j & 1 for j in range(self.B.shape[1])]],
                               table={str(k): v for k, v in table.items()}, full_care_identity_verified=True), witness_rows=None)


def cut_pairs(V, counts, rows):
    """Return pairs NOT rejected by this exact grouped row-parity dual."""
    if not rows or len(rows) > 128:
        raise ValueError('bounded nonempty original-row trade required')
    signatures = [sum(int(V[row, j]) << k for k, row in enumerate(rows)) for j in range(V.shape[1])]
    unique = sorted(set(signatures))
    lookup = {s: i for i, s in enumerate(unique)}
    labels = np.asarray([lookup[s] for s in signatures], dtype=int)
    group_masks = [sum(1 << k for k, row in enumerate(rows) if counts[row] == q)
                   for q in sorted(set(map(int, counts[rows])))]
    survives = np.zeros((len(unique), len(unique)), dtype=bool)
    for i, a in enumerate(unique):
        for j in range(i, len(unique)):
            b = unique[j]
            alive = False
            for c in group_masks:
                if any((c & x & y).bit_count() & 1 for x in (a, ~a) for y in (b, ~b)):
                    alive = True
                    break
            survives[i, j] = survives[j, i] = alive
    return survives[labels[:, None], labels[None, :]]


def search(B, target, count_forms, wire_forms, *, seconds=90, maximum_positive=8, count_blocks=1):
    if not .1 <= seconds <= 150 or not 1 <= maximum_positive <= 16 or count_blocks not in (1, 2):
        raise ValueError('bounded relation-port search required')
    problem = GroupProblem(B, target)
    B = problem.B
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    if not 1 <= len(count_forms) <= 128 or not 2 <= len(wire_forms) <= 320:
        raise ValueError('bounded finite count/Boolean port bank required')
    def prepare(forms, height):
        result = {}
        for raw in forms:
            if (len(raw) != A.shape[1] or any(type(v) is not int for v in raw) or sum(map(abs, raw)) >= 2**20):
                raise ValueError('bounded integer-affine input forms required')
            f = min(tuple(raw), (height-raw[0], *[-v for v in raw[1:]]))
            value = A @ np.asarray(f, dtype=np.int64)
            if np.any((value < 0) | (value > height)):
                raise ValueError('port input failed complete-care integer range')
            result[f] = value
        return sorted(result), result
    counts, count_values = prepare(count_forms, 3)
    wires, wire_values = prepare(wire_forms, 1)
    V = np.column_stack([wire_values[f] for f in wires])
    initial = np.triu(np.ones((len(wires), len(wires)), dtype=bool), k=1)
    report = dict(status='count_relation_port_budget_NOT_infeasibility', complete_iterator=False,
                  count_forms=[list(f) for f in counts], wire_forms=[list(f) for f in wires],
                  declared_port_pairs_per_count=int(initial.sum()), records=[], positives=[],
                  count_blocks=count_blocks,
                  exact_group_solve_calls=0, learned_row_trades=0, solver_calls=0,
                  scope='ANY function ofthe declared one/two0..3counts andtwoBoolean readouts fromTHIS bank,moduloANY '
                        'old-coordinate affine parity. Positives are NOT QUBO certificates.')
    started = time.monotonic()
    from itertools import combinations_with_replacement
    count_jobs = ((f,) for f in counts) if count_blocks == 1 else combinations_with_replacement(counts, 2)
    total_jobs = len(counts) if count_blocks == 1 else len(counts)*(len(counts)+1)//2
    report['declared_count_jobs'] = total_jobs
    for fs in count_jobs:
        alive = initial.copy()
        values = sum((4**j * count_values[f] for j, f in enumerate(fs)), np.zeros(len(B), dtype=np.int64))
        record = dict(count_index=len(report['records']), count_forms=[list(f) for f in fs],
                      cuts=[], blocked_positive_pairs=[], completed=False)
        if count_blocks == 2:
            count_only = problem.solve(4*values)
            report['exact_group_solve_calls'] += 1
            if count_only['point'] is not None:
                report['positives'].append(dict(count_forms=[list(f) for f in fs], wire_forms=[],
                                                 port_indices=[], count_only=True, **count_only['point']))
                record['count_only_positive'] = True
                report['records'].append(record)
                report['status'] = 'exact_FULL_CARE_count_only_relation_NEEDS_local_QUBO'
                report['seconds'] = time.monotonic()-started
                return report
            rows = count_only['witness_rows']
            compatibility = cut_pairs(V, values, rows)
            old = int(alive.sum())
            alive &= compatibility
            record['cuts'].append(dict(rows=rows, removed_pairs=old-int(alive.sum()),
                                        original_physical_and_group_parities_replayed=True,
                                        source_is_count_only_obstruction=True))
            report['learned_row_trades'] += 1
        while np.any(alive):
            if time.monotonic()-started >= seconds:
                break
            index = int(np.flatnonzero(alive.ravel())[0])
            i, j = divmod(index, len(wires))
            keys = 4*values + 2*V[:, i] + V[:, j]
            result = problem.solve(keys)
            report['exact_group_solve_calls'] += 1
            if result['point'] is not None:
                report['positives'].append(dict(count_forms=[list(f) for f in fs],
                                                 **({'count_form': list(fs[0])} if count_blocks == 1 else {}),
                                                 wire_forms=[list(wires[i]), list(wires[j])],
                                                 port_indices=[i, j], **result['point']))
                alive[i, j] = False
                record['blocked_positive_pairs'].append([i, j])
                if len(report['positives']) >= maximum_positive:
                    report['status'] = 'exact_FULL_CARE_functional_count_port_candidates_NEED_local_QUBOs'
                    report['records'].append(record)
                    report['seconds'] = time.monotonic()-started
                    return report
                continue
            rows = result['witness_rows']
            compatibility = cut_pairs(V, values, rows)
            if compatibility[i, j]:
                raise ValueError('row trade failed to reject its own source port pair')
            old = int(alive.sum())
            alive &= compatibility
            record['cuts'].append(dict(rows=rows, removed_pairs=old-int(alive.sum()),
                                        original_physical_and_group_parities_replayed=True))
            report['learned_row_trades'] += 1
        record['remaining_pairs'] = int(alive.sum())
        record['completed'] = not np.any(alive)
        report['records'].append(record)
        if time.monotonic()-started >= seconds:
            break
    report['complete_iterator'] = len(report['records']) == total_jobs and all(r['completed'] for r in report['records'])
    if report['complete_iterator']:
        report['status'] = ('exact_finite_count_port_labelability_candidates_NEED_local_QUBOs' if report['positives'] else
                            'exact_finite_count_port_bank_NO_functional_collapse')
    report['seconds'] = time.monotonic()-started
    return report
