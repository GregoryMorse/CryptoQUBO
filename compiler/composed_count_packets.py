"""Solver-free composition of verified 0..3 counts into a binary counter.

Search one/two counts of total coefficient mass<=5,then three DISTINCT
counts with masses(1,1,3)/(1,2,2). All output roots are P(S-2u-4v-8w).
Small complete-rank care restrictions are exact NECESSARY filters only;
every positive is independently replayed on ALL original care rows.
"""
from itertools import combinations, combinations_with_replacement
import time
import numpy as np
from compiler.current_care_technology import pack
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.three_output_count_projection import parity
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def add_planes(a, b):
    carry = 0
    output = []
    for x, y in zip(a, b):
        output.append(x ^ y ^ carry)
        carry = (x & y) | (carry & (x ^ y))
    return tuple(output)


def admit_count(B, target, form, problem, *, signal_mask=7):
    A, N, D = (problem[k] for k in ('A', 'numerator', 'denominator'))
    B = np.asarray(B, dtype=np.int64)
    if (type(signal_mask) is not int or not 1 <= signal_mask <= 7
            or len(form) != A.shape[1] or any(type(v) is not int for v in form)
            or sum(map(abs, form)) >= 2**20 or not np.array_equal(B, A[:, 1:])):
        raise ValueError('aligned bounded exact count form required')
    S = A @ np.asarray(form, dtype=np.int64)
    if np.any((S < 0) | (S > 15)):
        return None
    columns = [(1 << len(B))-1, *map(pack, B.T)]
    original_signal = np.zeros(len(B), dtype=np.int64)
    for j in range(3):
        if signal_mask >> j & 1:
            original_signal ^= (S >> (j+1)) & 1
    phase_word = coordinates_if_in_span(BinarySpan(tuple(columns)).basis, target ^ pack(original_signal))
    if phase_word is None:
        return None
    phase = np.asarray([phase_word >> j & 1 for j in range(A.shape[1])], dtype=np.int64)
    root = np.asarray(form, dtype=np.int64).copy()
    fresh, reused = [], []
    signal = np.zeros(len(B), dtype=np.int64)
    for bit in (1, 2, 3):
        digit = (S >> bit) & 1
        numerator = N @ digit[np.asarray(problem['minor_rows'])]
        readout = None
        if not np.any(numerator % D):
            f = numerator // D
            if np.array_equal(A @ f, digit):
                readout = f
        if readout is None:
            active = signal_mask >> (bit-1) & 1
            fresh.append((1 << bit, digit, active))
            if active:
                signal ^= digit
        else:
            root -= (1 << bit) * readout
            if signal_mask >> (bit-1) & 1:
                phase = (phase + readout) & 1
            reused.append(dict(weight=1 << bit, integer_affine_Boolean_form=list(map(int, readout))))
    residual = A @ root
    for weight, digit, _active in fresh:
        residual -= weight * digit
    if np.any((residual != 0) & (residual != 1)) or pack(signal ^ ((A @ phase) & 1)) != target:
        raise ValueError('composed counter lost exact root or carry after digit reuse')
    return dict(count_form=list(map(int, root)), original_count_form=list(form),
                weights=[w for w, _d, _a in fresh], output_mask=[a for _w, _d, a in fresh],
                original_signal_mask=signal_mask, circuit_intermediate_outputs=sum(not a for _w, _d, a in fresh),
                phase=list(map(int, phase)),
                physical_output_cost=len(fresh), reused_integer_affine_digits=reused,
                complete_original_care_root_and_carry_verified=True,
                unique_output_code_by_disjoint_adjacent_intervals=True)


def search(B, target, forms, problem, *, seconds=90, include_triples=True, signal_masks=(7,)):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or not 1 <= len(forms) <= 128 or not .1 <= seconds <= 150
            or not isinstance(signal_masks, tuple) or not signal_masks or len(set(signal_masks)) != len(signal_masks)
            or any(type(m) is not int or not 1 <= m <= 7 for m in signal_masks)):
        raise ValueError('bounded exact chart/count-bank recipe search required')
    A = problem['A']
    if not np.array_equal(A[:, 1:], B) or not np.all(A[:, 0] == 1):
        raise ValueError('affine minor must belong to this exact chart')
    canonical = {}
    for raw in forms:
        if (len(raw) != A.shape[1] or any(type(v) is not int for v in raw)
                or sum(map(abs, raw)) >= 2**20):
            raise ValueError('bounded literal 0..3 count forms required')
        f = min(tuple(raw), (3-raw[0], *[-v for v in raw[1:]]))
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('count source failed full-care integer range')
        canonical[f] = values
    forms = sorted(canonical)
    values = [canonical[f] for f in forms]
    rng = np.random.default_rng(2256)
    sample = np.asarray(sorted(set([*map(int, problem['minor_rows']),
                                   *map(int, rng.choice(len(B), min(64, len(B)), replace=False))])), dtype=int)
    sample_full = (1 << len(sample))-1
    columns = (sample_full, *map(pack, B[sample].T))
    span = BinarySpan(tuple(columns))
    if len(span.basis) != A.shape[1]:
        raise ValueError('sample did not preserve the full physical affine rank')
    wanted = pack(np.asarray([target >> int(i) & 1 for i in sample], dtype=np.int64))
    scaled = []
    for v in values:
        low, high = pack(v[sample] & 1), pack((v[sample] >> 1) & 1)
        oriented = []
        for flip in (0, 1):
            a, b = low ^ (sample_full if flip else 0), high ^ (sample_full if flip else 0)
            one, two, four = (a, b, 0, 0), (0, a, b, 0), (0, 0, a, b)
            oriented.append({1: one, 2: two, 3: add_planes(one, two),
                             4: four, 5: add_planes(one, four)})
        scaled.append(oriented)
    constants = [tuple(sample_full if t >> j & 1 else 0 for j in range(4)) for t in range(16)]
    started = time.monotonic()
    report = dict(status='composed_count_recipe_budget_NOT_infeasibility', point=None,
                  complete_iterator=False, source_count_forms=[list(f) for f in forms],
                  count_forms_after_complement_dedup=len(forms), sample_rows=list(map(int, sample)),
                  complete_care_rows=len(B), sample_preserves_entire_affine_rank=True,
                  recipes_tested=0, sample_survivors=0, full_care_rejections=0,
                  signal_masks=list(signal_masks), label_cases_tested=0,
                  stages={}, solver_calls=0, include_triples=include_triples,
                  scope='Only one/two counts of mass<=5 plus three distinct counts with masses113/122 '
                        'fromTHIS verified bank. Complement+phase symmetry is exact,not a radix completeness claim.')
    def consider(planes, indices, weights, flips, offset, stage):
        report['recipes_tested'] += 1
        report['stages'][stage] = report['stages'].get(stage, 0) + 1
        if offset:
            planes = add_planes(planes, constants[offset])
        for signal_mask in signal_masks:
            report['label_cases_tested'] += 1
            signal = 0
            for j in range(3):
                if signal_mask >> j & 1:
                    signal ^= planes[j+1]
            if coordinates_if_in_span(span.basis, wanted ^ signal) is not None:
                report['sample_survivors'] += 1
                form = [0] * A.shape[1]
                form[0] = offset
                for index, weight, flip in zip(indices, weights, flips):
                    f = forms[index] if not flip else (3-forms[index][0], *[-v for v in forms[index][1:]])
                    form = [a + weight * b for a, b in zip(form, f)]
                point = admit_count(B, target, form, problem, signal_mask=signal_mask)
                if point is not None:
                    report.update(point=dict(**point, recipe=dict(indices=list(indices), weights=list(weights),
                                      complements=list(flips), offset=offset, stage=stage)),
                                  status='exact_FULL_CARE_solver_free_composed_count')
                    return True
                report['full_care_rejections'] += 1
        return report['recipes_tested'] % 1024 == 0 and time.monotonic()-started >= seconds
    def finish():
        report['seconds'] = time.monotonic()-started
        return report
    for i in range(len(forms)):
        for weight in range(1, 6):
            for offset in range(16-3*weight):
                if consider(scaled[i][0][weight], (i,), (weight,), (0,), offset, 'one_count'):
                    return finish()
    for i, j in combinations_with_replacement(range(len(forms)), 2):
        for a in range(1, 5):
            for b in range(1, 6-a):
                for flip in (0, 1):
                    planes = add_planes(scaled[i][0][a], scaled[j][flip][b])
                    for offset in range(16-3*(a+b)):
                        if consider(planes, (i, j), (a, b), (0, flip), offset, 'two_counts'):
                            return finish()
    if include_triples:
        weight_patterns = ((1, 1, 3), (1, 3, 1), (3, 1, 1), (1, 2, 2), (2, 1, 2), (2, 2, 1))
        for i, j in combinations(range(len(forms)), 2):
            for a, b, c in weight_patterns:
                for flip_j in (0, 1):
                    partial = add_planes(scaled[i][0][a], scaled[j][flip_j][b])
                    for k in range(j+1, len(forms)):
                        for flip_k in (0, 1):
                            planes = add_planes(partial, scaled[k][flip_k][c])
                            if consider(planes, (i, j, k), (a, b, c), (0, flip_j, flip_k), 0, 'three_counts_mass5'):
                                return finish()
    report.update(complete_iterator=True, status='finite_composed_count_recipe_bank_complete_NO_match')
    return finish()
