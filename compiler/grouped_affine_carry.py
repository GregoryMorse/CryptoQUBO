"""Exact carry collapse to a finite grouping, modulo a free old-wire parity.

Decide H(x) = phi(x) XOR g(group(x)), with arbitrary GF(2)-affine phi
on the EXISTING physical coordinates and arbitrary Boolean g. A positive
is a labelability identity, not a QUBO construction. A negative carries a
row-parity witness independently annihilating every coordinate and group.
"""
import numpy as np


def solve(B, target, groups):
    B = np.asarray(B)
    if (B.ndim != 2 or B.dtype.kind not in 'biu' or not 1 <= len(B) <= 8192
            or not 1 <= B.shape[1] <= 40 or np.any((B != 0) & (B != 1))
            or type(target) is not int or not 0 <= target < 1 << len(B)
            or len(groups) != len(B)):
        raise ValueError('bounded literal Boolean chart and aligned grouping required')
    keys = []
    for group in groups:
        if (not isinstance(group, (tuple, list)) or not 1 <= len(group) <= 8
                or any(type(v) is not int or abs(v) >= 2**30 for v in group)):
            raise ValueError('small exact integer tuple group keys required')
        keys.append(tuple(group))
    words = [sum(int(v) << j for j, v in enumerate(row)) for row in B]
    representatives = {}
    basis = {}
    report = dict(status='grouped_affine_labelability_running', groups=len(set(keys)),
                  physical_coordinates=B.shape[1], rows=len(B), point=None, witness=None,
                  optimization_solver_calls=0, catalog_feasibility_decided=False,
                  scope='THIS grouping and old-coordinate affine parity,not all QUBOs.')
    for row, (word, key) in enumerate(zip(words, keys)):
        ref = representatives.setdefault(key, row)
        difference = word ^ words[ref]
        rhs = ((target >> row) ^ (target >> ref)) & 1
        trace = (1 << row) ^ (1 << ref)
        while difference:
            pivot = difference.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (difference, rhs, trace)
                break
            other, value, provenance = basis[pivot]
            difference ^= other
            rhs ^= value
            trace ^= provenance
        if not difference and rhs:
            selected = [i for i in range(len(B)) if trace >> i & 1]
            if not selected or np.any(B[selected].sum(axis=0) % 2):
                raise ValueError('dual does not annihilate every original physical coordinate')
            counts = {}
            for i in selected:
                counts[keys[i]] = counts.get(keys[i], 0) ^ 1
            if any(counts.values()) or (trace & target).bit_count() % 2 != 1:
                raise ValueError('dual does not annihilate groups or separate the carry')
            report.update(status='exact_grouped_affine_labelability_UNSAT', rank=len(basis),
                          witness=dict(rows=selected, physical_coordinate_parities_all_zero=True,
                                       every_group_indicator_parity_zero=True, carry_parity=1))
            return report
    phase = 0
    for pivot, (difference, rhs, _trace) in sorted(basis.items()):
        bit = rhs ^ ((difference & phase).bit_count() & 1)
        phase |= bit << pivot
    values = {key: ((target >> ref) & 1) ^ ((words[ref] & phase).bit_count() & 1)
              for key, ref in representatives.items()}
    if any((((target >> i) & 1) ^ ((word & phase).bit_count() & 1)) != values[key]
           for i, (word, key) in enumerate(zip(words, keys))):
        raise ValueError('grouped affine positive lost complete-care identity')
    report.update(status='exact_grouped_affine_labelability_SAT', rank=len(basis),
                  point=dict(phase=[0, *[phase >> j & 1 for j in range(B.shape[1])]],
                             group_values=[dict(key=list(k), value=v) for k, v in sorted(values.items())],
                             complete_care_identity_verified=True))
    return report
