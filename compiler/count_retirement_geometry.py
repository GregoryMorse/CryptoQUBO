"""Exact fixed-parent count-output retirement geometry and replay."""
from itertools import combinations
import numpy as np
from compiler.quaternary_carry_fit import data
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def same_parity_affine_phase(first, second):
    """Exact all-integer identity bit1(first)^bit1(second)=affine phase.

    Variable coefficients must have the same parities;constant parity may
    differ. Thus coefficient polishing need not change count geometry.
    """
    if (len(first) != len(second) or not 2 <= len(first) <= 41
            or any(type(v) is not int for v in (*first, *second))
            or any((a-b) % 2 for a, b in zip(first[1:], second[1:]))):
        raise ValueError('aligned integer forms with identical variable parities required')
    delta = (first[0]-second[0]) & 1
    return [((first[0]-second[0]-delta)//2+delta*(second[0] & 1)) & 1,
            *[(((a-b)//2)+delta*(b & 1)) & 1 for a, b in zip(first[1:], second[1:])]]


def prepare(B, forms):
    A, _ = data(B, np.zeros(len(B), dtype=np.int64))
    n = A.shape[1]-1
    forms = tuple(tuple(f) for f in forms)
    if (not 1 <= len(forms) <= 8 or any(len(f) != n+1 or any(type(v) is not int for v in f)
            or sum(map(abs, f)) >= 2**20 for f in forms)):
        raise ValueError('bounded exact independent count forms required')
    values = [A@np.asarray(f, dtype=np.int64) for f in forms]
    if any(np.any((v < 0) | (v > 3)) for v in values):
        raise ValueError('source count outside0..3 on the complete supplied care')
    columns = [bit_column(A[:, i+1]) for i in range(n)]
    affine = BinarySpan(((1 << len(A))-1, *columns))
    quadratic = [affine.reduce(columns[i] & columns[j])[0] for i, j in combinations(range(n), 2)]
    old = [affine.reduce(bit_column(v//2))[0] for v in values]
    space = BinarySpan(quadratic)
    if any(space.reduce(v)[0] for v in old):
        raise ValueError('integer bit1 source not in the complete quadratic care span')
    pivots = sorted(space.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if len(BinarySpan(tuple(compact(v[0]) for v in space.basis.values())).basis) != len(pivots):
        raise ValueError('quadratic quotient projection not injective')
    return dict(A=A, forms=forms, values=values, affine=affine,
                quadratic=[compact(v) for v in quadratic], old=[compact(v) for v in old],
                quotient_dimension=len(pivots), variables=n)


def affine_dependency(geometry):
    """Largest free retirement among at most8 existing count outputs."""
    old = geometry['old']
    choices = []
    for mask in range(1, 1 << len(old)):
        value = 0
        for j, column in enumerate(old):
            if mask >> j & 1:
                value ^= column
        if not value:
            choices.append(mask)
    if not choices:
        return None
    mask = min(choices, key=lambda v: (-v.bit_count(), v))
    return [j for j in range(len(old)) if mask >> j & 1]


def replay(geometry, selected, replacement=None):
    n = geometry['variables']
    if not selected or len(set(selected)) != len(selected) or any(type(j) is not int or not 0 <= j < len(geometry['old']) for j in selected):
        raise ValueError('nonempty distinct source count selectors required')
    parity = sum(geometry['values'][j]//2 for j in selected) % 2
    if replacement is not None:
        if len(replacement) != n+1 or any(type(v) is not int for v in replacement) or sum(map(abs, replacement)) >= 2**20:
            raise ValueError('aligned bounded exact replacement count required')
        S = geometry['A']@np.asarray(replacement, dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('replacement count outside0..3 on supplied care')
        parity ^= S//2
    remainder, phase = geometry['affine'].reduce(bit_column(parity))
    if remainder:
        raise ValueError('count retirement is not an affine parity identity on full care')
    return [phase >> i & 1 for i in range(n+1)]
