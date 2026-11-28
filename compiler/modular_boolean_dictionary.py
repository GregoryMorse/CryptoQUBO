"""Exact Boolean functions in a small prime-field affine column span.

Boolean values on independent rows determine a function uniquely. Thus the
enumeration has 2**rank patterns, not p**rank coefficient choices. A canonical
coefficient vector is returned; null-space representations are not enumerated.
This is a coordinate dictionary, not a quadratic-separator theorem.
"""
from __future__ import annotations

import numpy as np
from sympy import isprime


def rref_mod_prime(matrix, prime):
    """Return an exact reduced matrix and pivot columns over F_prime."""
    if type(prime) is not int or not 2 <= prime <= 4093 or not isprime(prime):
        raise ValueError('a prime field of size at most4093 is required')
    original = np.asarray(matrix)
    if original.ndim != 2 or original.dtype.kind not in 'biu':
        raise ValueError('a two-dimensional integer matrix is required')
    work = original.astype(np.int64) % prime
    pivots = []
    for column in range(work.shape[1]):
        row = len(pivots)
        candidates = np.flatnonzero(work[row:, column])
        if not len(candidates):
            continue
        chosen = row + int(candidates[0])
        work[[row, chosen]] = work[[chosen, row]]
        work[row] = work[row] * pow(int(work[row, column]), -1, prime) % prime
        factors = work[:, column].copy()
        factors[row] = 0
        work = (work - factors[:, None] * work[row]) % prime
        pivots.append(column)
        if len(pivots) == work.shape[0]:
            break
    return work, pivots


def Boolean_modular_affine_family(bits, prime, *, maximum_rank=16, batch=256,
                                  maximum_functions=None):
    """Enumerate every nonconstant Boolean function, once up to output NOT.

    The first row's value is normalized to zero. Completeness concerns function
    truth columns on these rows, not coefficient representations when the source
    affine columns are dependent. The modulus must be prime, not a prime power.
    """
    bits = np.asarray(bits)
    width_limit = 15 if maximum_rank <= 16 else 19
    if (bits.ndim != 2 or not len(bits) or len(bits)>4096 or bits.shape[1] > width_limit or
            bits.dtype.kind not in 'biu' or np.any((bits != 0) & (bits != 1))):
        raise ValueError('nonempty Boolean rows exceed the declared small/wide coordinate guard')
    if not 1 <= maximum_rank <= 20 or not 1 <= batch <= 1024:
        raise ValueError('bounded rank and enumeration batch required')
    if maximum_functions is not None and not 1<=maximum_functions<=65536:
        raise ValueError('bounded Boolean-function output count required')
    if maximum_rank>16 and maximum_functions is None:
        raise ValueError('wide dictionary requires an explicit Boolean-function output cap')
    B = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
    _, columns = rref_mod_prime(B, prime)
    basis = B[:, columns]
    _, rows = rref_mod_prime(basis.T, prime)
    rank = len(columns)
    if not 1 <= rank <= maximum_rank:
        raise ValueError('modular dictionary rank exceeds the declared bound')
    minor = basis[rows]
    reduced, pivots = rref_mod_prime(
        np.column_stack((minor, np.eye(rank, dtype=np.int64))), prime)
    if pivots[:rank] != list(range(rank)) or not np.array_equal(reduced[:, :rank], np.eye(rank, dtype=np.int64)):
        raise AssertionError('independent modular minor was not invertible')
    inverse = reduced[:, rank:]
    evaluation = basis @ inverse % prime
    answers = []
    for start in range(0, 1 << rank, batch):
        patterns = ((np.arange(start, min(start + batch, 1 << rank), dtype=np.int64)[:, None]
                    >> np.arange(rank)) & 1).T
        values = evaluation @ patterns % prime
        keep = np.all((values == 0) | (values == 1), axis=0)
        keep &= (values[0] == 0) & np.any(values != 0, axis=0)
        coefficients = inverse @ patterns[:, keep] % prime
        for index, truth in enumerate(values[:, keep].T):
            coefficient = np.zeros(B.shape[1], dtype=np.int64)
            coefficient[columns] = coefficients[:, index]
            if not np.array_equal(B @ coefficient % prime, truth):
                raise AssertionError('modular Boolean dictionary identity failed')
            answers.append((coefficient, truth.astype(np.int8)))
            if maximum_functions is not None and len(answers)>maximum_functions:
                raise ValueError('Boolean dictionary exceeds the explicit function cap; completeness not claimed')
    answers.sort(key=lambda r: (int(np.count_nonzero(r[0][1:])),
                               int(np.minimum(r[0], (-r[0]) % prime).sum()), tuple(r[0])))
    return answers, dict(
        affine_span_rank=rank, source_coordinate_basis_columns=columns, pivot_rows=rows,
        coefficient_denominator=1, coefficient_field_modulus=prime,
        Boolean_functions_up_to_NOT=len(answers),
        Boolean_function_enumeration_complete_in_source_affine_span=True,
        affine_span_meaning='column span over the exact prime field, not the reals',
        coefficient_representations_complete=bool(rank == B.shape[1]),
        pivot_Boolean_patterns=1 << rank,
        quadratic_separator_feasibility_NOT_implied=True)


def nullspace_mod_prime(matrix, prime):
    """Exact row basis for the right nullspace, including a zero-row input."""
    reduced, pivots = rref_mod_prime(matrix, prime)
    free = [j for j in range(reduced.shape[1]) if j not in pivots]
    result = np.zeros((len(free), reduced.shape[1]), dtype=np.int64)
    for i, column in enumerate(free):
        result[i, column] = 1
        for row, pivot in enumerate(pivots):
            result[i, pivot] = -reduced[row, column] % prime
    if np.any(np.asarray(matrix, dtype=np.int64) @ result.T % prime):
        raise AssertionError('modular nullspace identity failed')
    return result


def independent_column_readout(columns, targets, prime):
    """Solve columns * coefficients = targets exactly, or return None.

    The supplied columns must be independent. This is a small field solve,
    not an integer optimizer or a quadratic-energy construction.
    """
    columns = np.asarray(columns, dtype=np.int64) % prime
    targets = np.asarray(targets, dtype=np.int64) % prime
    if columns.ndim != 2 or targets.ndim != 2 or len(columns) != len(targets):
        raise ValueError('compatible two-dimensional field matrices required')
    rank = columns.shape[1]
    _, rows = rref_mod_prime(columns.T, prime)
    if len(rows) != rank:
        raise ValueError('readout columns must be independent')
    augmented = np.column_stack((columns[rows], targets[rows]))
    reduced, pivots = rref_mod_prime(augmented, prime)
    if pivots[:rank] != list(range(rank)):
        raise AssertionError('independent readout minor failed')
    answer = reduced[:, rank:]
    return answer if np.array_equal(columns @ answer % prime, targets) else None
