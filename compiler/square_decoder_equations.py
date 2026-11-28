"""Exact finite-field equations for changing both decoders of a square leaf.

The energy and its *complete* zero set stay fixed. Input coordinates may
include old auxiliary bits; output coefficients and both offsets are free.
This is broader than sign changes with a fixed output, but not a search over
all QUBOs. A Macaulay contradiction only excludes this fixed decoder family.
"""
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt
import numpy as np

from compiler.finite_field_sign_rechart import rref, nullspace


def check_prime(p):
    if p < 3 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError('an odd prime field is required')


def monomials(variables, degree):
    """Highest degree first, so RREF exposes affine consequences at the end."""
    result = []
    for d in range(degree, -1, -1):
        for indices in combinations_with_replacement(range(variables), d):
            powers = [0] * variables
            for i in indices:
                powers[i] += 1
            result.append(tuple(powers))
    return result


def square_equations(input_design, normalized_auxiliary, output_design, p):
    """Eliminate output weights from (z + G*a)^2 = B*b over Fp."""
    check_prime(p)
    G = np.asarray(input_design, dtype=np.int64) % p
    z = np.asarray(normalized_auxiliary, dtype=np.int64) % p
    B = np.asarray(output_design, dtype=np.int64) % p
    if G.ndim != 2 or B.ndim != 2 or len(z) != len(G) or len(B) != len(G):
        raise ValueError('aligned complete zero-row designs are required')
    H = nullspace(B.T, p).T
    if np.any(H @ B % p):
        raise AssertionError('output annihilator is not exact')
    ms = monomials(G.shape[1], 2)
    positions = {v: i for i, v in enumerate(ms)}
    equations = np.zeros((len(H), len(ms)), dtype=np.int64)
    zero = (0,) * G.shape[1]
    equations[:, positions[zero]] = H @ (z * z) % p
    for j in range(G.shape[1]):
        unit = [0] * G.shape[1]; unit[j] = 1
        equations[:, positions[tuple(unit)]] = 2 * (H @ (z * G[:, j])) % p
        unit[j] = 2
        equations[:, positions[tuple(unit)]] = H @ (G[:, j] * G[:, j]) % p
    for j, k in combinations(range(G.shape[1]), 2):
        powers = [0] * G.shape[1]; powers[j] = powers[k] = 1
        equations[:, positions[tuple(powers)]] = 2 * (H @ (G[:, j] * G[:, k])) % p
    return equations, H


def evaluate_polynomials(rows, point, degree, p):
    ms = monomials(len(point), degree)
    values = [np.prod([pow(int(x), d, p) for x, d in zip(point, m)], dtype=np.int64) % p for m in ms]
    return np.asarray(rows, dtype=np.int64) @ np.asarray(values, dtype=np.int64) % p


def macaulay_matrix(equations, variables, p, degree=3):
    """Multiply each degree<=2 equation by all monomials through degree D-2."""
    if degree not in (2, 3, 4) or comb(variables + degree, degree) > 1500:
        raise ValueError('bounded degree/column screen required')
    source_ms = monomials(variables, 2); target_ms = monomials(variables, degree)
    multipliers = monomials(variables, degree - 2)
    positions = {v: i for i, v in enumerate(target_ms)}
    E = np.asarray(equations, dtype=np.int64) % p
    M = np.zeros((len(E) * len(multipliers), len(target_ms)), dtype=np.int64)
    for j, multiplier in enumerate(multipliers):
        columns = [positions[tuple(a + b for a, b in zip(m, multiplier))] for m in source_ms]
        M[j*len(E):(j+1)*len(E), columns] = E
    return M


def solve_linear(matrix, target, p):
    A = np.asarray(matrix, dtype=np.int64) % p
    b = np.asarray(target, dtype=np.int64) % p
    R, pivots = rref(np.column_stack([A, b]), p)
    if A.shape[1] in pivots:
        return None
    x = np.zeros(A.shape[1], dtype=np.int64)
    for i, j in enumerate(pivots):
        x[j] = R[i, -1]
    if np.any((A @ x - b) % p):
        raise AssertionError('field linear solve did not replay')
    return x, nullspace(A, p)


def screen(equations, variables, p, degree=3, enumeration_limit=100000,
           required_nonzero_axes=()):
    """Return an exact polynomial contradiction, finite candidates, or unknown."""
    E = np.asarray(equations, dtype=np.int64) % p
    M = macaulay_matrix(E, variables, p, degree)
    R, pivots = rref(M, p)
    result = dict(degree=degree, rows=len(M), columns=M.shape[1], rank=len(pivots),
                  status='unresolved_NOT_infeasibility')
    ms = monomials(variables, degree)
    required_nonzero_axes = sorted(set(map(int, required_nonzero_axes)))
    if any(i < 0 or i >= variables for i in required_nonzero_axes):
        raise ValueError('nonzero coefficient axis outside parameter space')
    contradiction = M.shape[1] - 1 if M.shape[1] - 1 in pivots else None
    if contradiction is None:
        for row in R[:len(pivots)]:
            support = np.flatnonzero(row)
            if len(support) != 1:
                continue
            at = int(support[0])
            if all(i in required_nonzero_axes for i, power in enumerate(ms[at]) if power):
                contradiction = at
                break
    if contradiction is not None:
        target = np.zeros(M.shape[1], dtype=np.int64); target[contradiction] = 1
        solution = solve_linear(M.T, target, p)
        if solution is None:
            raise AssertionError('Macaulay contradiction has no exact row witness')
        multipliers = solution[0]
        result.update(status='exact_fixed_decoder_family_contradiction',
                      certificate=dict(prime=p, variables=variables, degree=degree,
                                       equation_rows=E.tolist(), row_multipliers=multipliers.tolist(),
                                       target_monomial=list(ms[contradiction]),
                                       required_nonzero_axes=required_nonzero_axes))
        verify_contradiction(result['certificate'])
        return result
    nonlinear = sum(sum(m) > 1 for m in ms)
    affine = R[np.all(R[:, :nonlinear] == 0, axis=1), nonlinear:]
    affine = affine[np.any(affine, axis=1)]
    solved = solve_linear(affine[:, :variables], -affine[:, -1], p)
    if solved is None:
        raise AssertionError('affine contradiction was missed by Macaulay RREF')
    x, N = solved
    result.update(affine_parameter_dimension=N.shape[1], affine_equations=affine.tolist(),
                  finite_field_candidate_space=p**N.shape[1])
    if p**N.shape[1] > enumeration_limit:
        return result
    candidates = []
    for choice in product(range(p), repeat=N.shape[1]):
        point = (x + N @ np.asarray(choice, dtype=np.int64)) % p
        if not np.any(evaluate_polynomials(E, point, 2, p)):
            candidates.append(point.tolist())
    result.update(status='fixed_decoder_equations_exhausted', candidates=candidates,
                  enumeration_complete=True)
    return result


def verify_contradiction(certificate):
    """Replay one, or a monomial required nonzero, by scalar convolution."""
    p = int(certificate['prime']); n = int(certificate['variables'])
    check_prime(p)
    degree = int(certificate['degree'])
    E = certificate['equation_rows']; coefficients = certificate['row_multipliers']
    source_ms = monomials(n, 2); shifts = monomials(n, degree - 2)
    if len(coefficients) != len(E) * len(shifts):
        raise ValueError('wrong polynomial certificate dimensions')
    total = {}
    for j, shift in enumerate(shifts):
        for i, equation in enumerate(E):
            if len(equation) != len(source_ms):
                raise ValueError('wrong source polynomial dimensions')
            factor = int(coefficients[j*len(E)+i])
            for powers, value in zip(source_ms, equation):
                key = tuple(a+b for a, b in zip(powers, shift))
                total[key] = (total.get(key, 0) + factor*int(value)) % p
    nonzero = {k: v for k, v in total.items() if v}
    target = tuple(certificate.get('target_monomial', [0]*n))
    if len(target) != n or any(v < 0 for v in target) or sum(target) > degree:
        raise ValueError('invalid target monomial')
    required = certificate.get('required_nonzero_axes', [])
    if any(i not in required for i, power in enumerate(target) if power):
        raise ValueError('nonconstant target is not known nonzero on this domain')
    if nonzero != {target: 1}:
        raise ValueError('polynomial certificate does not sum to its nonzero target')
    return dict(status='exact_polynomial_identity_one_replayed' if not any(target)
                else 'exact_required_nonzero_monomial_identity_replayed', prime=p,
                variables=n, degree=degree, target_monomial=list(target))
