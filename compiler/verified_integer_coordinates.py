"""Exact coordinates and full coefficient-cap bounds for a certified lattice.

Completeness of the supplied row lattice is an external certificate. These
helpers verify the inverse projection used by the optimizer; no small local
coordinate box is silently substituted for the full native coefficient cap.
"""
import numpy as np


def bounded_matrix(value):
    matrix = np.asarray(value)
    if (matrix.ndim != 2 or not np.issubdtype(matrix.dtype, np.integer)
            or matrix.size == 0 or matrix.shape[0] > 1024 or matrix.shape[1] > 2048
            or any(abs(int(v)) > 10**7 for v in matrix.flat)):
        raise ValueError('bounded literal integer matrix required')
    return matrix.astype(np.int64)


def verify_inverse(projection, inverse_numerator, denominator):
    H, U = map(bounded_matrix, (projection, inverse_numerator))
    if (H.shape[0] != H.shape[1] or U.shape != H.shape
            or type(denominator) is not int or not 1 <= denominator <= 2**20):
        raise ValueError('square projection and positive inverse denominator required')
    if int(np.max(np.abs(H))) * int(np.max(np.abs(U))) * len(H) >= 2**62:
        raise ValueError('inverse replay exceeds exact int64 envelope')
    identity = denominator * np.eye(len(H), dtype=np.int64)
    if not np.array_equal(H @ U, identity) or not np.array_equal(U @ H, identity):
        raise ValueError('two-sided inverse identity failed')
    return U


def inverse_numerator(projection, denominator):
    """Compute D H^-1 and require it to be integral, then replay both sides."""
    from flint import fmpz_mat
    H = bounded_matrix(projection)
    if H.shape[0] != H.shape[1] or type(denominator) is not int or denominator < 1:
        raise ValueError('square projection and positive denominator required')
    size = len(H)
    augmented = np.c_[H, denominator * np.eye(size, dtype=np.int64)]
    reduced, scale, rank = fmpz_mat(augmented.tolist()).rref()
    scale = int(scale)
    if int(rank) != size:
        raise ValueError('singular coordinate projection')
    values = [[int(reduced[i, size + j]) for j in range(size)] for i in range(size)]
    if any(v % scale for row in values for v in row):
        raise ValueError('chosen denominator does not clear the inverse')
    U = bounded_matrix([[v // scale for v in row] for row in values])
    return verify_inverse(H, U, denominator)


def cap_bounds(inverse, denominator, cap):
    U = bounded_matrix(inverse)
    if type(cap) is not int or not 1 <= cap <= 128 or type(denominator) is not int or denominator < 1:
        raise ValueError('bounded native cap and inverse denominator required')
    # For row q and q_free = z H, z = q_free U / D.
    return np.asarray([cap * sum(abs(int(v)) for v in U[:, j]) // denominator
                       for j in range(U.shape[1])], dtype=np.int64)


def exact_coordinates(point, basis, free, inverse, denominator):
    C, U = map(bounded_matrix, (basis, inverse))
    q = np.asarray(point)
    if (q.shape != (C.shape[1],) or not np.issubdtype(q.dtype, np.integer)
            or len(free) != len(C) or len(set(free)) != len(free)
            or any(type(j) is not int or not 0 <= j < len(q) for j in free)):
        raise ValueError('literal native point and full coordinate projection required')
    verify_inverse(C[:, free], U, denominator)
    if max(map(abs, map(int, q)), default=0) * sum(map(abs, map(int, U.flat))) >= 2**62:
        raise ValueError('coordinate replay exceeds exact int64 envelope')
    numerator = q.astype(np.int64)[free] @ U
    if np.any(numerator % denominator):
        raise ValueError('point is not integral in the certified row lattice')
    z = numerator // denominator
    if max(map(abs, map(int, z)), default=0) * sum(map(abs, map(int, C.flat))) >= 2**62:
        raise ValueError('native reconstruction exceeds exact int64 envelope')
    if not np.array_equal(z @ C, q):
        raise ValueError('point is outside the row space')
    return z
