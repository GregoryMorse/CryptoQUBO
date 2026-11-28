"""Exact reusable non-threshold witnesses from positive weighted row supports.

For H labels, e_i=w_i*(1-2*H_i). If e*A=0 and all w_i>0, no strict
separator in the columns of A exists: e*(A*f) would be strictly negative.
The complete proposed coordinate matrix is replayed,including new ports.
Certificates reject THIS labeling/feature space, not arbitrary circuits.
"""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
import numpy as np


def equal_class_means(columns, labels, rows):
    """Exact class-centroid intersection using only integer bit counts.

    Weights are n1 on every H=0 row and -n0 on every H=1 row.
    This is an implicit dense certificate,not a sparse-support heuristic.
    """
    if (type(rows) is not int or not 1 <= rows <= 8192 or not 2 <= len(columns) <= 41
            or type(labels) is not int or not 0 <= labels < 1 << rows
            or any(type(c) is not int or not 0 <= c < 1 << rows for c in columns)):
        raise ValueError('bounded literal Boolean columns and labels required')
    n1 = labels.bit_count(); n0 = rows-n1
    if not n0 or not n1:
        return None
    if any(n1*c.bit_count() != rows*(c & labels).bit_count() for c in columns):
        return None
    return dict(kind='exact_equal_class_feature_means', rows=rows, feature_columns=len(columns),
        class_sizes=[n0, n1], signed_row_weight_by_label=[n1, -n0],
        exact_all_feature_columns_and_constant_cancel=True,
        exact_strict_separator_contradiction=True)


def _replay(A, H, indices, weights):
    coefficients = np.asarray(weights, dtype=np.int64)*(1-2*H[indices])
    if np.any(coefficients @ A[indices]) or int(coefficients.sum()) != 0:
        return None
    return dict(indices=list(indices), weights=list(weights),
        signed_coefficients=list(map(int, coefficients)),
        exact_all_feature_columns_and_constant_cancel=True,
        exact_strict_separator_contradiction=True)


def check(A, H, indices, weights):
    A = np.asarray(A, dtype=np.int64); H = np.asarray(H, dtype=np.int64)
    if (A.ndim != 2 or not 1 <= len(A) <= 8192 or not 2 <= A.shape[1] <= 41
            or H.shape != (len(A),) or np.any((A != 0) & (A != 1)) or np.any((H != 0) & (H != 1))
            or not 1 <= len(indices) <= 128 or len(indices) != len(weights)
            or len(set(indices)) != len(indices)
            or any(type(i) is not int or not 0 <= i < len(A) for i in indices)
            or any(type(w) is not int or w <= 0 for w in weights) or sum(weights) >= 2**50):
        raise ValueError('bounded exact positive weighted support required')
    return _replay(A, H, indices, weights)


class TradeCache:
    def __init__(self, *, maximum_per_key=6):
        if not 1 <= maximum_per_key <= 16:
            raise ValueError('bounded exact trade cache required')
        self.groups = {}; self.maximum = maximum_per_key; self.A = None

    def set_features(self, A):
        A = np.asarray(A, dtype=np.int64)
        if (A.ndim != 2 or not 1 <= len(A) <= 8192 or not 2 <= A.shape[1] <= 41
                or np.any((A != 0) & (A != 1))):
            raise ValueError('literal bounded binary feature matrix required')
        self.A = A
        self.columns = [int.from_bytes(np.packbits(col.astype(np.uint8), bitorder='little').tobytes(), 'little')
                        for col in A.T]

    def find(self, H, key):
        H = np.asarray(H, dtype=np.int64)
        if self.A is None or H.shape != (len(self.A),) or np.any((H != 0) & (H != 1)):
            raise ValueError('aligned Boolean labels and feature frame required')
        labels = int.from_bytes(np.packbits(H.astype(np.uint8), bitorder='little').tobytes(), 'little')
        means = equal_class_means(self.columns, labels, len(H))
        if means is not None:
            return means
        for indices, weights in reversed(self.groups.get(key, [])):
            exact = _replay(self.A, H, indices, weights)
            if exact is not None:
                return exact
        return None

    def add(self, key, certificate):
        indices = list(certificate['indices']); weights = list(certificate['weights'])
        if (self.A is None or not 1 <= len(indices) <= 128 or len(indices) != len(weights)
                or len(set(indices)) != len(indices)
                or any(type(i) is not int or not 0 <= i < len(self.A) for i in indices)
                or any(type(w) is not int or w <= 0 for w in weights) or sum(weights) >= 2**50):
            raise ValueError('bounded positive exact trade source required')
        group = self.groups.setdefault(key, []); value = (indices, weights)
        if value not in group:
            group.append(value)
        if len(group) > self.maximum:
            del group[0]

    def library(self):
        return [dict(key=list(key), indices=indices, weights=weights)
                for key, group in self.groups.items() for indices, weights in group]


def recover(A, H, multipliers):
    A = np.asarray(A, dtype=np.int64); H = np.asarray(H, dtype=np.int64)
    raw = np.asarray(multipliers, dtype=float)
    if raw.shape != (len(A),) or not np.all(np.isfinite(raw)):
        raise ValueError('finite aligned native multiplier candidate required')
    indices = list(map(int, np.flatnonzero(np.abs(raw) > 1e-9)))
    if not 1 <= len(indices) <= 128:
        return None
    fractions = [Fraction(abs(float(raw[i]))).limit_denominator(1000000) for i in indices]
    D = lcm(*(v.denominator for v in fractions))
    if D <= 2**40:
        weights = [int(v*D) for v in fractions]; divisor = reduce(gcd, weights) or 1
        weights = [v//divisor for v in weights]
        if all(weights) and sum(weights) < 2**50:
            exact = check(A, H, indices, weights)
            if exact is not None:
                return exact
    # A basic LP ray often has a one-dimensional exact kernel. Recover
    # that integer kernel instead of trusting floating-point cancellation.
    from sympy import Matrix
    kernel = Matrix(A[indices].T.tolist()).nullspace()
    if len(kernel) == 1:
        vector = kernel[0]; denominator = lcm(*(int(v.q) for v in vector))
        weights = [abs(int(v*denominator)) for v in vector]; divisor = reduce(gcd, weights) or 1
        weights = [v//divisor for v in weights]
        if all(weights) and sum(weights) < 2**50:
            return check(A, H, indices, weights)
    return None
