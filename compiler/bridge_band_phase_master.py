"""All physical affine phases and old subsets for the centered bridge band."""
from itertools import combinations
import numpy as np
from compiler.gray_count_range import xor_literal
from scripts.certify_affine_root_enumeration import RangeBDD
from scripts.search_phase_threshold_benders import phase_cnf


def build(A, old, complement_indices):
    A, old = np.asarray(A), np.asarray(old)
    indices = np.asarray(complement_indices)
    if (A.ndim != 2 or old.ndim != 2 or len(A) != len(old) or not 1 <= len(A) <= 8192
            or not 2 <= A.shape[1] <= 49 or not 3 <= old.shape[1] <= 8
            or np.any((A != 0) & (A != 1)) or np.any((old != 0) & (old != 1))
            or not np.all(A[:, 0] == 1) or indices.shape != (len(A),)
            or indices.dtype.kind not in 'iu' or np.any((indices < 0) | (indices >= len(A)))
            or not np.array_equal(indices[indices], np.arange(len(A)))):
        raise ValueError('bounded Boolean full-care affine/old matrices and complement involution required')
    if not np.array_equal(A[indices, 1:], 1-A[:, 1:]):
        raise ValueError('complement indices do not complement every physical coordinate')
    X = np.column_stack((A, old)).astype(np.int64)
    difference = X[0] ^ X[indices[0]]
    if np.any((X ^ X[indices]) != difference):
        raise ValueError('old-state complement differences must be constant on the complete chart')
    clauses, labels, variables = phase_cnf(X, np.zeros(len(X), dtype=np.int64))
    bdd = RangeBDD(variables, maximum_nodes=1)
    even = xor_literal(bdd, [j+1 for j, bit in enumerate(difference) if bit])
    bdd.add([-even])
    clauses.extend(bdd.clauses)
    selected = list(range(A.shape[1]+1, X.shape[1]+1))
    for pair in combinations(selected, 2):
        clauses.append([s for s in selected if s not in pair])
    if len(clauses) > 2000000 or bdd.next_id-1 > 600000:
        raise ValueError('reviewed finite phase-master CNF size guard exceeded')
    return dict(clauses=clauses, labels=labels, variables=bdd.next_id-1,
        parameter_variables=X.shape[1], phase_variables=A.shape[1], selector_variables=selected,
        matrix=X, constant_complement_difference=list(map(int,difference)))
