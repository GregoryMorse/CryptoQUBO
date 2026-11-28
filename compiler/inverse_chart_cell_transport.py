"""Exact finite cell transfer via decoded inverse pairs,NOT coordinate indices.

The caller must supply fresh complete zero charts from the public arithmetic
verifier. Pair alignment preserves semantics. Exact target-minor interpolation
then decides whether each transported function is INTEGER AFFINE in the new
coordinates; a source certificate or a parity match alone is not sufficient.
"""
import numpy as np
from compiler.quadratic_carry_chart import prepare_full_care


def align(source, source_B, target, target_B):
    m = source['modulus']
    if (target['modulus'] != m or source['target'] != 1 or target['target'] != 1
            or not 4 <= m <= 16384 or m & (m-1)):
        raise ValueError('same bounded dyadic inverse relation required')
    def pairs(leaf, B):
        B = np.asarray(B, dtype=np.int64)
        if (B.shape != (m//2, leaf['variables']) or not 1 <= B.shape[1] <= 40
                or np.any((B != 0) & (B != 1))):
            raise ValueError('complete bounded source/target zero rows required')
        parts = []
        for side in ('left', 'right'):
            weights = leaf[side+'_weights']; offset = leaf[side+'_offset']
            if (len(weights) != B.shape[1] or type(offset) is not int or not 0 <= offset < m
                    or any(type(v) is not int or not 0 <= v < m for v in weights)):
                raise ValueError('normalized exact inverse decoder required')
            parts.append((offset+B @ np.asarray(weights, dtype=np.int64)) % m)
        result = list(zip(map(int, parts[0]), map(int, parts[1])))
        if (len(set(result)) != len(result)
                or set(result) != {(x, pow(x, -1, m)) for x in range(1, m, 2)}):
            raise ValueError('zero chart is not bijective onto ALL inverse unit pairs')
        return result
    source_pairs = pairs(source, source_B); target_pairs = pairs(target, target_B)
    lookup = {v: i for i, v in enumerate(source_pairs)}
    permutation = [lookup[v] for v in target_pairs]
    if sorted(permutation) != list(range(m//2)):
        raise ValueError('inverse-pair alignment failed literal bijection replay')
    return permutation


def transfer(source_B, target_B, permutation, forms, *, maximum_value):
    source_B = np.asarray(source_B, dtype=np.int64); target_B = np.asarray(target_B, dtype=np.int64)
    if (source_B.ndim != 2 or target_B.ndim != 2 or len(source_B) != len(target_B)
            or not 1 <= len(target_B) <= 8192 or not 1 <= source_B.shape[1] <= 40
            or not 1 <= target_B.shape[1] <= 40 or maximum_value not in (1, 3)
            or not 1 <= len(forms) <= 512
            or np.any((source_B != 0) & (source_B != 1)) or np.any((target_B != 0) & (target_B != 1))
            or len(permutation) != len(target_B)
            or any(type(i) is not int for i in permutation)
            or sorted(permutation) != list(range(len(target_B)))):
        raise ValueError('bounded literal complete-care transfer and row bijection required')
    source_A = np.column_stack((np.ones(len(source_B), dtype=np.int64), source_B))
    problem = prepare_full_care(target_B); A = problem['A']; D = problem['denominator']
    sample = np.asarray(sorted(set([*problem['minor_rows'], *range(0, len(A), max(1, len(A)//128))])), dtype=int)
    accepted = []; rejected = dict(nonintegral=0, not_affine_on_complete_care=0)
    for index, source in enumerate(forms):
        f = tuple(source)
        if (len(f) != source_A.shape[1] or any(type(v) is not int for v in f)
                or sum(map(abs, f)) >= 2**20):
            raise ValueError('bounded literal source cell form required')
        values = source_A @ np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > maximum_value)):
            raise ValueError('source cell failed its complete-care integer range')
        values = values[permutation]
        numerator = problem['numerator'] @ values[problem['minor_rows']]
        if np.any(numerator % D):
            rejected['nonintegral'] += 1; continue
        target = numerator//D
        if not np.array_equal(A[sample] @ target, values[sample]) or not np.array_equal(A @ target, values):
            rejected['not_affine_on_complete_care'] += 1; continue
        accepted.append(dict(source_index=index, form=list(map(int, target)),
                             complete_care_function_and_integer_range_verified=True))
    return dict(accepted=accepted, rejected=rejected, forms_tested=len(forms),
                target_minor_denominator=D, all_positive_functions_replayed_on_complete_care=True,
                failure_scope='Not INTEGER-affine in THIS fixed target chart;not a QUBO lower bound.')
