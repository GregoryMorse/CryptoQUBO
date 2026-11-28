from itertools import combinations
import numpy as np
from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf
from scripts.search_trace_relation_window import copied_norm_map
from sat_qubo.modular_cache import _zero_auxiliary_terms


def test_zero_shift_map_is_coefficientwise_the_shared_core_not_a_copy_wrapper():
    rng = np.random.default_rng(379)
    for exponent in (9, 10, 11):
        parent = class_problem(exponent, folded_high=True)
        g, k = len(parent['masks']), parent['k']
        for _ in range(4):
            q = tuple(map(int, rng.integers(-4, 5, g*(g+1)//2+1)))
            gauge = int(rng.integers(1 << g))
            T, shift = copied_norm_map(g, k, gauge)
            leaf = compile_leaf(parent, gauge, class_q=q)
            constant, linear, pairs = _zero_auxiliary_terms(leaf['coefficients'], leaf['variables'])
            exact = list(linear[:g+1])
            exact.extend(pairs.get(pair, 0) for pair in combinations(range(g), 2))
            exact.extend(pairs.get((i, g), 0) for i in range(g))
            exact.append(constant)
            assert np.array_equal(T @ np.asarray(q), np.asarray(exact))
            assert np.count_nonzero(shift) == k+2
