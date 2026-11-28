from itertools import combinations

import numpy as np

from compiler.positive_radix_split import balanced_parallel_split
from compiler.positive_radix_split_certificate import verify
from compiler.routed_integer_guards import solve_routed_master
from scripts.audit_gauge_free_leaf_caps import cut_features, model_from_cut, run, verify_bound
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle


def test_adaptive_guards_replay_even_with_odd_parent_coefficients():
    parent = dict(modulus=3, target=1, variables=2, auxiliary_bits=0,
                  left_weights=[1, 0], right_weights=[0, 1], left_offset=1, right_offset=1,
                  coefficients=[4, 5, -9, 0])
    n = parent["variables"]
    q = np.array(parent["coefficients"], dtype=np.int64)
    empty = np.zeros((0, len(q)), dtype=np.int64)
    for cap in (4, 5):
        numerical = solve_routed_master(empty, [], empty, q, q, n, (0,), cap, 3)
        planned = balanced_parallel_split(parent, (0,), cap)
        assert (numerical.x is not None) == (planned is not None) == (cap == 5)
    child, _ = planned
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    child["positive_radix_split"] = dict(parent=parent, parent_fingerprint=inverse_leaf_fingerprint(parent),
                                         complement_word=0, axes=(0,))
    proof = verify(child)
    bad, audit = GrayHalfCubeOracle(dict(child, width=3)).scan(child["coefficients"], exact=True)
    assert not bad and max(map(abs, child["coefficients"])) == 5
    assert proof["all_zero_words"] == audit["all_zero_words"] == [0, 7]


def test_cut_only_formula_is_invariant_under_global_complement():
    n = 4
    old = np.array([2, -4, 3, 1, 2, -1], dtype=np.int64)
    q = model_from_cut(n, old)
    words = range(1 << n)
    F = cut_features(n, words)
    assert np.array_equal(F, F[::-1])
    for w in words:
        bits = [(w>>i)&1 for i in range(n)]
        energy = sum(h*b for h,b in zip(q[:n], bits)) + sum(a*bits[i]*bits[j]
                 for (i,j),a in zip(combinations(range(n),2), q[n:-1]))
        assert energy == F[w]@old/2


def test_integer_dual_replay_proves_two_is_the_pair_cap_for_equality_chart():
    parent = dict(modulus=3, target=1, variables=2, auxiliary_bits=0,
                  left_offset=1, right_offset=1, left_weights=[1,0], right_weights=[0,1],
                  coefficients=[1,1,-2,0], verification={"all_zero_words":[0,3]})
    report = run(parent, 3)
    assert report["integer_pair_cap_at_least"] == 2
    assert verify_bound(parent, report) == 2
