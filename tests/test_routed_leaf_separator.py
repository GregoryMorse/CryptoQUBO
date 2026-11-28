from itertools import product
import time

import numpy as np

from compiler.positive_radix_split import parallel_split
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from scripts.audit_replica_edge_budget import certified_copy_bound
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_routed_leaf_separator import replay_rational_route, routed_columns


def test_replica_bound_allows_every_cross_view_product():
    couplers = {(0, 1): -553, (2, 3): 626, (0, 3): 70}
    audit = certified_copy_bound(4, couplers, 64)
    assert audit["required_width_at_least"] == 13
    assert not any(sum(t) < 13 and all(64*t[i]*t[j] >= abs(q) for (i, j), q in couplers.items())
                   for t in product(range(1, 11), repeat=4))


def test_even_and_rounded_routes_really_bound_the_split():
    chart = dict(modulus=3, target=1, variables=2, auxiliary_bits=0,
                 left_offset=1, right_offset=1, left_weights=(1, 0), right_weights=(0, 1))
    for rounded, q in ((False, [4, 4, -8, 0]), (True, [4, 5, -9, 0])):
        scale, lo, hi = routed_columns(2, (0,), 5, rounded=rounded)
        values = np.array(q)//scale
        assert np.all(lo <= values) and np.all(values <= hi) and np.all(values * scale == q)
        child, _ = parallel_split(dict(chart, coefficients=q), (0,))
        assert max(map(abs, child["coefficients"])) <= 5
        assert verify_shared_leaf(child)["unit_pairs"] == 2


def test_rational_replay_preserves_exact_zeros_and_normalized_gap():
    chart = dict(modulus=3, target=1, variables=2, auxiliary_bits=0, coefficients=[4, 4, -8, 0],
                 left_offset=1, right_offset=1, left_weights=(1, 0), right_weights=(0, 1))
    oracle = GrayHalfCubeOracle(dict(chart, width=2))
    scale, lo, hi = routed_columns(2, (0,), 5)
    F = features(range(4), 2)[1] * scale
    candidate = replay_rational_route(chart, (0,), 5, oracle, np.array([2., 4., -4., 0.]), 4.,
                                      scale, lo, hi, F[[0, 3]], F, np.array([0, 1, 1, 0]),
                                      time.monotonic()+10)
    assert candidate["variables"] == 3 and not candidate["catalog_integer_point"]
    child = candidate["child_numerator_model"]
    oracle = GrayHalfCubeOracle(dict(child, width=3))
    bad, audit = oracle.scan(child["coefficients"], exact=True)
    assert not bad and sorted(audit["all_zero_words"]) == [0, 7]
    assert audit["minimum_invalid_energy"] >= candidate["coefficient_denominator"]
    assert candidate["peak_coefficient_numerator"] <= 5*candidate["coefficient_denominator"]
