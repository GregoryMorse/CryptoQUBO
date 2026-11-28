from fractions import Fraction
import time
from types import SimpleNamespace

import numpy as np

from compiler.positive_radix_split_certificate import verify
from scripts.audit_routed_integer_coordinates import bound
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.quantize_routed_inverse_leaf import grid_split, repair


def test_two_simultaneous_lattice_moves_cross_an_exact_barrier():
    A = np.array([[3, -3], [-3, 3], [1, 1]], dtype=np.int64)
    b = np.array([0, 0, 2], dtype=np.int64)
    moves = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], dtype=np.int64)
    assert all(np.sum(np.maximum(0, b-A@m)**2) > 4 for m in moves)
    q, violation, pairs = repair(np.zeros(2, dtype=np.int64), A, b, moves, A@moves.T,
                                 np.random.default_rng(53), time.monotonic()+2., pair_lookahead=True)
    assert not violation and pairs == 1 and list(q) == [1, 1]


def test_grid_division_preserves_unit_gap_and_affine_decoder():
    p = dict(modulus=3, variables=2, target=1, auxiliary_bits=0, coefficients=[4, 4, -8, 0],
             left_weights=[1, 0], right_weights=[0, 1], left_offset=1, right_offset=1)
    child = grid_split(p, (0,), 4)
    bad, audit = GrayHalfCubeOracle(dict(child, width=3)).scan(child["coefficients"], exact=True)
    assert not bad and audit["minimum_invalid_energy"] == 4
    assert audit["all_zero_words"] == verify(child)["all_zero_words"] == [0, 7]


def test_integer_dual_bounds_can_prove_a_gap_between_integers():
    F = np.array([[2], [-4]], dtype=np.int64)
    rhs, rows = np.array([1, -3], dtype=np.int64), [0, 1]
    eq, lo, hi = np.zeros((0, 1), dtype=np.int64), np.array([-4]), np.array([4])
    for direction, marginals, expected in ((1, [-.5, 0.], Fraction(1, 2)),
                                            (-1, [0., -.25], Fraction(-3, 4))):
        lp = SimpleNamespace(ineqlin=SimpleNamespace(marginals=np.array(marginals)),
                             eqlin=SimpleNamespace(marginals=np.empty(0)))
        result = bound(lp, np.array([direction]), rows, rhs, F, eq, lo, hi)
        assert Fraction(result["exact_lower_numerator"], result["denominator"]) == expected
