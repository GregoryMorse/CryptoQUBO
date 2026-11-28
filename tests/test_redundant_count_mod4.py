from itertools import product
import numpy as np
import pytest
from compiler.redundant_count_mod4 import bit1_polynomial, coefficient_residues, fit_residues


def test_bit1_polynomial_is_exact_for_signed_integer_coefficients():
    for c in range(-3, 4):
        for weights in product(range(-2, 3), repeat=3):
            k, linear, mask = bit1_polynomial(c, weights)
            for bits in product((0, 1), repeat=3):
                S = c+sum(w*x for w, x in zip(weights, bits))
                value = k+sum(l*x for l, x in zip(linear, bits))
                value += sum(mask[i]*mask[j]*bits[i]*bits[j] for i in range(3) for j in range(i+1, 3))
                assert value % 2 == (S >> 1) & 1


def test_mod4_residues_reconstruct_every_affine_phase():
    for mask in product((0, 1), repeat=3):
        for phase in product((0, 1), repeat=4):
            for c0 in (0, 1):
                c, weights = coefficient_residues(mask, phase, c0)
                constant, linear, recovered_mask = bit1_polynomial(c, weights)
                assert (constant, *linear) == phase and recovered_mask == mask


def test_mod4_range_control_uses_no_side_binaries_if_Gurobi_available():
    gp = pytest.importorskip('gurobipy')
    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.start()
    except gp.GurobiError as error:
        pytest.skip('licensed Gurobi unavailable: '+str(error))
    B = np.asarray([[w >> i & 1 for i in range(5)] for w in range(32)], dtype=np.int64)
    target = (B.sum(axis=1)//2) % 2
    with env:
        result = fit_residues(B, target, (1,)*5, (0,)*6, env, seconds=3, cap=4)
    assert result['form'] is not None and result['outside_side_binaries'] == 0
