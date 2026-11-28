from itertools import product
import gurobipy as gp
import numpy as np
import pytest
from compiler.integer_count_range import prepare, verify
from compiler.direct_binary_minor_mip import BinaryMinorMIP


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_reused_model_all_small_parities_have_valid_original_integer_counts():
    p = prepare(cube(3))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with BinaryMinorMIP(p, env) as oracle:
            for parity in product((0, 1), repeat=3):
                r = oracle.solve(parity, seconds=2)
                assert r['form'] is not None
                assert verify(p, parity, r['form'])


def test_five_independent_odd_weights_excluded_as_native_claim_not_certificate():
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with BinaryMinorMIP(prepare(cube(5)), env) as oracle:
            r = oracle.solve((1,)*5, seconds=2)
            assert r['status'] == 'native_MIP_parity_range_UNSAT_NEEDS_independent_proof'
            assert r['form'] is None


def test_nonunimodular_model_is_rejected():
    B = np.asarray([[0,0,0], [1,1,0], [1,0,1], [0,1,1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        BinaryMinorMIP(prepare(B), None)
