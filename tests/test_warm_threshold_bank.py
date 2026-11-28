from itertools import product
import numpy as np
import gurobipy as gp
from compiler.integer_count_range import prepare
from compiler.prescribed_count_top import strict_separator
from compiler.warm_threshold_bank import ThresholdBank


def test_reused_bounds_match_fresh_LPs_for_every_nonconstant_two_input_function():
    B = np.asarray(list(product((0, 1), repeat=2)), dtype=np.int64); problem = prepare(B)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        bank = ThresholdBank(problem, env)
        try:
            for mask in range(1, 15):
                H = np.asarray([mask >> i & 1 for i in range(4)], dtype=np.int64)
                fresh = strict_separator(problem, H)
                warm = bank.solve(H)
                assert (fresh['LP_status'] == 2) == (warm['native_solver_status'] == gp.GRB.INFEASIBLE)
                if fresh['separator_form'] is not None:
                    assert warm['separator_form'] is not None
                    S = problem['A'] @ np.asarray(warm['count_form'], dtype=np.int64)
                    assert np.array_equal(S//(1 << warm['output_bits']), H)
            assert bank.calls == 14
        finally:
            bank.close()


def test_warm_solve_cannot_keep_a_stale_feasible_labeling():
    B = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64); problem = prepare(B)
    labels = [np.prod(B, axis=1), B[:, 0] ^ B[:, 1], B[:, 2], B[:, 0] ^ B[:, 2]]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        bank = ThresholdBank(problem, env)
        try:
            answers = [bank.solve(H) for H in labels]
            assert [v['separator_form'] is not None for v in answers] == [True, False, True, False]
            for i in (1, 3):
                assert answers[i]['threshold_trade']['exact_all_feature_columns_and_constant_cancel']
        finally:
            bank.close()
