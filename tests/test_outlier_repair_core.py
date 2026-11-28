import itertools
import numpy as np
from compiler.lattice_mass_dual import construct
from compiler.outlier_repair_core import specification


def test_outlier_scan_entry_module_imports():
    from scripts.scan_unit_price_outlier_cores import run
    assert callable(run)


def test_breadth_continuation_does_not_restart_visited_unknown_branches():
    from scripts.scan_unit_price_outlier_cores import breadth_remaining
    branches = [dict(outlier=3, termination='integer_numeric_negative_OR_unknown_NOT_proof')]
    assert breadth_remaining([3, 5, 7], branches) == [5, 7]
    assert branches[0]['termination'].endswith('NOT_proof')


def test_unit_outlier_core_and_integer_slack_caps_follow_exact_budget():
    R = np.array([[4, 0], [0, 1], [0, -1]])
    slack = np.array([-7, 1, 1])
    proof = construct(R, slack, [.25, 0, 0])
    spec = specification(R, slack, proof, residual_limit=2)
    assert spec['active_columns'] == [0] and spec['upper'] == [2]
    assert spec['dual_slack_upper'] == [1] and spec['unit_outliers'] == [1, 3]
    image = np.c_[R, -R]
    for outlier in spec['unit_outliers']:
        for residual in itertools.product(range(3), repeat=4):
            y = np.asarray(residual)
            if y.sum() > 2 or np.any(slack + image[:, outlier] + image @ y < 0):
                continue
            assert all(not v or j in spec['active_columns'] for j, v in enumerate(y))
            assert (slack + image[:, outlier] + image @ y)[0] <= 1


def test_strict_dual_budget_forces_equalities_without_capping_constant():
    R = np.array([[1, 0], [0, 1]])
    slack = np.array([-1, -1])
    spec = specification(R, slack, construct(R, slack, [1, 0]), residual_limit=1)
    assert spec['residual_budget'] == 0 and spec['dual_slack_upper'] == [0]
    assert spec['active_columns'] == [0] and spec['unit_outliers'] == [1, 3]
