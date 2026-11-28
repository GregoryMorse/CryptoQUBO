from itertools import product
import numpy as np
from scripts.probe_conditional_scalar_charts import (
    graph_matrix, exact_graph, conditional_lower_bound, compact_farkas)


def test_conditional_and_graph_and_coefficient_lower_bound():
    inputs = np.asarray(list(product((0, 1), repeat=2)), dtype=np.int64)
    X, good, bad, rhs = graph_matrix(inputs, inputs[:, 0] * inputs[:, 1])
    q = (0, 0, 3, 1, -2, -2, 0)
    assert exact_graph(q, X, good, bad)
    assert conditional_lower_bound(q) == -4
    assert np.all(X @ q >= conditional_lower_bound(q))
    corrupt = list(q); corrupt[-1] = 1
    assert not exact_graph(corrupt, X, good, bad)


def test_conditional_cube_is_strictly_weaker_than_full_cube_positivity():
    inputs = np.asarray([[0, 0], [1, 1]], dtype=np.int64)
    X, good, bad, _ = graph_matrix(inputs, inputs[:, 0])
    # Correct zero graph on x1=x2, but negative at unreachable(1,0,1).
    q = (1, 0, 1, 0, -4, 2, 0)
    assert exact_graph(q, X, good, bad)
    full, _, _, _ = graph_matrix(np.asarray(list(product((0, 1), repeat=2))),
                                 np.asarray([0, 0, 1, 1]))
    assert np.min(full @ q) < 0


def test_sparse_farkas_recovery_and_false_ray_rejection():
    matrix = np.asarray([[1], [-1], [0]], dtype=np.int64)
    rhs = np.asarray([1, 0, 0], dtype=np.int64)
    proof = compact_farkas(matrix, rhs, 2, [-.5, -.5, 0])
    assert proof and proof['exact_right_hand_sum'] == -1
    assert compact_farkas(matrix, rhs, 2, [-.5, 0, 0]) is None


def test_full_cube_mode_checks_unreachable_boolean_inputs_too():
    inputs = np.asarray([[0, 0], [1, 1]], dtype=np.int64)
    X, good, bad, _ = graph_matrix(inputs, inputs[:, 0], whole_cube=True)
    assert len(X) == 8
    assert not exact_graph((1, 0, 1, 0, -4, 2, 0), X, good, bad)


def test_wide_dependent_farkas_columns_are_still_checked_exactly():
    # A relation on a reduced column set is accepted only after full replay.
    row=np.arange(1,301,dtype=np.int64)
    matrix=np.vstack([row,-row,np.zeros(300,dtype=np.int64)])
    rhs=np.asarray([1,0,0],dtype=np.int64)
    proof=compact_farkas(matrix,rhs,2,[-.3,-.3,0])
    assert proof and proof['exact_right_hand_sum']==-1
    broken=matrix.copy();broken[1,-1]+=1
    assert compact_farkas(broken,rhs,2,[-.3,-.3,0])is None
