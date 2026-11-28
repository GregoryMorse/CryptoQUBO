import numpy as np
from scripts.probe_dual_slack_syndromes import left_relations


def test_left_dependency_detects_forced_integer_parity_obstruction():
    A = np.array([[2, 0], [0, 1]])
    relations = np.asarray(left_relations(A, 2))
    assert relations.tolist() == [[1, 0]]
    assert np.all(relations @ A % 2 == 0)
    rhs = np.array([1, 0])
    shifts = np.array([[0, 1, 1], [0, 0, 1]])
    assert np.all(relations @ (rhs[:, None] - shifts) % 2 == 0, axis=0).tolist() == [False, True, True]


def test_field_dependencies_are_replayed_and_full_rank_system_has_none():
    A = np.array([[1, 2], [2, 4], [3, 6]])
    for prime in (2, 3, 5, 7, 11):
        relations = np.asarray(left_relations(A, prime))
        assert len(relations) == 2 and np.all(relations @ A % prime == 0)
        assert left_relations(np.eye(2, dtype=int), prime) == []
