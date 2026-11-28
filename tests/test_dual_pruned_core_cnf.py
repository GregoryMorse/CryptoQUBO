import itertools
import numpy as np
from scripts.certify_dual_pruned_core import build


def evaluate(cnf, values):
    assignment = {i + 1: bool(v) for i, v in enumerate(values)}
    assignment[cnf.truth] = True
    def literal(v):
        return assignment[abs(v)] if v > 0 else not assignment[-v]
    for kind, z, *inputs in cnf.definitions:
        bits = list(map(literal, inputs))
        assignment[z] = (sum(bits) % 2 == 1 if kind == 'xor' else
                         all(bits) if kind == 'and' else sum(bits) >= 2)
    return all(any(literal(v) for v in clause) for clause in cnf.clauses)


def test_integer_core_CNF_matches_all_binary_assignments_including_invalid_domains():
    A = np.array([[2, -1], [-3, 2], [2, 4]])
    slack = np.array([-1, 4, -3])
    upper = np.array([3, 2])
    cnf, groups, _ = build(A, slack, upper, 3)
    for bits in itertools.product((0, 1), repeat=4):
        values = np.array([sum(bits[v - 1] << j for j, v in enumerate(group)) for group in groups])
        valid = np.all(values <= upper) and values.sum() <= 3 and np.all(A @ values + slack >= 0)
        assert evaluate(cnf, bits) == bool(valid)


def test_cover_and_negative_threshold_rounding_are_exact():
    A = np.array([[2, 4], [-2, -4]])
    slack = np.array([3, 5])
    cnf, _, _ = build(A, slack, [1, 1], 2, [dict(indices=[0, 1], upper=1)])
    for bits in itertools.product((0, 1), repeat=2):
        x = np.array(bits)
        assert evaluate(cnf, bits) == bool(x.sum() <= 1 and np.all(A @ x + slack >= 0))
