from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
)
from scripts.search_diagonal_multiplication_transition import (
  diagonal_transition_seed,
)


def test_diagonal_transition_seed_families_have_the_right_shape():
  relation = DiagonalMultiplicationTransition(4)
  for kind in ("products", "sum-bits", "thresholds", "carry-xor"):
    columns = diagonal_transition_seed(relation, 2, kind, seed=7)
    assert len(columns) == 2
    assert all(len(column) == 1 << relation.n for column in columns)
    assert all(value in (0, 1) for column in columns for value in column)


def test_structured_seed_is_deterministic():
  relation = DiagonalMultiplicationTransition(3)
  assert diagonal_transition_seed(relation, 2, "carry-xor", 11) == diagonal_transition_seed(
    relation, 2, "carry-xor", 11
  )
