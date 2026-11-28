from compiler.binary_square_branch_lift import (
  branch_permuted_square_supports,
  square_codebook_labels,
  two_bit_branch_permutations,
)
from sat_qubo.binary_square import KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS


def test_two_bit_branch_permutations_are_complete():
  permutations = two_bit_branch_permutations()
  assert len(permutations) == 24
  assert len(set(permutations)) == 24
  assert all(tuple(sorted(permutation)) == (0, 1, 2, 3)
             for permutation in permutations)


def test_identity_branch_lift_is_the_periodic_width_five_codebook():
  source = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[5]
  lifted = branch_permuted_square_supports(5, (0, 1, 2, 3))
  assert lifted == tuple(
    tuple(sorted((*support, *(value + 32 for value in support))))
    for support in source
  )


def test_branch_permutation_changes_only_high_half_labels():
  permutation = (3, 2, 1, 0)
  supports = branch_permuted_square_supports(5, permutation)
  labels = square_codebook_labels(6, supports)
  source_labels = square_codebook_labels(5)
  assert labels[:32] == source_labels
  assert labels[32:] == tuple(
    permutation[label] for label in source_labels
  )


def test_invalid_state_permutation_is_rejected():
  try:
    branch_permuted_square_supports(5, (0, 0, 1, 2))
  except ValueError as error:
    assert "every codebook state once" in str(error)
  else:
    raise AssertionError("invalid permutation was accepted")
