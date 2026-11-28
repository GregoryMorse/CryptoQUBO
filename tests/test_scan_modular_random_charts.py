import itertools

import numpy as np

from scripts import scan_dyadic512_random_charts as scanner


def test_semantic_groups_supports_arbitrary_dyadic_modulus():
  left = (1, 2, 4)
  right = (1, 2, 4)
  scanner.BITS = np.asarray(
    tuple(itertools.product((0, 1), repeat=6)), dtype=np.int8,
  )

  margins, groups = scanner.semantic_groups(8, left, right)

  assert len(groups) == 4
  left_values = (scanner.BITS[:, :3] @ np.asarray(left)) % 8
  right_values = (scanner.BITS[:, 3:] @ np.asarray(right)) % 8
  valid = (left_values * right_values) % 8 == 1
  assert np.array_equal(margins == 0, valid)
  for residue, group in zip((1, 3, 5, 7), groups):
    assert len(group) >= 1
    assert np.all(left_values[group] == residue)
    assert np.all(valid[group])
