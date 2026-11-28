import numpy as np

from scripts.search_maxq2_logic_benders import (
  feature_matrix,
  zero_support_identity,
)
from scripts.search_maxq2_template_radix_labels import energy_support


def test_feature_matrix_matches_repository_energy_order():
  coefficients = (1, -1, 2, 0, -2, 1, 1)
  features = feature_matrix(3)
  energies = features @ np.asarray(coefficients, dtype=np.int16)
  zeros, minimum, maximum = energy_support(coefficients, 1, 2)
  assert minimum == int(energies.min())
  assert maximum == int(energies.max())
  expected = tuple(
    (word & 1, word >> 1) for word in np.flatnonzero(energies == 0)
  )
  assert zeros == expected


def test_zero_support_identity_is_order_independent():
  assert zero_support_identity((9, 2, 7)) == zero_support_identity((7, 9, 2))
  assert zero_support_identity((9, 2, 7)) != zero_support_identity((9, 2, 8))
