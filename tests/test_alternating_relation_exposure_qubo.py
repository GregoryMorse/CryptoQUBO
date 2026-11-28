from itertools import product

import numpy as np

from compiler.alternating_relation_exposure_qubo import _floating_energies
from compiler.atom_qubo import evaluate_qubo, qubo_coefficient_count


def test_vectorized_floating_energies_match_scalar_qubo_order():
  variable_count = 5
  coefficients = tuple(
    (7 * index % 13) - 6
    for index in range(qubo_coefficient_count(variable_count))
  )
  bits = np.asarray(
    tuple(product((0, 1), repeat=variable_count)), dtype=np.int8
  )

  expected = tuple(
    evaluate_qubo(coefficients, row) for row in bits
  )

  assert np.allclose(
    _floating_energies(coefficients, bits),
    expected,
  )
