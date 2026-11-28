from __future__ import annotations

import numpy as np
import sympy as sp

from scripts.recondition_leaf_integer_lattice import (
  babai_nearest_rows,
  exact_lll_rows,
  integer_kernel_basis,
  primitive_rational_kernel_basis,
)


def test_smith_basis_is_full_integer_kernel_on_small_example():
  equalities = np.asarray(((1, 1, 1),), dtype=np.int8)
  basis = integer_kernel_basis(equalities)
  assert basis.shape == (2, 3)
  assert sp.Matrix(equalities.tolist()) * basis.T == sp.zeros(1, 2)


def test_babai_recovers_lattice_point():
  basis = sp.Matrix(((1, -1, 0), (0, 1, -1)))
  target = np.asarray((3.0, -1.0, -2.0))
  candidate, _coordinates = babai_nearest_rows(basis, target)
  assert candidate == (3, -1, -2)


def test_primitive_rational_kernel_basis_annihilates_rows():
  equalities = np.asarray(((2, 3, 5, 7), (1, 0, 1, 0)), dtype=np.int8)
  basis = primitive_rational_kernel_basis(equalities)
  assert basis.shape == (2, 4)
  assert sp.Matrix(equalities.tolist()) * basis.T == sp.zeros(2, 2)


def test_exact_lll_does_not_float_overflow_on_huge_gram_fraction():
  basis = sp.Matrix(((1, 0), (10 ** 400, 1)))
  assert exact_lll_rows(basis) == sp.eye(2)
