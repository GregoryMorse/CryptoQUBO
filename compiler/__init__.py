"""Solver-free and search-based QUBO compiler research.

The modules in this package were developed as a distinct compiler research
track.  They intentionally remain separate from the public ``sat_qubo``
package while sharing its low-level Boolean and encoding utilities.
"""

from .crt_tree_multiplication_qubo import (
  CrtTreeMultiplicationEncoding,
  CrtTreeMultiplicationPlan,
  build_crt_tree_multiplication_qubo,
  plan_crt_tree_multiplication,
)
from .modular_first_jet import (
  expand_modular_first_jet,
  modular_jet_pair_dimension,
  modular_jet_scalar_dimension,
)
from .arithmetic_boundary_chambers import (
  central_arrangement_region_bound,
  enumerate_central_chambers,
  exact_central_arrangement_region_count,
  modular_inverse_boundary_points,
)

__all__ = [
  "CrtTreeMultiplicationEncoding",
  "CrtTreeMultiplicationPlan",
  "build_crt_tree_multiplication_qubo",
  "central_arrangement_region_bound",
  "enumerate_central_chambers",
  "exact_central_arrangement_region_count",
  "expand_modular_first_jet",
  "modular_inverse_boundary_points",
  "plan_crt_tree_multiplication",
]
