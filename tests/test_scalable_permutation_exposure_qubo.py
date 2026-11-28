import unittest

try:
  import gurobipy  # noqa: F401
except ImportError:
  HAS_GUROBI = False
else:
  HAS_GUROBI = True

from compiler.scalable_permutation_exposure_qubo import (
  synthesize_fixed_permutation_witness_qubo,
  synthesize_one_bit_permutation_refinement,
)


@unittest.skipUnless(HAS_GUROBI, "Gurobi is not installed")
class ScalablePermutationExposureTests(unittest.TestCase):
  def test_identity_permutation_needs_no_auxiliary(self):
    result = synthesize_fixed_permutation_witness_qubo(
      (0, 1, 2, 3),
      (),
      time_limit=10,
      separator_time_limit=5,
      maximum_iterations=20,
    )
    self.assertEqual(result.status, "candidate")
    self.assertEqual(result.auxiliary_count, 0)

  def test_one_bit_refinement_returns_a_truth_column(self):
    result = synthesize_one_bit_permutation_refinement(
      (0, 2, 3, 1),
      (),
      time_limit=10,
      maximum_iterations=20,
    )
    self.assertEqual(result.status, "candidate")
    self.assertEqual(len(result.refinement_column), 4)
    self.assertLessEqual(set(result.refinement_column), {0, 1})


if __name__ == "__main__":
  unittest.main()
