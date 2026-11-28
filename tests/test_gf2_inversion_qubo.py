import unittest

from sat_qubo.bool_exp import MODINV_GF2_4
from sat_qubo.ksat_qubo import get_qubo_formula_library
from sat_qubo.multiplication_qubo import evaluate_qubo_encoding


class GF2InversionQuboTests(unittest.TestCase):
  def test_compact_modinv_gf2_4_formula_library_certificate(self):
    permutation = (
      0, 4, 12, 8, 1, 10, 14, 13,
      3, 11, 5, 9, 2, 7, 6, 15,
    )
    coefficients, auxiliary_functions = (
      get_qubo_formula_library()[MODINV_GF2_4]
    )
    self.assertEqual(len(coefficients), 46)
    self.assertEqual(max(map(abs, coefficients)), 38)
    self.assertEqual(len(auxiliary_functions), 1)

    for first in range(16):
      first_bits = tuple(
        (first >> shift) & 1 for shift in (3, 2, 1, 0)
      )
      for second in range(16):
        second_bits = tuple(
          (second >> shift) & 1 for shift in (3, 2, 1, 0)
        )
        energies = tuple(
          evaluate_qubo_encoding(
            coefficients, first_bits + second_bits, (auxiliary,)
          )
          for auxiliary in (0, 1)
        )
        self.assertGreaterEqual(min(energies), 0)
        if second == permutation[first]:
          self.assertEqual(min(energies), 0)
        else:
          self.assertGreaterEqual(min(energies), 1)


if __name__ == "__main__":
  unittest.main()
