import unittest

from compiler.gf2_inversion_qubo import (
  modinv_gf2_4_permutation,
  modinv_gf2_4_qubo,
  modinv_gf2_8_gadget_witness_trace,
  modinv_gf2_8_permutation,
  modinv_gf2_8_tower_trace,
  modinv_gf2_8_quadratic_trade_auxiliary,
  modinv_gf2_8_trade_calibration,
  verify_gf2_inversion_qubo,
  verify_modinv_gf2_4_minimality_certificate,
)


class GF2InversionQuboTests(unittest.TestCase):
  def test_modinv_gf2_8_tower_trace(self):
    inverse4 = modinv_gf2_4_permutation()
    for value in range(256):
      bits = tuple((value >> shift) & 1 for shift in reversed(range(8)))
      product_bits, inverse_input, inverse_output = (
        modinv_gf2_8_tower_trace(bits)
      )
      self.assertEqual(tuple(map(len, (
        product_bits, inverse_input, inverse_output
      ))), (4, 4, 4))
      input_integer = sum(
        bit << shift
        for bit, shift in zip(inverse_input, reversed(range(4)))
      )
      output_integer = sum(
        bit << shift
        for bit, shift in zip(inverse_output, reversed(range(4)))
      )
      self.assertEqual(output_integer, inverse4[input_integer])

  def test_modinv_gf2_8_gadget_witness_trace(self):
    seen = set()
    for value in range(256):
      bits = tuple((value >> shift) & 1 for shift in reversed(range(8)))
      witnesses = modinv_gf2_8_gadget_witness_trace(bits)
      self.assertEqual(len(witnesses), 19)
      self.assertTrue(set(witnesses) <= {0, 1})
      seen.add(witnesses)
    # The trace is not a collection of constants or duplicate padding.
    self.assertGreater(len(seen), 32)

  def test_tower_inverse_permutations_are_involutions(self):
    for permutation in (
        modinv_gf2_4_permutation(),
        modinv_gf2_8_permutation(),
    ):
      self.assertEqual(sorted(permutation), list(range(len(permutation))))
      self.assertTrue(all(
        permutation[permutation[value]] == value
        for value in range(len(permutation))
      ))

  def test_modinv_gf2_4_direct_qubo(self):
    encoding = modinv_gf2_4_qubo()
    self.assertEqual(encoding.auxiliary_count, 1)
    self.assertEqual(max(map(abs, encoding.coefficients)), 38)
    self.assertEqual(
      verify_gf2_inversion_qubo(encoding),
      (True, "verified"),
    )

  def test_modinv_gf2_4_auxiliary_minimum(self):
    self.assertEqual(
      verify_modinv_gf2_4_minimality_certificate(),
      (True, "verified globally minimal at one auxiliary"),
    )

  def test_modinv_gf2_8_trade_calibration(self):
    calibration = modinv_gf2_8_trade_calibration()
    self.assertEqual(calibration["hyperedges"], 78)
    self.assertEqual(calibration["width_zero"], "unsat")
    self.assertEqual(calibration["width_one"], "sat")

  def test_modinv_gf2_8_quadratic_anf_breaks_every_trade(self):
    from itertools import product

    from compiler.gf2_inversion_qubo import make_gf2_inversion_relation
    from compiler.trade_qubo import octahedral_trade_hyperedges

    relation = make_gf2_inversion_relation(8)
    table = tuple(
      relation(*bits) for bits in product((0, 1), repeat=16)
    )
    for edge in octahedral_trade_hyperedges(table, 16):
      syndrome = 0
      for row in edge:
        semantic = tuple(
          (row >> shift) & 1 for shift in reversed(range(16))
        )
        syndrome ^= modinv_gf2_8_quadratic_trade_auxiliary(semantic)
      self.assertEqual(syndrome, 1)


if __name__ == "__main__":
  unittest.main()
