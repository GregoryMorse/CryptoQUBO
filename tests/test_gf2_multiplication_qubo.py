import unittest
from itertools import product

from compiler.gf2_multiplication_qubo import (
  make_mul_gf2_4_relation,
  mul_gf2_4_composed_auxiliary_names,
  mul_gf2_4_composed_witness_trace,
  mul_gf2_4_integer,
  mul_gf2_4_trade_calibration,
  mul_gf2_4_trade_clique_certificate,
  verify_mul_gf2_4_trade_clique,
)


class GF2MultiplicationQuboTests(unittest.TestCase):
  def test_relation_has_one_output_per_operand_pair(self):
    relation = make_mul_gf2_4_relation()
    self.assertEqual(
      sum(
        relation(*bits)
        for bits in product((0, 1), repeat=12)
      ),
      256,
    )

  def test_integer_table_is_a_field_multiplication_table(self):
    self.assertTrue(all(
      mul_gf2_4_integer(0, value) == 0
      and mul_gf2_4_integer(value, 0) == 0
      and mul_gf2_4_integer(15, value) == value
      and mul_gf2_4_integer(value, 15) == value
      for value in range(16)
    ))
    for nonzero in range(1, 16):
      self.assertEqual(
        {mul_gf2_4_integer(nonzero, value) for value in range(16)},
        set(range(16)),
      )

  def test_composed_trace_is_complete_and_boolean(self):
    names = mul_gf2_4_composed_auxiliary_names()
    self.assertEqual(len(names), 20)
    self.assertEqual(len(set(names)), 20)
    relation = make_mul_gf2_4_relation()
    for bits in product((0, 1), repeat=12):
      if relation(*bits):
        trace = mul_gf2_4_composed_witness_trace(*bits)
        self.assertEqual(len(trace), 20)
        self.assertLessEqual(set(trace), {0, 1})

  def test_k8_lower_bound_certificate(self):
    certificate = mul_gf2_4_trade_clique_certificate()
    self.assertEqual(len(certificate.vertices), 8)
    self.assertEqual(len(certificate.invalid_sides), 28)
    self.assertEqual(certificate.auxiliary_lower_bound, 3)
    self.assertEqual(
      verify_mul_gf2_4_trade_clique(certificate),
      (
        True,
        "verified K8 pair-syndrome clique; every direct ideal QUBO needs "
        "at least three auxiliaries",
      ),
    )

  def test_trade_calibration(self):
    self.assertEqual(
      mul_gf2_4_trade_calibration(),
      {
        "semantic_variables": 12,
        "true_rows": 256,
        "hyperedges": 34_988,
        "clique_size": 8,
        "auxiliary_lower_bound": 3,
        "status": "proved",
      },
    )


if __name__ == "__main__":
  unittest.main()
