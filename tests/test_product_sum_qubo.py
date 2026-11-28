import unittest

from compiler.product_sum_qubo import (
  five_product_trade_clique_certificate,
  four_product_trade_clique_certificate,
  make_product_sum_relation,
  product_sum_qubo,
  six_product_trade_clique_certificate,
  verify_product_sum_trade_clique,
  verify_product_sum_qubo,
)
from compiler.trade_qubo import find_trade_syndrome_coloring


class ProductSumQuboTests(unittest.TestCase):

  def test_relation_layout(self):
    relation = make_product_sum_relation(3)
    # 1*1 + 0*1 + 1*1 = 2 = binary 10.
    self.assertTrue(relation(1, 1, 0, 1, 1, 1, 1, 0))
    self.assertFalse(relation(1, 1, 0, 1, 1, 1, 0, 1))

  def test_dimensions_and_coefficients_are_small_integers(self):
    for terms in range(1, 9):
      encoding = product_sum_qubo(terms)
      self.assertEqual(encoding.output_bits, terms.bit_length())
      self.assertEqual(encoding.semantic_count, 2 * terms + terms.bit_length())
      self.assertEqual(encoding.auxiliary_count, terms - 1)
      self.assertTrue(all(isinstance(value, int)
                          for value in encoding.coefficients))

  def test_exhaustive_through_four_products(self):
    for terms in range(1, 5):
      with self.subTest(terms=terms):
        valid, message = verify_product_sum_qubo(product_sum_qubo(terms))
        self.assertTrue(valid, message)

  def test_algebraic_verification_scales_without_truth_tables(self):
    encoding = product_sum_qubo(128)
    valid, message = verify_product_sum_qubo(encoding, exhaustive=False)
    self.assertTrue(valid, message)
    self.assertEqual(encoding.auxiliary_count, 127)

  def test_two_product_auxiliary_count_is_trade_optimal(self):
    relation = make_product_sum_relation(2)
    result = find_trade_syndrome_coloring(relation, 6, 0)
    self.assertEqual(result.status, "unsat")
    self.assertGreater(len(result.hyperedges), 0)

  def test_four_product_k5_proves_three_auxiliaries_necessary(self):
    for terms, factory, lower_bound in (
        (4, four_product_trade_clique_certificate, 3),
        (5, five_product_trade_clique_certificate, 4),
        (6, six_product_trade_clique_certificate, 5),
    ):
      with self.subTest(terms=terms):
        certificate = factory()
        valid, message = verify_product_sum_trade_clique(terms, certificate)
        self.assertTrue(valid, message)
        self.assertEqual(certificate.auxiliary_lower_bound, lower_bound)


if __name__ == "__main__":
  unittest.main()
