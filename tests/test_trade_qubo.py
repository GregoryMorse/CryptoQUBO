import unittest

from compiler.trade_qubo import (
  boolean_quadratic_four_row_trades,
  find_trade_syndrome_coloring,
  minimum_trade_syndrome_width,
  octahedral_trade_hyperedges,
  one_bit_trade_inconsistency_core,
  verify_trade_syndrome_coloring,
)
from compiler.multiplication_qubo import make_rectangular_multiplication_relation


class TradeQuboTests(unittest.TestCase):
  def test_exact_small_trade_catalogue_sizes(self):
    self.assertEqual(len(boolean_quadratic_four_row_trades(2)), 0)
    self.assertEqual(len(boolean_quadratic_four_row_trades(3)), 1)
    self.assertEqual(len(boolean_quadratic_four_row_trades(4)), 20)
    self.assertEqual(len(boolean_quadratic_four_row_trades(5)), 260)

  def test_three_bit_ranges_recover_exact_widths(self):
    for lower in range(8):
      for upper in range(lower, 8):
        table = tuple(lower <= value <= upper for value in range(8))
        result = minimum_trade_syndrome_width(table, 3, 1)
        expected = 1 if (lower, upper) in ((0, 6), (1, 7)) else 0
        self.assertEqual(result.status, "sat")
        self.assertEqual(result.width, expected)
        self.assertEqual(
          verify_trade_syndrome_coloring(table, result),
          (True, "verified"),
        )

  def test_arbitrary_boolean_predicate(self):
    table = tuple(value.bit_count() % 2 == 0 for value in range(16))
    result = minimum_trade_syndrome_width(table, 4, 2)
    self.assertEqual(result.status, "sat")
    self.assertEqual(
      verify_trade_syndrome_coloring(table, result),
      (True, "verified"),
    )

  def test_care_mask_excludes_dont_care_trade_images(self):
    table = tuple(value <= 6 for value in range(8))
    self.assertEqual(len(octahedral_trade_hyperedges(table, 3)), 1)
    self.assertEqual(
      octahedral_trade_hyperedges(table, 3, care_mask=table),
      (),
    )

  def test_six_bit_exact_width_three_range(self):
    table = tuple(1 <= value <= 53 for value in range(64))
    width_two = find_trade_syndrome_coloring(table, 6, 2)
    self.assertEqual(width_two.status, "unsat")
    width_three = find_trade_syndrome_coloring(table, 6, 3)
    self.assertEqual(width_three.status, "sat")
    self.assertEqual(
      verify_trade_syndrome_coloring(table, width_three),
      (True, "verified"),
    )

  def test_two_by_three_has_a_six_row_one_bit_trade_obstruction(self):
    relation = make_rectangular_multiplication_relation(2, 3)
    edges = octahedral_trade_hyperedges(relation, 10)
    core = one_bit_trade_inconsistency_core(edges)
    self.assertIsNotNone(core)
    self.assertEqual(len(core.hyperedge_indices), 3)
    self.assertEqual(len(core.semantic_rows), 6)
    incidence = set()
    for edge_index in core.hyperedge_indices:
      for row in edges[edge_index]:
        if row in incidence:
          incidence.remove(row)
        else:
          incidence.add(row)
    self.assertFalse(incidence)


if __name__ == "__main__":
  unittest.main()
