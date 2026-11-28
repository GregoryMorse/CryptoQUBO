from pathlib import Path

from scripts.analyze_modular_state_index_rules import (
  bit_selectors,
  exact_operand_monomials,
  regress_rules,
  validate_rule,
)


def test_bit_selectors_capture_ranked_modulus_positions():
  selectors = bit_selectors(13)  # 1101b
  assert selectors["set-from-lsb-1"] == 2
  assert selectors["zero-from-msb-0"] == 1


def test_small_prime_fit_is_rejected_by_holdout_trades():
  catalog = exact_operand_monomials(Path("research_results/linear_leaf"))
  rules = regress_rules(catalog, (13, 19, 23, 29))
  assert len(rules) == 2
  assert all(
    any(item["status"] == "trade-infeasible" for item in validate_rule(
      rule, (37, 41, 43)
    ))
    for rule in rules
  )
