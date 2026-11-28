from scripts.search_modular_quotient_state_functions import make_problem
from scripts.search_modular_state_monomials import (
  monomial_candidates,
  quadratic_state_candidates,
  visible_columns,
)


def test_visible_columns_have_semantic_little_endian_names():
  problem = make_problem(13)
  columns = dict(visible_columns(problem))
  row = problem.true_rows[0]
  left, right = problem.true_pairs[0]
  assert tuple(columns[f"x{bit}"][row] for bit in range(problem.width)) == tuple(
    (left >> bit) & 1 for bit in range(problem.width)
  )
  assert tuple(columns[f"y{bit}"][row] for bit in range(problem.width)) == tuple(
    (right >> bit) & 1 for bit in range(problem.width)
  )


def test_trade_filter_finds_known_small_monomials():
  p13 = {name for name, _column in monomial_candidates(make_problem(13))}
  p17 = {name for name, _column in monomial_candidates(make_problem(17))}
  assert "x0*y1" in p13
  assert p17 == {"x2*q0", "y2*q0", "q0*q1"}


def test_p17_has_small_two_term_quadratic_anf_frontier():
  candidates = quadratic_state_candidates(make_problem(17), 2)
  assert len(candidates) == 202
  assert all("^" in expression for expression, _column in candidates)
  factored = quadratic_state_candidates(make_problem(17), 2, common_factor=True)
  assert factored
  assert all(
    set(expression.split("^")[0].split("*"))
    & set(expression.split("^")[1].split("*"))
    for expression, _column in factored
  )
  operand_factored = quadratic_state_candidates(
    make_problem(31), 2, common_factor=True, operand_only=True
  )
  assert operand_factored
  assert all("q" not in expression for expression, _column in operand_factored)
