from scripts.search_modular_quotient_state_functions import (
  hypothesis_names,
  make_problem,
  quotient_trade_system,
  quotient_function_masks,
  state_column,
  state_value,
  trade_compatible,
)


def test_p13_quotient_function_space_and_trade_filter():
  problem = make_problem(13)
  assert problem.quotient_values == (0, 1, 2, 3, 5, 11)
  assert len(quotient_function_masks(problem)) == 32
  assert len(problem.residual_trades) == 1
  assert sum(
    trade_compatible(problem, mask)
    for mask in quotient_function_masks(problem)
  ) == 0
  system = quotient_trade_system(problem)
  assert not system.consistent
  assert system.inconsistency_core == (0,)


def test_p17_trade_system_leaves_five_free_bits_after_complement():
  problem = make_problem(17)
  system = quotient_trade_system(problem)
  assert system.consistent
  assert system.rank == 1
  assert system.free_dimension_mod_complement == 5
  assert sum(
    trade_compatible(problem, mask)
    for mask in quotient_function_masks(problem)
  ) == 32


def test_state_column_uses_mask_only_on_true_rows():
  problem = make_problem(13)
  mask = 0b101010
  column = state_column(problem, mask)
  for row in range(len(problem.predicate)):
    assert column[row] == (
      state_value(problem, mask, row) if problem.predicate[row] else 0
    )


def test_names_recognize_quotient_parity():
  problem = make_problem(13)
  mask = sum(
    (value & 1) << index
    for index, value in enumerate(problem.quotient_values)
  )
  assert "quotient-parity" in hypothesis_names(problem, mask)
