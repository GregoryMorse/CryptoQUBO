from scripts.derive_dyadic_compact_state_lift import (
  greedily_compact_state_basis, lift_compact,
  optimized_exponent_eleven_base, solve_modular_affine_weights,
  synthesize_ideal_graph,
)
from scripts.derive_dyadic_quadratic_gate_lift import _base, lift, verify
from scripts.derive_dyadic_quadratic_gate_lift import Signal


def test_majority_graph_is_recovered():
  # Majority of three: truth bits 00010111 in little-endian input order.
  truth = sum(
    (int(((p & 1) + ((p >> 1) & 1) + ((p >> 2) & 1)) >= 2) << p)
    for p in range(8)
  )
  result = synthesize_ideal_graph(3, truth, 8)
  assert result is not None
  assert result.maximum_coefficient <= 3


def test_first_compact_lift_is_exact():
  exponent, offset, signals = _base()
  exponent, offset, signals, record = lift_compact(
    exponent, offset, signals, maximum_fanin=4, coefficient_cap=8,
  )
  assert exponent == 8
  assert record["state_signals"] == 2
  assert record["radix_variables"] == 16
  verify(exponent, offset, signals)


def test_two_gate_mode_reaches_exponent_nine():
  exponent, offset, signals = _base()
  for _ in range(2):
    exponent, offset, signals, record = lift_compact(
      exponent, offset, signals, maximum_fanin=4, coefficient_cap=8,
      maximum_new_gates=2,
    )
  assert exponent == 9
  assert record["new_gates"] <= 2
  verify(exponent, offset, signals)


def test_modular_solver_and_compactor_preserve_identity():
  exponent, offset, signals = _base()
  exponent, offset, signals, _ = lift(exponent, offset, signals, 4)
  solution = solve_modular_affine_weights(exponent, signals)
  assert solution is not None
  compact_offset, compact, _ = greedily_compact_state_basis(exponent, signals)
  assert len(compact) <= len(signals)
  verify(exponent, compact_offset, compact)


def test_modular_solver_preserves_liftable_nullspace_branches():
  # The former greedy bit lift chose a valid mod-2 representative that did
  # not lift to mod 8 and incorrectly returned None.  The complete affine
  # system has the verified solution offset=1, weights=(2, 6, 0, 4).
  signals = [
    Signal(f"s{index}", column, 0, "test")
    for index, column in enumerate((9, 3, 3, 10))
  ]
  solution = solve_modular_affine_weights(3, signals)
  assert solution is not None
  offset, weights = solution
  decoded = [
    Signal(signal.name, signal.column, weight, signal.kind)
    for signal, weight in zip(signals, weights)
  ]
  verify(3, offset, decoded)


def test_optimized_exponent_eleven_base():
  exponent, offset, signals = optimized_exponent_eleven_base()
  assert exponent == 11
  assert sum(signal.kind != "input" for signal in signals) == 9
  verify(exponent, offset, signals)
