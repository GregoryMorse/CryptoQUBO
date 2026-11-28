import pytest

from compiler.layered_potential_qubo import boundary_refinement_partition
from compiler.global_exposure_qubo import FixedWitnessQubo, verify_fixed_witness_qubo
from compiler.multiplication_qubo import (
  _THREE_BY_THREE_ATOM_COEFFICIENTS,
  evaluate_qubo_encoding,
  schoolbook_multiplication_qubo,
  three_by_three_sparse_patch_qubo,
)
from compiler.potential_qubo import discover_block_transition_system
from compiler.refinement_cegar_qubo import (
  _basic_exact_farkas_support,
  _exact_farkas_support,
  synthesize_one_bit_refinement_qubo,
)
from compiler.multibit_refinement_cegar_qubo import (
  _lex_leq_clauses,
  _xor_output_clauses,
  synthesize_multibit_refinement_qubo,
)
from compiler.scalable_exposure_qubo import (
  synthesize_fixed_multiplication_witness_qubo,
  verify_fixed_multiplication_qubo_exhaustive,
)
from compiler.trade_qubo import octahedral_trade_hyperedges

from tests.test_potential_qubo import multiplication_relation, two_by_k_layout


def test_compact_xor_output_cnf_is_exact():
  variables = (1, 2, 3, 4)
  clauses = _xor_output_clauses(variables, 5)
  assert len(clauses) == 16
  for assignment in range(1 << 5):
    value = {
      variable: (assignment >> (5 - variable)) & 1
      for variable in range(1, 6)
    }
    satisfied = all(any(
      value[abs(literal)] == (literal > 0) for literal in clause
    ) for clause in clauses)
    assert satisfied == (
      value[5] == (value[1] ^ value[2] ^ value[3] ^ value[4])
    )


def test_lexicographic_column_symmetry_break_is_exact():
  from pysat.solvers import Solver

  clauses, next_variable = _lex_leq_clauses((1, 2, 3), (4, 5, 6), 7)
  assert next_variable == 9
  for left in range(8):
    for right in range(8):
      assumptions = []
      for position, variable in enumerate((1, 2, 3)):
        bit = (left >> (2 - position)) & 1
        assumptions.append(variable if bit else -variable)
      for position, variable in enumerate((4, 5, 6)):
        bit = (right >> (2 - position)) & 1
        assumptions.append(variable if bit else -variable)
      with Solver(bootstrap_with=clauses) as solver:
        assert solver.solve(assumptions=assumptions) == (left <= right)


def test_maximum_seed_distance_without_minimum_does_not_crash():
  try:
    result = synthesize_multibit_refinement_qubo(
      (True, False),
      1,
      (),
      1,
      seed_columns=((0, 0),),
      maximum_seed_distance=0,
      time_limit=5,
    )
  except Exception as error:
    if error.__class__.__name__ == "GurobiError":
      pytest.skip(f"Gurobi license unavailable: {error}")
    raise
  assert result.status == "sat", result.message


def test_fixed_witness_verifier_respects_dont_care_rows():
  zero = FixedWitnessQubo(
    "sat", 1, 0, (0, 0), (), 0, 0, 0.0, "zero polynomial"
  )
  relation = lambda bit: not bit
  assert not verify_fixed_witness_qubo(relation, zero)[0]
  assert verify_fixed_witness_qubo(
    relation, zero, care_mask=(True, False)
  )[0]


def test_degenerate_farkas_cone_selects_an_exact_basic_ray():
  # Duplicate lower and upper moment rows make the full ray cone
  # multidimensional.  The strict normalizer must reject it, while the
  # secondary LP selects a two-row extreme ray that is rechecked exactly.
  active = (
    ("lower", 10, (1,), -1.0, 1),
    ("lower", 11, (1,), -1.0, 1),
    ("upper", 20, (1,), 1.0, 0),
    ("upper", 21, (1,), 1.0, 0),
  )
  assert _exact_farkas_support(active, 1) is None
  try:
    result = _basic_exact_farkas_support(active, 1)
  except Exception as error:
    if error.__class__.__name__ == "GurobiError":
      pytest.skip(f"Gurobi license unavailable: {error}")
    raise
  assert result is not None
  upper_rows, lower_rows = result
  assert len(upper_rows) == len(lower_rows) == 1
  assert upper_rows[0] in (20, 21)
  assert lower_rows[0] in (10, 11)


def test_boundary_partition_is_a_prefix_history_partition():
  relation = multiplication_relation(2, 3)
  source = discover_block_transition_system(relation, two_by_k_layout(3))
  first = boundary_refinement_partition(source, 1)
  second = boundary_refinement_partition(source, 2)
  true_rows = tuple(row for row, _states in source.true_row_states)
  assert len({first[row] for row in true_rows}) == 8
  assert len({second[row] for row in true_rows}) == 16
  assert all(first[row] >= 0 and second[row] >= 0 for row in true_rows)


def test_free_phase_bit_recovers_two_by_two_multiplier():
  relation = multiplication_relation(2, 2)
  source = discover_block_transition_system(relation, two_by_k_layout(2))
  partition = boundary_refinement_partition(source, 1)
  result = synthesize_one_bit_refinement_qubo(
    relation,
    8,
    (),
    refinement_partition=partition,
    trade_hyperedges=octahedral_trade_hyperedges(relation, 8),
    time_limit=30,
  )
  assert result.status == "sat", result.message
  assert result.encoding is not None
  assert result.encoding.auxiliary_count == 1
  assert "exact exhaustive" in result.encoding.message


def test_checked_in_three_by_three_sparse_patch_certificate():
  relation = multiplication_relation(3, 3)
  encoding = three_by_three_sparse_patch_qubo()
  assert encoding.n == 12
  assert encoding.nsubs == 6
  assert max(map(abs, encoding.coefficients)) == 445
  columns = tuple(
    tuple((mask >> row) & 1 for row in range(1 << 12))
    for mask in encoding.substitutions
  )
  atom = FixedWitnessQubo(
    "sat",
    12,
    6,
    _THREE_BY_THREE_ATOM_COEFFICIENTS,
    columns,
    0,
    0,
    0.0,
    "checked-in certificate",
  )
  assert verify_fixed_witness_qubo(relation, atom)[0]
  for first in range(8):
    for second in range(8):
      product = first * second
      original = tuple(
        (value >> shift) & 1
        for value, shifts in (
          (first, (2, 1, 0)),
          (second, (2, 1, 0)),
          (product, (5, 4, 3, 2, 1, 0)),
        )
        for shift in shifts
      )
      row = int("".join(map(str, original)), 2)
      auxiliary = tuple((mask >> row) & 1 for mask in encoding.substitutions)
      assert evaluate_qubo_encoding(
        encoding.coefficients, original, auxiliary
      ) == 0


def test_schoolbook_multiplier_is_exact_and_four_by_four_uses_fifteen():
  small = schoolbook_multiplication_qubo(2, 2)
  relation = multiplication_relation(2, 2)
  assert small.nsubs == 3
  for row in range(1 << small.n):
    original = tuple(
      (row >> shift) & 1 for shift in reversed(range(small.n))
    )
    energies = [
      evaluate_qubo_encoding(
        small.coefficients,
        original,
        tuple((auxiliary >> shift) & 1
              for shift in reversed(range(small.nsubs))),
      )
      for auxiliary in range(1 << small.nsubs)
    ]
    assert min(energies) >= 0
    assert (min(energies) == 0) == relation(*original)

  baseline = schoolbook_multiplication_qubo(4, 4)
  assert (baseline.n, baseline.nsubs) == (16, 15)
  for first in range(16):
    for second in range(16):
      output = first * second
      original = tuple(
        (value >> shift) & 1
        for value, shifts in (
          (first, (3, 2, 1, 0)),
          (second, (3, 2, 1, 0)),
          (output, (7, 6, 5, 4, 3, 2, 1, 0)),
        )
        for shift in shifts
      )
      row = int("".join(map(str, original)), 2)
      auxiliary = tuple(
        (mask >> row) & 1 for mask in baseline.substitutions
      )
      assert evaluate_qubo_encoding(
        baseline.coefficients, original, auxiliary
      ) == 0


def test_scalable_fixed_witness_oracle_closes_two_by_two_exactly():
  products = ((0, 0), (0, 1), (1, 0))
  witnesses = tuple(
    (lambda first, second: lambda left, right:
      ((left >> (1 - first)) & 1) & ((right >> (1 - second)) & 1))(
        *product
      )
    for product in products
  )
  result = synthesize_fixed_multiplication_witness_qubo(
    2,
    2,
    witnesses,
    time_limit=30,
    separator_time_limit=10,
    compute_iis=False,
  )
  assert result.status == "sat", result.message
  assert result.coefficients is not None
  assert "exact chunked exhaustive" in result.message
  assert verify_fixed_multiplication_qubo_exhaustive(
    2, 2, 3, result.coefficients, witnesses
  )[0]
