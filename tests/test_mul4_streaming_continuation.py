from scripts.search_mul4_streaming_continuation import (
  mul4_five_state_continuation_problem,
  mul4_streaming_continuation_problem,
)
from compiler.multiplication_window_qubo import (
  low_three_column_state_exposing_tile,
)


def test_mul4_streaming_continuation_care_set_and_recurrence():
  table, care, candidates = mul4_streaming_continuation_problem()
  assert len(table) == len(care) == 1 << 15
  assert sum(care) == 256 * 32
  assert sum(valid and cared for valid, cared in zip(table, care)) == 256
  assert candidates
  assert len({column for _name, column in candidates}) == len(candidates)
  assert all(len(column) == 1 << 15 for _name, column in candidates)
  assert any(name.startswith("carry_after_3") for name, _ in candidates)
  assert any(name == "a3*b3" for name, _ in candidates)

  for first in range(16):
    for second in range(16):
      low_total = sum(
        (
          ((first >> left) & 1) & ((second >> right) & 1)
        ) << (left + right)
        for left in range(4)
        for right in range(4)
        if left + right < 3
      )
      carry = low_total >> 3
      high = (first * second) >> 3
      row = (first << 11) | (second << 7) | (carry << 5) | high
      assert care[row]
      assert table[row]


def test_existing_low_tile_witnesses_are_free_continuation_context():
  table, care, candidates = mul4_streaming_continuation_problem((0, 2, 3))
  assert len(table) == len(care) == 1 << 18
  assert sum(care) == 256 * 32
  assert sum(valid and cared for valid, cared in zip(table, care)) == 256
  assert all(len(column) == 1 << 18 for _name, column in candidates)

  # The second mined witness has one alternate zero value when both low
  # operand prefixes are seven; the continuation care set must admit both.
  ambiguous_table, ambiguous_care, _ = (
    mul4_streaming_continuation_problem((1,))
  )
  assert sum(ambiguous_care) == (256 + 4) * 32
  assert sum(
    valid and cared
    for valid, cared in zip(ambiguous_table, ambiguous_care)
  ) == 256 + 4


def test_rank_five_core_state_is_valid_continuation_context():
  table, care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4)
  )
  assert len(table) == len(care) == 1 << 18
  assert candidates
  assert all(len(column) == 1 << 18 for _name, column in candidates)
  assert sum(care) == 256 * 32
  assert sum(valid and cared for valid, cared in zip(table, care)) == 256
  core = low_three_column_state_exposing_tile()
  for first in range(16):
    for second in range(16):
      low = first * second & 7
      semantic = (
        tuple(first >> bit & 1 for bit in range(3))
        + tuple(second >> bit & 1 for bit in range(3))
        + tuple(low >> bit & 1 for bit in range(3))
      )
      for label in range(32):
        state = tuple(label >> (4 - bit) & 1 for bit in range(5))
        row = (first << 14) | (second << 10) | (label << 5)
        assert care[row] == (core.energy(semantic + state) == 0)


def test_learned_3x4_states_extend_the_structural_candidate_library():
  _table, _care, structural = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4)
  )
  _table, _care, learned = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4), include_learned_candidates=True
  )
  assert len(structural) == 20
  assert len(learned) > len(structural)
  names = {name for name, _column in learned}
  assert any(name.startswith("mul3x4(a_low,b)") for name in names)
  assert any(name.startswith("mul3x4(b_low,a)") for name in names)
