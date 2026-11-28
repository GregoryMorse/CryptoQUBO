from scripts.separate_low3_alternate_state import (
  low3_alternate_separator_problem,
)


def test_low3_alternate_separator_problem_has_64_zeros_and_one_false_care():
  table, care, canonical, alternate = low3_alternate_separator_problem()
  assert len(table) == len(care) == 1 << 14
  assert len(canonical) == len(set(canonical)) == 64
  assert sum(table) == 64
  assert sum(care) == 65
  assert care[alternate] and not table[alternate]
