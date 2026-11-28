from scripts.search_dyadic_majority_cut_rewrites import (
  _candidate_cells, _closure_correct_removals,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal, _column


def test_removals_preserve_dependency_closure():
  signals = [
    Signal("x", 0, 0, "input"),
    Signal("a", 0, 0, "majority", (0,)),
    Signal("b", 0, 0, "majority", (1,)),
    Signal("c", 0, 0, "majority", (0,)),
  ]
  removals = set(_closure_correct_removals(signals, 2))
  assert (1, 2) in removals
  assert (2, 3) in removals
  assert (1, 3) not in removals


def test_candidate_majority_columns_are_distinct_and_exact():
  rows = 8
  signals = [
    Signal(f"x{i}", _column((row >> i) & 1 for row in range(rows)), 0,
           "input")
    for i in range(3)
  ]
  candidates = list(_candidate_cells(signals, rows, False, False))
  assert len(candidates) == 1
  expected = _column(
    int(((row & 1) + ((row >> 1) & 1) + ((row >> 2) & 1)) >= 2)
    for row in range(rows)
  )
  assert candidates[0].column == expected


def test_closure_correct_removal_allows_dependency_remapping():
  signals = [
    Signal("x", 0, 0, "input"),
    Signal("leaf", 0, 0, "majority", (0,)),
    Signal("parent", 0, 0, "majority", (0,)),
    Signal("child", 0, 0, "majority", (2,)),
  ]
  removed = (1,)
  assert removed in _closure_correct_removals(signals, 1)
  survivor_indices = [i for i in range(len(signals)) if i not in removed]
  old_to_new = {old: new for new, old in enumerate(survivor_indices)}
  assert tuple(old_to_new[p] for p in signals[3].inputs) == (1,)
