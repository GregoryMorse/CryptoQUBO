from __future__ import annotations

import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from search_dyadic1024_seeded_relation_cut import candidate_pool


def test_relation_pool_contains_half_and_full_adders() -> None:
  candidates = candidate_pool((0, 1, 2))
  assert candidates
  assert {candidate["cell"] for candidate in candidates} == {
    "half_adder", "full_adder"
  }


def test_relation_outputs_are_canonical_and_novel() -> None:
  candidates = candidate_pool((0, 1, 2))
  keys = []
  for candidate in candidates:
    columns = candidate["novel_columns"]
    assert 1 <= len(columns) <= 2
    assert len(columns) == len(set(columns))
    assert all(column <= bytes(1 - bit for bit in column) for column in columns)
    keys.append(columns)
  assert len(keys) == len(set(keys))


def test_relation_pool_is_deterministic() -> None:
  assert candidate_pool((0, 2, 5)) == candidate_pool((0, 2, 5))
