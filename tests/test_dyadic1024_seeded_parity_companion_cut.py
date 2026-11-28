from __future__ import annotations

import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from search_dyadic1024_seeded_parity_companion_cut import (
  PARITY_CELLS,
  candidate_pool,
)


def test_all_five_exact_parity_cell_classes_are_enabled() -> None:
  assert len(PARITY_CELLS) == 5
  assert (False, 232, 232) in PARITY_CELLS


def test_parity_cell_pool_is_novel_deduplicated_and_bounded() -> None:
  candidates = candidate_pool((0, 1))
  assert candidates
  keys = []
  for candidate in candidates:
    assert candidate["local_maxQ"] == 2
    assert candidate["local_zero_hidden_auxiliary"] is True
    assert 1 <= candidate["novel_output_count"] <= 3
    assert len(candidate["novel_columns"]) == len(set(candidate["novel_columns"]))
    keys.append(candidate["novel_columns"])
  assert len(keys) == len(set(keys))
