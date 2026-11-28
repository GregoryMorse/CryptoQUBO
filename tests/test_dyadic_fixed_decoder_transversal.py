from __future__ import annotations

import json
from pathlib import Path

from scripts.search_dyadic_fixed_decoder_transversal import (
  _decoder_labels,
  _margins,
)
from scripts.search_dyadic_free_state_decoder_benders import _problem


ROOT = Path(__file__).resolve().parents[1]


def test_selected_frontier_decoder_has_only_valid_redundant_labels():
  decoder = json.loads((
    ROOT / "research_results/dyadic_quotient_module_20260818/"
    "redundant_decoder_frontier/decoder_1.json"
  ).read_text(encoding="utf-8"))
  _bits, _features, packed, _inverse, targets, _warm, _fixed = _problem(10, 5)
  labels = _decoder_labels(
    decoder["offset"], tuple(decoder["input_weights"]),
    tuple(decoder["state_weights"]), packed, targets,
  )
  assert len(labels) == 512
  assert all(len(valid) >= 2 for valid in labels)
  margins = _margins(packed, labels, 5)
  for row, valid in enumerate(labels):
    block = margins[(packed[row] << 5):((packed[row] + 1) << 5)]
    assert tuple(index for index, margin in enumerate(block) if margin == 0) == valid
