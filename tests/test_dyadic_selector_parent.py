from __future__ import annotations

import json
from pathlib import Path

from scripts.generate_dyadic_selector_parent import selector
from scripts.scan_dyadic_selector_parent_portfolio import (
  parent_payload, selector_specs,
)


ROOT = Path(__file__).resolve().parents[1]


def test_selector_portfolio_size_and_values():
  specs = selector_specs(7)
  assert len(specs) == 65
  assert len(set(specs)) == 65
  residue = 0b1011011 * 2 + 1
  assert selector("bit:0;bit:1", residue, 4) == 3
  assert selector("xor:0,1;majority:0,1,2", residue, 4) in range(4)


def test_absolute_selector_parent_is_a_complete_inverse_chart():
  payload = parent_payload(256, "bit:0", "majority:0,1,4")
  left = payload["left_basis"]
  right = payload["right_basis"]
  semantics = set()
  for row in payload["zero_rows"]:
    x = sum(weight * bit for weight, bit in zip(left, row)) % 256
    y = sum(
      weight * bit for weight, bit in zip(right, row[len(left):])
    ) % 256
    assert x * y % 256 == 1
    semantics.add((x, y))
  assert len(semantics) == 128


def test_zero_perturbation_recovers_active_catalog_chart():
  payload = parent_payload(256, "0", "0", baseline_catalog=True)
  active = json.loads((
    ROOT / "research_results/maxq2_tournament/"
    "dyadic256_active_parent_20260815.json"
  ).read_text(encoding="utf-8"))
  assert set(map(tuple, payload["zero_rows"])) == set(
    map(tuple, active["zero_rows"])
  )
