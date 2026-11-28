import json
from pathlib import Path

from scripts.filter_modular_boundary_chambers import (
  filter_masks,
  semantic_left_position,
)


ROOT = Path(__file__).resolve().parents[1]


def test_conflict_filter_removes_exact_matching_state_pattern():
  modulus = 13
  position, first = semantic_left_position(modulus)
  rows = sorted(position)[:3]
  mask = 0
  choices = []
  for offset, row in enumerate(rows):
    bit = offset & 1
    mask |= bit << position[row]
    choices.append((row, bit))
  # Respect the solver's fixed complement orientation.
  mask &= ~(1 << position[first])
  choices[rows.index(first)] = (first, 0) if first in rows else choices[0]
  other = mask ^ (1 << position[rows[-1]])
  survivors = filter_masks(
    modulus, (mask, other), ({"choices": choices},)
  )
  assert mask not in survivors
  assert other in survivors


def test_p31_low_channel_arithmetic_families_are_exhausted_infeasible():
  root = ROOT / "research_results" / "linear_leaf" / "boundary_chambers"
  filtered = json.loads((root / "p31_filtered.json").read_text())
  chambers = json.loads((root / "p31.json").read_text())
  assert chambers["exact_region_count"] == chambers["chamber_count"] == 7164
  assert filtered["surviving_chambers"] == 8
  for channels in (2, 3, 4, 5):
    exhausted = json.loads(
      (root / f"p31_channels{channels}_exhaust.json").read_text()
    )
    assert len(exhausted["records"]) == 8
    assert exhausted["structured_sat"] == []
    assert {record["status"] for record in exhausted["records"]} == {
      "infeasible"
    }
    assert {record["node_count"] for record in exhausted["records"]} == {1.0}
