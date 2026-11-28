import json
from pathlib import Path

from scripts.exactify_modular_quotient_state_witness import build_columns


ROOT = Path(__file__).resolve().parents[1]


def test_p47_trade_coloring_builds_complete_fixed_two_state_witness():
  source = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_state2_start.json"
    ).read_text(encoding="utf-8")
  )["records"][0]
  built = build_columns(47, 1, 2, source["state_witnesses"])
  assert built["input_count"] == 12
  assert built["quotient_weights"] == (1, 2, 4, 8, 16, 14)
  assert len(built["columns"]) == 8
  assert len(built["color_witnesses"]) == 46
  assert {item[2] for item in built["color_witnesses"]} == {0, 1, 2, 3}
  assert sum(built["predicate"]) == 46
