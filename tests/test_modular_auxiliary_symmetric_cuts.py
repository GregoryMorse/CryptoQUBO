import json
from pathlib import Path

from scripts.analyze_modular_auxiliary_symmetric_cuts import analyze


ROOT = Path(__file__).resolve().parents[1]


def test_p23_auxiliary_is_a_three_input_symmetric_cut_on_zero_chart() -> None:
  payload = json.loads((
    ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2_aux.json"
  ).read_text(encoding="utf-8"))
  entry = next(item for item in payload["entries"] if item["modulus"] == 23)
  result = analyze(entry, 6)
  assert result["minimum_symmetric_cut_arity"] == 3
  assert result["matches_at_minimum_arity"] >= 1
  assert any(
    match["input_names"] == ["L0", "L4", "R0"]
    and match["phase_mask"] == 2
    and match["accepted_observed_weights"] == [0, 1]
    for match in result["matches"]
  )
