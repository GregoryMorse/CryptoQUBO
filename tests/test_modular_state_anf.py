import json
from pathlib import Path

from scripts.analyze_modular_state_anf import analyze
from scripts.analyze_modular_state_anf import minimum_term_anf


ROOT = Path(__file__).resolve().parents[1]


def test_minimum_term_anf_recovers_one_and_term():
  rows = tuple((first, second) for first in (0, 1) for second in (0, 1))
  values = tuple(first & second for first, second in rows)
  assert minimum_term_anf(rows, values, 2) == ((0, 1),)


def test_p31_exact_state_has_five_term_cubic_extension():
  source = (
    ROOT / "research_results" / "linear_leaf" / "state_ladder"
    / "p31_state1_full_circuit_cegar.json"
  )
  result = analyze(json.loads(source.read_text(encoding="utf-8")))
  assert result["minimum_degree"] == 3
  assert result["minimum_terms_at_degree"] == 5
  assert result["expression"] == (
    "y0 ^ y1*y4 ^ x2*y2*y3 ^ x3*y2*y4 ^ x4*y1*y3"
  )
