from scripts.enumerate_symmetric_vector_cells import (
  canonical_codes, output_word, solve_code,
)
import json
from pathlib import Path


def test_output_alias_quotient_is_complete():
  classes = canonical_codes(3, 2)
  assert sum(len(members) for _code, members in classes) == 4 ** 4
  assert len({member for _code, members in classes for member in members}) == 4 ** 4


def test_three_input_full_adder_is_a_verified_symmetric_cell():
  # Hamming weight -> (parity, carry).
  words = (0, 1, 2, 3)
  code = sum(word << (2 * weight) for weight, word in enumerate(words))
  result = solve_code(code, 3, 2)
  assert result["verified"]
  assert result["output_words_by_weight"] == list(words)


def test_checked_in_wider_census_counts():
  expected = {
    (4, 2): (136, 14),
    (4, 3): (816, 199),
    (5, 2): (528, 10),
    (5, 3): (5984, 442),
    (6, 2): (2080, 3),
    (6, 3): (45760, 619),
  }
  data = Path(__file__).resolve().parents[1] / "sat_qubo/data"
  for (inputs, outputs), (classes, feasible) in expected.items():
    payload = json.loads((data / (
      f"qubo_symmetric_vector_cells_{inputs}x{outputs}_unbounded.json"
    )).read_text(encoding="utf-8"))
    assert payload["total_output_alias_classes"] == classes
    assert sum(record["status"] == "sat" for record in payload["records"]) == feasible
    assert all(record["verified"] for record in payload["records"]
               if record["status"] == "sat")


def test_five_input_clipped_deficit_counter_closed_form():
  for weight in range(6):
    expected = max(0, min(3, 4 - weight))
    for u in (0, 1):
      for v in (0, 1):
        energy = (
          weight * weight - 9 * weight + 20
          + (3 * weight - 11) * u
          + (5 * weight - 16) * v + 7 * u * v
        )
        assert energy >= 0
        assert (energy == 0) == (u + 2 * v == expected)
