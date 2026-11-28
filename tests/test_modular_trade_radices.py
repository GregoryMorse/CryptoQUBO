import itertools
import json
from collections import Counter
from pathlib import Path

from scripts.analyze_modular_trade_radices import complete_bases
from scripts.analyze_modular_trade_radices import modular_trade_problem


ROOT = Path(__file__).resolve().parents[1]


def test_p47_all_six_bit_quotient_radices_trade_frontier():
  artifact = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_radix_evasion.json"
    ).read_text(encoding="utf-8")
  )
  bases = tuple(complete_bases(45, 6))
  assert len(bases) == 281
  assert {tuple(record["basis"]) for record in artifact["records"]} == set(bases)
  assert artifact["state_width_histogram"] == {
    "0": 0,
    "1": 8,
    "2": 273,
    "unresolved": 0,
  }
  assert [
    tuple(record["basis"])
    for record in artifact["records"]
    if record["minimum_trade_state_bits"] == 1
  ] == [
    (1, 1, 3, 6, 11, 23),
    (1, 1, 3, 6, 12, 22),
    (1, 1, 3, 6, 12, 23),
    (1, 1, 3, 6, 12, 24),
    (1, 2, 4, 4, 11, 23),
    (1, 2, 4, 4, 12, 22),
    (1, 2, 4, 4, 12, 23),
    (1, 2, 4, 4, 12, 24),
  ]

  valid_rows, quotient, pairs, trades = modular_trade_problem(47)
  witness = artifact["first_witnesses"]["1"]
  basis = tuple(witness["basis"])
  rows = {item["semantic_row"]: item for item in witness["representations"]}
  assert set(rows) == set(valid_rows)
  for row, item in rows.items():
    assert (item["x"], item["y"]) == pairs[row]
    assert item["quotient"] == quotient[row]
    assert sum(
      weight for bit, weight in enumerate(basis)
      if (item["mask"] >> bit) & 1
    ) == quotient[row]
  for edge in trades:
    quotient_syndrome = 0
    state_syndrome = 0
    for row in edge:
      quotient_syndrome ^= rows[row]["mask"]
      state_syndrome ^= rows[row]["state"]
    assert quotient_syndrome or state_syndrome


def test_p47_first_seven_weight_basis_is_stateless_at_trade_layer():
  artifact = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_radix_width7_first_witness.json"
    ).read_text(encoding="utf-8")
  )
  assert artifact["basis_count"] == 1
  assert artifact["state_width_histogram"] == {"0": 1, "unresolved": 0}
  witness = artifact["first_witnesses"]["0"]
  basis = tuple(witness["basis"])
  assert basis == (1, 1, 1, 2, 6, 11, 23)
  assert sum(basis[:5]) == basis[5] == 11

  valid_rows, quotient, _pairs, trades = modular_trade_problem(47)
  rows = {item["semantic_row"]: item for item in witness["representations"]}
  assert set(rows) == set(valid_rows)
  for row, item in rows.items():
    assert sum(
      weight for bit, weight in enumerate(basis)
      if (item["mask"] >> bit) & 1
    ) == quotient[row]
  for edge in trades:
    syndrome = 0
    for row in edge:
      syndrome ^= rows[row]["mask"]
    assert syndrome


def test_p47_complete_seven_weight_trade_census():
  artifact = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_radix_width7_state0.json"
    ).read_text(encoding="utf-8")
  )
  records = artifact["records"]
  assert artifact["basis_count"] == len(records) == 37_423
  assert artifact["trade_count"] == 124
  assert artifact["state_width_histogram"] == {
    "0": 2_568,
    "unresolved": 34_855,
  }

  winners = [
    record for record in records
    if record["minimum_trade_state_bits"] == 0
  ]
  assert len(winners) == 2_568
  assert Counter(sum(record["basis"][:5]) for record in winners) == {
    11: 30,
    12: 128,
    13: 318,
    14: 376,
    15: 555,
    16: 337,
    17: 445,
    18: 195,
    19: 184,
  }
