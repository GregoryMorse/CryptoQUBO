import itertools
import json
from pathlib import Path

from compiler.trade_qubo import (
  octahedral_trade_hyperedges,
  one_bit_trade_inconsistency_core,
)
from scripts.analyze_modular_quotient_trades import _bounded_weights, _encode


ROOT = Path(__file__).resolve().parents[1]


def test_p47_core_proves_one_state_impossible_for_bounded_quotient_witness():
  record = next(
    item for item in json.loads(
      (
        ROOT / "research_results" / "linear_leaf" / "trade_ladder.json"
      ).read_text(encoding="utf-8")
    )["records"]
    if item["modulus"] == 47
  )
  width = 6
  rows = tuple(itertools.product((0, 1), repeat=2 * width))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = tuple(
    left < 47 and right < 47 and left * right % 47 == 1
    for row in rows for left, right in (values(row),)
  )
  care = tuple(
    left < 47 and right < 47
    for row in rows for left, right in (values(row),)
  )
  quotient_weights = _bounded_weights(45)
  quotient = {
    index: _encode((left * right - 1) // 47, quotient_weights)
    for index, row in enumerate(rows)
    for left, right in (values(row),)
    if predicate[index]
  }
  residual = tuple(
    edge for edge in octahedral_trade_hyperedges(
      predicate, 2 * width, care_mask=care
    )
    if all(
      sum(quotient[row][coordinate] for row in edge) % 2 == 0
      for coordinate in range(len(quotient_weights))
    )
  )
  stored_core = tuple(
    tuple(item["semantic_row"] for item in edge)
    for edge in record["one_state_inconsistency_core"]
  )
  residual_sets = {frozenset(edge) for edge in residual}
  assert all(frozenset(edge) in residual_sets for edge in stored_core)

  proof = one_bit_trade_inconsistency_core(stored_core)
  assert proof is not None
  assert len(proof.hyperedge_indices) == 3
  assert len(proof.semantic_rows) == 6
  assert record["minimum_trade_state_bits"] == 2

  start = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_state2_start.json"
    ).read_text(encoding="utf-8")
  )["records"][0]
  colors = {
    item["semantic_row"]: item["state"]
    for item in start["state_witnesses"]
  }
  assert set(colors.values()) == {0, 1, 2, 3}
  for edge in residual:
    syndrome = 0
    for row in edge:
      syndrome ^= colors[row]
    assert syndrome != 0
