from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

from scripts.analyze_repeated_radix_group_components import (
  canonical_under_blocks,
  collect_verified,
  decompose_quadratic,
  is_block_invariant,
  pair_selector_normal_form,
  radix_blocks,
  reconstruct_decomposition,
  repeated_pair_selector,
  summarize,
)


ROOT = Path(__file__).resolve().parents[1]


def _pairs(width: int, values: list[int]):
  keys = [
    (first, second)
    for first in range(width)
    for second in range(first + 1, width)
  ]
  return dict(zip(keys, map(Fraction, values)))


def test_decomposition_reconstructs_exactly():
  linear = list(map(Fraction, (2, -1, 0, 1, -2)))
  pairs = _pairs(5, (2, -2, 1, 0, -1, 2, 0, 1, -2, 2))
  blocks = ((0, 1, 2), (3, 4))
  components = decompose_quadratic(linear, pairs, blocks)
  reconstructed = reconstruct_decomposition(components)
  assert reconstructed == (linear, pairs)


def test_invariant_quadratic_has_no_breaking_component():
  linear = list(map(Fraction, (1, 1, -2, -2)))
  pairs = _pairs(4, (3, 5, 5, 5, 5, -1))
  blocks = ((0, 1), (2, 3))
  components = decompose_quadratic(linear, pairs, blocks)
  assert all(value == 0 for value in components["first_order"][0])
  assert all(value == 0 for value in components["first_order"][1].values())
  assert all(value == 0 for value in components["second_order"][1].values())


def test_repeated_pair_selector_is_swap_anti_invariant():
  linear = list(map(Fraction, (2, -2, 0)))
  pairs = _pairs(3, (0, 2, -1))
  blocks = ((0, 1), (2,))
  selector = repeated_pair_selector((0, 1), linear, pairs, blocks, 2)
  assert selector["raw_field"] == [4, 3]
  assert selector["support"] == 2
  assert not is_block_invariant((0, 1), linear, pairs)


def test_block_canonicalization_removes_equal_coordinate_swap():
  linear = list(map(Fraction, (2, -1, 0)))
  pairs = _pairs(3, (1, -2, 2))
  blocks = ((0, 1), (2,))
  canonical = canonical_under_blocks(linear, pairs, Fraction(1), blocks)
  swapped_linear = [linear[1], linear[0], linear[2]]
  swapped_pairs = _pairs(3, (pairs[0, 1], pairs[1, 2], pairs[0, 2]))
  assert canonical == canonical_under_blocks(
    swapped_linear, swapped_pairs, Fraction(1), blocks
  )


def test_pair_selector_normal_form_extracts_fields_and_double_character():
  # Two repeated pairs.  The cross matrix [[3, 1], [-1, 1]] has
  # z0*s1=1, s0*z1=0, and z0*z1=1 contributions.
  linear = list(map(Fraction, (2, 0, -1, 1)))
  pairs = _pairs(4, (4, 3, 1, -1, 1, 2))
  blocks = ((0, 1), (2, 3))
  normal = pair_selector_normal_form(blocks, blocks, linear, pairs)
  assert normal["selectors"][0]["alpha"] == 1
  assert normal["selectors"][0]["repeated_count_fields"] == {"1": 1}
  assert normal["pair_couplings"] == [{"selectors": [0, 1], "kappa": 1}]
  assert normal["support_pattern"]["nonzero_pair_couplings"] == 1


def test_verified_catalog_exhibits_semantic_but_not_qubo_symmetry(tmp_path):
  payload = summarize(collect_verified((11, 13, 17, 19)))
  assert payload["by_modulus"]["17"]["certificate_count"] == 32
  assert payload["by_modulus"]["17"]["certificates_with_repetition"] == 31
  assert payload["by_modulus"]["19"]["certificates_with_repetition"] == 2
  assert payload["global"]["repeated_block_count"] > 0
  assert payload["global"]["invariant_repeated_block_count"] == 0
  # Ensure the report remains ordinary JSON rather than relying on Fraction.
  path = tmp_path / "report.json"
  path.write_text(json.dumps(payload), encoding="utf-8")
  assert json.loads(path.read_text(encoding="utf-8"))["certificate_count"] == 43
