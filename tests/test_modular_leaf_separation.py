import itertools
import json
from pathlib import Path

import pytest

from compiler.atom_qubo import evaluate_qubo
from compiler.modular_leaf_separation import separate_modular_leaf_qubo


ROOT = Path(__file__).resolve().parents[1]


def _fix_suffix(coefficients, variable_count, suffix):
  visible = variable_count - len(suffix)
  constant = coefficients[0]
  linear = list(coefficients[1:1 + visible])

  def pair_position(first, second):
    before = first * (2 * variable_count - first - 1) // 2
    return 1 + variable_count + before + second - first - 1

  for index, bit in enumerate(suffix):
    absolute = visible + index
    if bit:
      constant += coefficients[1 + absolute]
      for first in range(visible):
        linear[first] += coefficients[pair_position(first, absolute)]
  pairs = [
    coefficients[pair_position(first, second)]
    for first in range(visible)
    for second in range(first + 1, visible)
  ]
  return tuple([constant] + linear + pairs)


def _exhaustive_minimum(modulus, target, qweights, coefficients, invalid_only):
  width = (modulus - 1).bit_length()
  best = None
  for bits in itertools.product((0, 1), repeat=2 * width + len(qweights)):
    first = sum(bits[bit] << bit for bit in range(width))
    second = sum(bits[width + bit] << bit for bit in range(width))
    if first >= modulus or second >= modulus:
      continue
    if invalid_only and first * second % modulus == target:
      continue
    energy = evaluate_qubo(coefficients, bits)
    if best is None or energy < best:
      best = energy
  return best


@pytest.mark.parametrize("color", (0, 1))
@pytest.mark.parametrize("invalid_only", (False, True))
def test_optimization_oracle_matches_exhaustive_p13_chart(color, invalid_only):
  pytest.importorskip("gurobipy")
  payload = json.loads((
    ROOT / "research_results" / "linear_leaf" / "state_ladder"
    / "p13_state1_arithmetic_boundary_normalized_leaf.json"
  ).read_text(encoding="utf-8"))
  full = tuple(payload["result"]["coefficients"])
  variable_count = payload["result"]["input_count"] + payload["result"]["auxiliary_count"]
  chart = _fix_suffix(full, variable_count, (color,))
  expected = _exhaustive_minimum(
    13, 1, payload["quotient_weights"], chart, invalid_only
  )
  result = separate_modular_leaf_qubo(
    13, 1, payload["quotient_weights"], chart,
    invalid_only=invalid_only, time_limit=30, threads=1,
  )
  assert result.status == "optimal"
  assert round(result.energy) == expected
  assert result.remainder == result.first * result.second % 13
  if invalid_only:
    assert result.remainder != 1
