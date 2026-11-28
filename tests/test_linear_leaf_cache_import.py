import itertools
import json
from pathlib import Path

from compiler.atom_qubo import evaluate_qubo
from sat_qubo.modular_cache import modular_leaf_cache_entry


ROOT = Path(__file__).resolve().parents[1]


def _legacy_energy(entry, inputs, auxiliaries):
  coefficients = iter(entry[6])
  energy = sum(bit * next(coefficients) for bit in inputs)
  energy += sum(
    inputs[first] * inputs[second] * next(coefficients)
    for first in range(len(inputs))
    for second in range(first + 1, len(inputs))
  )
  energy += sum(
    inputs[index] * auxiliaries[aux] * next(coefficients)
    for aux in range(len(auxiliaries))
    for index in range(len(inputs))
  )
  energy += sum(bit * next(coefficients) for bit in auxiliaries)
  energy += sum(
    auxiliaries[first] * auxiliaries[second] * next(coefficients)
    for first in range(len(auxiliaries))
    for second in range(first + 1, len(auxiliaries))
  )
  energy += next(coefficients)
  return energy


def test_four_color_leaf_converts_without_changing_its_qubo():
  path = (
    ROOT / "research_results" / "linear_leaf" / "state_ladder"
    / "p13_state1_arithmetic_boundary_normalized_leaf.json"
  )
  payload = json.loads(path.read_text(encoding="utf-8"))
  key, entry = modular_leaf_cache_entry(payload)
  assert key == (13, 1, False)
  assert entry[:5] == (4, 4, (1, 2, 4, 8), (1, 2, 4, 8), ())
  assert len(entry[5]) == 12
  assert len(entry[7]) == payload["result"]["auxiliary_count"] == 5

  width = entry[0] + entry[1]
  auxiliaries = len(entry[7])
  original = tuple(payload["result"]["coefficients"])
  for bits in itertools.product((0, 1), repeat=width + auxiliaries):
    assert _legacy_energy(entry, bits[:width], bits[width:]) == (
      evaluate_qubo(original, bits)
    )

  for left, right, _output in entry[5]:
    inputs = tuple((left >> bit) & 1 for bit in range(entry[0]))
    inputs += tuple((right >> bit) & 1 for bit in range(entry[1]))
    aux = tuple(
      int((left, right) in one_set) for one_set in entry[7]
    )
    assert _legacy_energy(entry, inputs, aux) == 0
