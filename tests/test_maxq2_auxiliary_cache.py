from __future__ import annotations

import itertools
from pathlib import Path

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from sat_qubo.factoring_qubo import (
  _modular_leaf_override,
  mul_mod_n_eq_k_qubo,
)


ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2_aux.json"


def test_auxiliary_maxq2_cache_is_exhaustively_valid():
  entries = load_modular_cache(CACHE)
  assert (23, 1, False) in entries
  entry = entries[23, 1, False]
  problem = ExistentialModularMultiplicationProblem(
    23, 1, tuple(entry[2]), tuple(entry[3])
  )
  coefficients = tuple(map(int, entry[6]))
  auxiliary_count = len(entry[7])
  assert problem.n == 12
  assert auxiliary_count == 1
  assert max(map(abs, coefficients)) == 2

  covered = set()
  minimum_invalid = None
  for original in itertools.product((0, 1), repeat=problem.n):
    valid = problem.is_valid(original)
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_count):
      energy = qubo_energy(coefficients, original, auxiliary)
      assert energy >= (0 if valid else 1)
      if valid and energy == 0:
        covered.add(problem.residues(original))
      elif not valid:
        minimum_invalid = (
          energy if minimum_invalid is None else min(minimum_invalid, energy)
        )
  assert covered == set(problem.semantic_groups())
  assert minimum_invalid == 1


def test_auxiliary_maxq2_summary_is_generated():
  summary = CACHE.with_suffix(".txt").read_text(encoding="utf-8")
  assert "n=23 k=1" in summary
  assert "vars=12 aux=1 max|Q|=2" in summary


def test_auxiliary_maxq2_leaf_compiles_through_crt_leaf_interface():
  entry = _modular_leaf_override(23, 1, str(CACHE))
  assert entry is not None
  assert (entry[0], entry[1], len(entry[7])) == (7, 5, 1)
  result, bqm, const, submap, subidx = mul_mod_n_eq_k_qubo(
    [f"p{bit}" for bit in range(7)],
    [f"q{bit}" for bit in range(5)],
    23, 1, {}, 0, {}, 0, encoding=entry,
  )
  assert result == []
  assert subidx == 1 and len(submap) == 1
  assert const == 1
  assert max(map(abs, bqm.values())) == 2


def test_auxiliary_maxq2_override_retargets_by_right_radix_scaling():
  canonical = _modular_leaf_override(23, 1, str(CACHE))
  target_five = _modular_leaf_override(23, 5, str(CACHE))
  assert canonical is not None and target_five is not None
  assert target_five[2] == canonical[2]
  assert target_five[3] == tuple(
    (5 * weight) % 23 or 23 for weight in canonical[3]
  )
  assert target_five[6:] == canonical[6:]
