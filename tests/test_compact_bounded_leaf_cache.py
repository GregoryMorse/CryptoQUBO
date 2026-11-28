from __future__ import annotations

import itertools
from pathlib import Path

import pytest

from sat_qubo.factoring_qubo import _modular_leaf_override
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)


ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json"


@pytest.mark.parametrize(
  "modulus,total_variables,max_coefficient",
  [
    (23, 13, 2),
    (25, 14, 8),
    (27, 14, 4),
    (29, 16, 71),
    (31, 16, 512),
    (47, 18, 134),
    (53, 20, 37),
  ],
)
def test_compact_bounded_leaf_is_exhaustively_valid(
  modulus, total_variables, max_coefficient,
):
  entry = load_modular_cache(CACHE)[modulus, 1, False]
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3]),
  )
  coefficients = tuple(map(int, entry[6]))
  auxiliary_count = len(entry[7])
  assert problem.n + auxiliary_count == total_variables
  assert max(map(abs, coefficients)) == max_coefficient
  assert sum(entry[2]) == modulus
  assert sum(entry[3]) == modulus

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
  # Primitive exact certificates need a positive invalid gap; it need not be
  # normalized to exactly one (p=29, for example, has minimum gap 30).
  assert minimum_invalid is not None and minimum_invalid >= 1


def test_compact_bounded_leaf_catalog_is_crt_selectable():
  for modulus in (23, 25, 27, 29, 31, 47, 53, 59):
    assert _modular_leaf_override(modulus, 1, str(CACHE)) is not None


@pytest.mark.parametrize("modulus,total_variables", [(53, 20), (59, 20)])
def test_large_exact_transfer_leaf_metadata(modulus, total_variables):
  entry = load_modular_cache(CACHE)[modulus, 1, False]
  assert len(entry[2]) + len(entry[3]) + len(entry[7]) == total_variables
  assert len(entry[7]) == 0
  assert sum(entry[2]) == modulus
  assert sum(entry[3]) == modulus


def test_compact_bounded_leaf_summary_is_generated():
  summary = CACHE.with_suffix(".txt").read_text(encoding="utf-8")
  assert "n=23 k=1" in summary and "vars=12 aux=1 max|Q|=2" in summary
  assert "n=25 k=1" in summary and "vars=14 aux=0 max|Q|=8" in summary
  assert "n=27 k=1" in summary and "vars=14 aux=0 max|Q|=4" in summary
  assert "n=29 k=1" in summary and "vars=16 aux=0 max|Q|=71" in summary
  assert "n=31 k=1" in summary and "vars=16 aux=0 max|Q|=512" in summary
  assert "n=47 k=1" in summary and "vars=18 aux=0 max|Q|=134" in summary
  assert "n=53 k=1" in summary and "vars=20 aux=0 max|Q|=37" in summary
  assert "n=59 k=1" in summary and "vars=20 aux=0 max|Q|=480" in summary
