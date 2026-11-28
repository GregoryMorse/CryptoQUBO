#!/usr/bin/env python3
"""Extract missing exact circuits and test coefficient-free transfer.

The input faces are catalog mixtures chosen only to remove every obstruction
currently recognized by the cycle/subcube routines while remaining a proper
subset of the catalog repair.  Their infeasibility is then exactified with a
rational Farkas certificate and deletion-shrunk on selected zero rows.

Transfer has a deliberately strict, reproducible meaning: operand swap,
coordinate permutations/injections, and constant new coordinates.  These
maps preserve every degree-at-most-two moment identity coefficient-free.  A
certificate transfers only when all mapped zero rows are valid candidate
witnesses and its mapped lower rows retain a positive weighted margin.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys
import time
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  ModularFarkasCertificate,
  exact_modular_qubo_farkas_certificate,
)
from scripts.analyze_contextual_patch_radius import (
  FixedZeroFieldSystem,
  _base_codebook,
  _catalog_codebook,
  recognized_trade,
  semantic_orbits,
)


def _fraction(value: Fraction) -> list[int]:
  return [value.numerator, value.denominator]


def _problem(modulus: int, cache_path: Path):
  entry = load_modular_cache(cache_path).get((modulus, 1, False))
  if entry is None:
    raise ValueError(f"catalog has no target-one leaf at modulus {modulus}")
  if entry[7]:
    raise ValueError("fixed zero-field circuit audit requires zero auxiliaries")
  return entry, ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3])
  )


def first_trade_free_catalog_mixture(problem, entry):
  """Find the smallest base/catalog mixture missed by current recognizers."""
  base = _base_codebook(
    problem,
    "complement_reverse_lexicographic",
    "complement_reverse_lexicographic",
  )
  catalog = _catalog_codebook(problem, entry)
  mismatch = {
    semantic for semantic in base if base[semantic] != catalog[semantic]
  }
  orbits = semantic_orbits(mismatch, problem.modulus)
  system = FixedZeroFieldSystem(problem)
  tested = 0
  for radius in range(len(orbits) + 1):
    for chosen in combinations(range(len(orbits)), radius):
      candidate = dict(base)
      for index in chosen:
        for semantic in orbits[index]:
          candidate[semantic] = catalog[semantic]
      tested += 1
      if recognized_trade(
          problem, candidate, include_balanced_coordinate_flip=False
      ) != (None, None):
        continue
      solved = system.solve(candidate)
      if solved.status == 2:
        return {
          "codebook": candidate,
          "radius": radius,
          "chosen_orbit_indices": chosen,
          "chosen_orbits": tuple(orbits[index] for index in chosen),
          "mixtures_tested": tested,
        }
  raise RuntimeError("no trade-free infeasible catalog mixture was found")


def deletion_shrink_exact_certificate(problem, codebook):
  """Return an inclusion-minimal selected-row Farkas support."""
  certificate = exact_modular_qubo_farkas_certificate(
    problem, [(row, ()) for row in codebook.values()]
  )
  if certificate is None:
    raise RuntimeError("the proposed face is not Farkas-infeasible")
  initial_zero_rows = len(certificate.zero_rows)
  support = [row for row, _auxiliary, _weight in certificate.zero_rows]
  calls = 1
  for row in tuple(support):
    trial = [candidate for candidate in support if candidate != row]
    candidate = exact_modular_qubo_farkas_certificate(
      problem, [(item, ()) for item in trial]
    )
    calls += 1
    if candidate is not None:
      support = trial
      certificate = candidate
  return certificate, {
    "exact_extractor_calls": calls,
    "initial_zero_support": initial_zero_rows,
    "shrunk_zero_support": len(certificate.zero_rows),
  }


def _certificate_payload(problem, certificate: ModularFarkasCertificate):
  zero_rows = []
  lower_rows = []
  for row, auxiliary, weight in certificate.zero_rows:
    if auxiliary:
      raise ValueError("this audit expects zero auxiliary bits")
    zero_rows.append({
      "row": list(row),
      "semantic": list(problem.residues(row)),
      "weight": _fraction(weight),
    })
  for row, auxiliary, weight in certificate.lower_rows:
    if auxiliary:
      raise ValueError("this audit expects zero auxiliary bits")
    valid = problem.is_valid(row)
    lower_rows.append({
      "row": list(row),
      "semantic": list(problem.residues(row)),
      "valid": valid,
      "margin": 0 if valid else 1,
      "weight": _fraction(weight),
    })
  unit_trade = (
    len(zero_rows) == len(lower_rows)
    and all(item["weight"] == [-1, 1] for item in zero_rows)
    and all(
      item["weight"] == [1, 1] and not item["valid"]
      for item in lower_rows
    )
  )
  return {
    "zero_rows": zero_rows,
    "lower_rows": lower_rows,
    "zero_support": len(zero_rows),
    "lower_support": len(lower_rows),
    "contradiction": _fraction(certificate.contradiction),
    "unit_equal_moment_trade": unit_trade,
  }


def discover_missing_circuit(modulus: int, cache_path=DEFAULT_MODULAR_CACHE):
  entry, problem = _problem(modulus, cache_path)
  mixture = first_trade_free_catalog_mixture(problem, entry)
  certificate, shrink = deletion_shrink_exact_certificate(
    problem, mixture["codebook"]
  )
  payload = {
    "modulus": modulus,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "variable_count": problem.n,
    "base": "complement_reverse_lexicographic",
    "trade_free_catalog_mixture_radius": mixture["radius"],
    "chosen_orbit_indices": list(mixture["chosen_orbit_indices"]),
    "chosen_orbits": [
      [list(semantic) for semantic in orbit]
      for orbit in mixture["chosen_orbits"]
    ],
    "mixtures_tested": mixture["mixtures_tested"],
    "legacy_recognized_trade": None,
    **shrink,
    "certificate": _certificate_payload(problem, certificate),
  }
  return payload, certificate, problem


def _half_variants(
    zero_half: np.ndarray,
    lower_half: np.ndarray,
    target_basis: Sequence[int],
    modulus: int,
):
  """Deduplicate all injections by their action on certificate rows."""
  source_width = zero_half.shape[1]
  target_width = len(target_basis)
  if source_width > target_width:
    return {}
  variants = {}
  for positions in combinations(range(target_width), source_width):
    extra = tuple(
      index for index in range(target_width) if index not in positions
    )
    for constants in product((0, 1), repeat=len(extra)):
      offset = sum(
        constants[index] * int(target_basis[position])
        for index, position in enumerate(extra)
      )
      for ordering in permutations(range(source_width)):
        weights = np.zeros(source_width, dtype=np.int64)
        for position, source in zip(positions, ordering):
          weights[source] = int(target_basis[position])
        zero_residues = tuple(map(
          int, (zero_half @ weights + offset) % modulus
        ))
        lower_residues = tuple(map(
          int, (lower_half @ weights + offset) % modulus
        ))
        key = zero_residues, lower_residues
        variants.setdefault(key, {
          "positions": list(positions),
          "extra_constants": list(constants),
          "source_order_at_positions": list(ordering),
        })
  return variants


def coordinate_injection_transfer(
    source_problem,
    certificate: ModularFarkasCertificate,
    target_problem,
):
  """Search every moment-preserving coordinate injection and operand swap."""
  source_split = len(source_problem.left_basis)
  zero = np.asarray([
    row for row, _auxiliary, _weight in certificate.zero_rows
  ], dtype=np.int8)
  lower = np.asarray([
    row for row, _auxiliary, _weight in certificate.lower_rows
  ], dtype=np.int8)
  lower_weights = tuple(
    weight for _row, _auxiliary, weight in certificate.lower_rows
  )
  records = []
  for swapped in (False, True):
    zero_left = zero[:, source_split:] if swapped else zero[:, :source_split]
    zero_right = zero[:, :source_split] if swapped else zero[:, source_split:]
    lower_left = (
      lower[:, source_split:] if swapped else lower[:, :source_split]
    )
    lower_right = (
      lower[:, :source_split] if swapped else lower[:, source_split:]
    )
    left = _half_variants(
      zero_left, lower_left, target_problem.left_basis,
      target_problem.modulus,
    )
    right = _half_variants(
      zero_right, lower_right, target_problem.right_basis,
      target_problem.modulus,
    )
    right_by_zero = {}
    for (zero_residues, lower_residues), mapping in right.items():
      right_by_zero.setdefault(zero_residues, []).append(
        (lower_residues, mapping)
      )
    valid_zero_embeddings = 0
    farkas_embeddings = 0
    example = None
    for (left_zero, left_lower), left_mapping in left.items():
      try:
        required_right = tuple(
          pow(residue, -1, target_problem.modulus)
          for residue in left_zero
        )
      except ValueError:
        continue
      for right_lower, right_mapping in right_by_zero.get(
          required_right, ()
      ):
        semantics = tuple(zip(left_zero, required_right))
        if len(set(semantics)) != len(semantics):
          continue
        valid_zero_embeddings += 1
        contradiction = sum(
          weight
          for weight, left_residue, right_residue in zip(
            lower_weights, left_lower, right_lower
          )
          if left_residue * right_residue % target_problem.modulus != 1
        )
        if contradiction <= 0:
          continue
        farkas_embeddings += 1
        if example is None:
          example = {
            "operand_swap": swapped,
            "left_mapping": left_mapping,
            "right_mapping": right_mapping,
            "zero_semantics": [list(item) for item in semantics],
            "lower_semantics": [
              [int(first), int(second)]
              for first, second in zip(left_lower, right_lower)
            ],
            "contradiction": _fraction(contradiction),
          }
    records.append({
      "operand_swap": swapped,
      "unique_left_residue_actions": len(left),
      "unique_right_residue_actions": len(right),
      "valid_zero_embeddings": valid_zero_embeddings,
      "farkas_embeddings": farkas_embeddings,
      "example": example,
    })
  return {
    "target_modulus": target_problem.modulus,
    "target_left_basis": list(target_problem.left_basis),
    "target_right_basis": list(target_problem.right_basis),
    "target_variable_count": target_problem.n,
    "maps": records,
    "transfers": any(record["farkas_embeddings"] for record in records),
  }


def analyze(
    sources: Sequence[int],
    targets: Sequence[int],
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
):
  started = time.monotonic()
  source_records = []
  source_data = []
  for modulus in sources:
    record, certificate, problem = discover_missing_circuit(
      modulus, cache_path
    )
    source_records.append(record)
    source_data.append((modulus, problem, certificate))
  target_problems = {}
  for modulus in targets:
    _entry, target_problems[modulus] = _problem(modulus, cache_path)
  transfer = []
  for source_modulus, source_problem, certificate in source_data:
    for target_modulus in targets:
      if source_modulus == target_modulus:
        continue
      transfer.append({
        "source_modulus": source_modulus,
        **coordinate_injection_transfer(
          source_problem, certificate, target_problems[target_modulus]
        ),
      })
  return {
    "analysis": "exact missing Farkas circuits and coordinate transfer",
    "sources": source_records,
    "transfer_definition": (
      "operand swap plus coordinate permutations/injections and constant new "
      "coordinates; all degree-at-most-two moments are preserved exactly"
    ),
    "transfers": transfer,
    "scope": (
      "Failure excludes only this coefficient-free embedding class, not all "
      "semantic relabelings or all reusable Farkas templates."
    ),
    "seconds": round(time.monotonic() - started, 3),
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--sources", type=int, nargs="+", default=(37, 41))
  parser.add_argument(
    "--targets", type=int, nargs="+", default=(37, 41, 43, 47, 49, 53)
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = analyze(args.sources, args.targets, cache_path=args.cache)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "sources": list(args.sources),
    "targets": list(args.targets),
    "transfers_found": sum(item["transfers"] for item in result["transfers"]),
    "seconds": result["seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
