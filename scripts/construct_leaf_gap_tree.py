#!/usr/bin/env python3
"""Enumerate an exact one-digit leaf tree from canonical modulus-two roots.

The enumeration is exhaustive only within its explicit finite grammar:

* the four n=2 roots with one or two repeated unit digits on each side;
* one positive digit per operand on every edge, using either the historical
  q-p rule, every compact endpoint extension with total n-1 or n, or every
  complete-interval extension;
* p < q <= 2p+1, bounded depth, and bounded target modulus; and
* coordinate order inherited from the path.

Each projected chart is tested by exact bounded-integer separator models.
When requested, a Q=2 logic-Benders pass searches every semantic transversal
of the fixed radix pair, so Q2 feasibility is not restricted to the inherited
chart.  Every accepted certificate is exhaustively verified by the repository.
"""

from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from sat_qubo.factoring_qubo import get_qubo_unenc_solve, shuffle_coeffs
from scripts.search_alternating_full_modular_qubo import (
  active_face_integer_coefficients,
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  primitive_integer_coefficients,
  search as continuous_chart_search,
  truth_table,
)
from scripts.search_fixed_radix_transversal_benders import (
  run_pair,
  solve_separator_oracle,
)


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def parse_bounds(value: str) -> tuple[int, ...]:
  bounds = tuple(sorted(set(int(part) for part in value.split(",") if part)))
  if not bounds or bounds[0] != 2 or any(bound <= 0 for bound in bounds):
    raise argparse.ArgumentTypeError("bounds must be positive and start at 2")
  return bounds


def parse_path(value: str) -> tuple[int, ...]:
  path = tuple(int(part) for part in value.split(",") if part)
  if not path or any(target <= 2 for target in path):
    raise argparse.ArgumentTypeError("target path must contain moduli above 2")
  return path


def balanced_target_path(modulus: int) -> tuple[int, ...]:
  """Canonical gap-free ceil-halving path from modulus two to ``modulus``.

  A complete parent radix has span ``p-1``.  Appending ``q-p`` preserves
  contiguity iff ``q-p <= p``, equivalently ``q <= 2*p``.  Therefore odd
  targets require the ceiling parent; floor-halving is off by one.
  """
  if modulus < 2:
    raise ValueError("target modulus must be at least two")
  reverse_path = []
  current = int(modulus)
  while current > 2:
    reverse_path.append(current)
    current = 2 if current == 3 else (current + 1) // 2
  return tuple(reversed(reverse_path))


def balanced_gap_basis(modulus: int) -> tuple[int, ...]:
  """Solver-free complete positive radix induced by balanced_target_path."""
  basis = [1]
  previous = 2
  for target in balanced_target_path(modulus):
    basis.append(target - previous)
    previous = target
  return tuple(basis)


def subset_residues(weights, modulus: int) -> set[int]:
  residues = {0}
  for weight in weights:
    residues |= {(value + int(weight)) % modulus for value in tuple(residues)}
  return residues


def append_gap_bases(source: dict, modulus: int):
  """Append q-p and retain the edge iff both target interfaces are complete."""
  source_modulus = int(source["modulus"])
  gap = int(modulus) - source_modulus
  if gap <= 0:
    return None
  targets = []
  for name in ("left_basis", "right_basis"):
    basis = tuple(map(int, source[name]))
    if subset_residues(basis, source_modulus) != set(range(source_modulus)):
      raise ValueError(f"source {name} does not cover its residue interface")
    target = basis + (gap,)
    if subset_residues(target, modulus) != set(range(modulus)):
      return None
    targets.append(target)
  return tuple(targets)


def endpoint_append_options(basis, modulus: int) -> tuple[tuple[int, ...], ...]:
  """All one-digit complete radices with total weight n-1 or n.

  If ``basis`` covers the integer interval ``[0,S]``, appending ``weight``
  preserves interval coverage exactly when ``weight <= S+1``.  Totals n-1
  and n are the two minimally redundant endpoint families relevant to a
  modulus-n interface.
  """
  basis = tuple(map(int, basis))
  if any(weight <= 0 for weight in basis):
    raise ValueError("endpoint append requires positive radix weights")
  span = sum(basis)
  reachable = 1
  for weight in basis:
    reachable |= reachable << weight
  if any(not ((reachable >> value) & 1) for value in range(span + 1)):
    return ()
  options = []
  for target_span in (int(modulus) - 1, int(modulus)):
    addition = target_span - span
    if not (1 <= addition <= span + 1):
      continue
    candidate = basis + (addition,)
    if subset_residues(candidate, modulus) == set(range(modulus)):
      options.append(candidate)
  return tuple(dict.fromkeys(options))


def endpoint_append_basis_pairs(source: dict, modulus: int):
  """Cartesian product of valid compact one-digit left/right extensions."""
  left = endpoint_append_options(source["left_basis"], modulus)
  right = endpoint_append_options(source["right_basis"], modulus)
  return ordered_basis_pairs(left, right)


def shared_radix(left_basis, right_basis) -> bool:
  """Whether interchangeable operands use the same radix up to permutation."""
  return tuple(sorted(map(int, left_basis))) == tuple(
    sorted(map(int, right_basis))
  )


def ordered_basis_pairs(left_options, right_options):
  """Explore shared-radix pairs first without deleting asymmetric freedom."""
  return tuple(sorted(
    itertools.product(left_options, right_options),
    key=lambda pair: (
      not shared_radix(*pair),
      tuple(map(int, pair[0])),
      tuple(map(int, pair[1])),
    ),
  ))


def complete_append_options(basis, modulus: int) -> tuple[tuple[int, ...], ...]:
  """Every nonzero one-digit extension that completely covers modulus n.

  For a complete positive radix of span S, adding weight a keeps all subset
  sums contiguous exactly when a <= S+1.  The enlarged interval covers the
  canonical residues 0,...,n-1 exactly when S+a >= n-1.  A weight congruent
  to zero modulo n is excluded because it adds no interface information.
  """
  basis = tuple(map(int, basis))
  if any(weight <= 0 for weight in basis):
    raise ValueError("complete append requires positive radix weights")
  span = sum(basis)
  reachable = 1
  for weight in basis:
    reachable |= reachable << weight
  if any(not ((reachable >> value) & 1) for value in range(span + 1)):
    return ()
  lower = max(1, int(modulus) - 1 - span)
  upper = span + 1
  return tuple(
    basis + (addition,)
    for addition in range(lower, upper + 1)
    if addition % int(modulus) != 0
    and subset_residues(basis + (addition,), modulus) == set(range(modulus))
  )


def complete_append_basis_pairs(source: dict, modulus: int):
  """Cartesian product of all complete one-digit operand extensions."""
  left = complete_append_options(source["left_basis"], modulus)
  right = complete_append_options(source["right_basis"], modulus)
  return ordered_basis_pairs(left, right)


def root_flat_coefficients(left_width: int, right_width: int) -> tuple[int, ...]:
  """Penalty for odd parity when each n=2 side has width one or two."""
  if left_width not in (1, 2) or right_width not in (1, 2):
    raise ValueError("canonical roots support widths one and two")
  width = left_width + right_width
  linear = [-1] * width
  quadratic = []
  for first in range(width):
    for second in range(first + 1, width):
      same_left = first < left_width and second < left_width
      same_right = first >= left_width and second >= left_width
      quadratic.append(2 if same_left or same_right else 0)
  # Sum of one independent exact-one penalty per side.
  return tuple(linear + quadratic + [2])


def root_certificate(left_width: int, right_width: int) -> dict:
  problem = ExistentialModularMultiplicationProblem(
    2, 1, (1,) * left_width, (1,) * right_width,
  )
  coefficients = flat_to_modular_coefficients(
    root_flat_coefficients(left_width, right_width), problem.n, 0,
  )
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
  )
  if not verified:
    raise AssertionError(message)
  bits, features, _margins, _semantics, groups = truth_table(problem)
  energies = features @ np.asarray(coefficients, dtype=np.int64)
  selected = [int(group[np.argmin(energies[group])]) for group in groups]
  return {
    "format": "cryptoqubo.append-gap-tree-certificate.v1",
    "method": "canonical-modulus-two-root",
    "status": "sat", "modulus": 2, "target": 1,
    "left_basis": [1] * left_width,
    "right_basis": [1] * right_width,
    "auxiliary_bits": 0, "selected_rows": selected,
    "coefficients": list(coefficients), "zero_witnesses": witnesses,
    "max_abs_coefficient": max(map(abs, coefficients)),
  }


@lru_cache(maxsize=1)
def known_basis_rows() -> tuple[dict, ...]:
  """Load exact legacy basis certificates omitted by the newer candidate API."""
  paths = (
    ROOT / "research_results/fixed_modular_qubo/basis_catalog_20260805v2/qubo_basis_catalog.jsonl",
    ROOT / "research_results/fixed_modular_qubo/basis_pair_catalog/qubo_basis_pairs.jsonl",
  )
  rows = {}
  for path in paths:
    if not path.exists():
      continue
    for line in path.read_text(encoding="utf-8").splitlines():
      if not line.strip():
        continue
      row = json.loads(line)
      if row.get("status") != "sat" or row.get("mode", "product") != "product":
        continue
      key = (
        int(row["modulus"]), int(row.get("target", 1)),
        tuple(map(int, row["left_basis"])),
        tuple(map(int, row["right_basis"])),
        tuple(map(int, row["coefficients"])),
      )
      rows[key] = row
  return tuple(rows.values())


def known_basis_certificate(modulus: int, left_basis, right_basis):
  """Return the best exhaustively reverified certificate for this exact pair."""
  matches = [
    row for row in known_basis_rows()
    if int(row["modulus"]) == modulus
    and int(row.get("target", 1)) == 1
    and tuple(map(int, row["left_basis"])) == tuple(left_basis)
    and tuple(map(int, row["right_basis"])) == tuple(right_basis)
  ]
  if not matches:
    return None
  matches.sort(key=lambda row: (
    max(map(abs, row["coefficients"]), default=0),
    sum(value != 0 for value in row["coefficients"]),
    sum(map(abs, row["coefficients"])),
  ))
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
    _coverage_proved=True,
  )
  for row in matches:
    coefficients = flat_to_modular_coefficients(row["coefficients"], problem.n, 0)
    verified, _message, witnesses = (
      verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
    )
    if not verified:
      continue
    bits, features, _margins, _semantics, groups = truth_table(problem)
    energies = features @ np.asarray(coefficients, dtype=np.int64)
    selected = [int(group[np.argmin(energies[group])]) for group in groups]
    return {
      "format": "cryptoqubo.append-gap-tree-certificate.v1",
      "method": "reverified-exact-basis-census-enrichment",
      "status": "sat", "modulus": modulus, "target": 1,
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "auxiliary_bits": 0, "selected_rows": selected,
      "coefficients": list(coefficients), "zero_witnesses": witnesses,
      "max_abs_coefficient": max(map(abs, coefficients)),
    }
  return None


def node_identity(certificate: dict, parent: str | None = None) -> str:
  payload = json.dumps({
    "modulus": certificate["modulus"],
    "left_basis": certificate["left_basis"],
    "right_basis": certificate["right_basis"],
    "selected_rows": certificate.get("selected_rows", []),
    "parent": parent,
  }, sort_keys=True, separators=(",", ":"))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:20]


def _permute_zero_auxiliary_coefficients(coefficients, permutation):
  """Rename variables, where new coordinate i is old coordinate perm[i]."""
  coefficients = tuple(map(int, coefficients))
  permutation = tuple(map(int, permutation))
  width = len(permutation)
  if sorted(permutation) != list(range(width)):
    raise ValueError("coordinate map is not a permutation")
  if len(coefficients) != width * (width + 1) // 2 + 1:
    raise ValueError("canonical tree currently requires zero auxiliaries")
  linear = coefficients[:width]
  pairs = {}
  cursor = width
  for first in range(width):
    for second in range(first + 1, width):
      pairs[first, second] = coefficients[cursor]
      cursor += 1
  result = [linear[old] for old in permutation]
  result.extend(
    pairs[tuple(sorted((permutation[first], permutation[second])))]
    for first in range(width)
    for second in range(first + 1, width)
  )
  result.append(coefficients[-1])
  return tuple(result)


def canonicalize_certificate_coordinates(certificate: dict) -> dict:
  """Canonicalize within-side coordinate permutations exactly."""
  if int(certificate.get("auxiliary_bits", 0)) != 0:
    raise ValueError("master feasibility tree accepts only zero-auxiliary nodes")
  left = tuple(map(int, certificate["left_basis"]))
  right = tuple(map(int, certificate["right_basis"]))
  left_order = tuple(sorted(range(len(left)), key=lambda i: (left[i], i)))
  right_order = tuple(sorted(range(len(right)), key=lambda i: (right[i], i)))
  permutation = left_order + tuple(len(left) + i for i in right_order)
  normalized = dict(certificate)
  normalized["left_basis"] = [left[i] for i in left_order]
  normalized["right_basis"] = [right[i] for i in right_order]
  normalized["coefficients"] = list(_permute_zero_auxiliary_coefficients(
    certificate["coefficients"], permutation,
  ))
  problem = ExistentialModularMultiplicationProblem(
    int(certificate["modulus"]), int(certificate.get("target", 1)),
    tuple(normalized["left_basis"]), tuple(normalized["right_basis"]),
    _coverage_proved=True,
  )
  coefficients = tuple(normalized["coefficients"])
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
  )
  if not verified:
    raise AssertionError(message)
  _bits, features, _margins, _semantics, groups = truth_table(problem)
  energies = features @ np.asarray(coefficients, dtype=np.int64)
  normalized["selected_rows"] = [
    int(group[np.argmin(energies[group])]) for group in groups
  ]
  normalized["zero_witnesses"] = witnesses
  normalized["max_abs_coefficient"] = max(map(abs, coefficients), default=0)
  normalized["coordinate_canonical"] = True
  return normalized


def exact_projected_chart(
  source: dict, modulus: int, left_basis, right_basis, *, bounds,
  timeout: float, threads: int, seed: int,
):
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
    _coverage_proved=True,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  selected = certificate_initial_codebook(problem, bits, groups, source)
  valid_rows = np.flatnonzero(margins == 0)
  attempts = []
  for offset, bound in enumerate(bounds):
    result = solve_separator_oracle(
      features, valid_rows, groups, selected,
      coefficient_bound=bound, timeout=timeout, threads=threads,
      seed=seed + offset,
    )
    attempts.append({
      "bound": bound, "status": result["status"],
      "seconds": result["elapsed_seconds"],
      "nodes": result.get("node_count"),
    })
    if result["status"] != "sat":
      continue
    coefficients = flat_to_modular_coefficients(
      result["coefficients"], problem.n, 0,
    )
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
    )
    if not verified:
      raise AssertionError(message)
    return {
      "format": "cryptoqubo.append-gap-tree-certificate.v1",
      "method": "projected-chart-bounded-integer-separator",
      "status": "sat", "modulus": modulus, "target": 1,
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "auxiliary_bits": 0, "selected_rows": list(map(int, selected)),
      "coefficients": list(coefficients), "zero_witnesses": witnesses,
      "max_abs_coefficient": max(map(abs, coefficients)),
      "bound_attempts": attempts,
    }, attempts
  return None, attempts


def continuous_projected_chart(
  source: dict, modulus: int, left_basis, right_basis, *, timeout: float,
  threads: int, seed: int, iterations: int = 1,
):
  """Test/repair an inherited chart by LP and exactify a SAT separator.

  Unbounded feasibility does not require integer optimization: every rational
  feasible separator can be cleared to integer coefficients.  This is the
  discovery backend for the master tree; bounded coefficient optimization is
  deliberately deferred to a separate catalog-polish phase.
  """
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
  )
  started = time.monotonic()
  coefficients, selected, history, status = continuous_chart_search(
    problem,
    timeout=timeout,
    iterations=iterations,
    initial_rows=1 << problem.n,
    separation_batch=1 << problem.n,
    seed=seed,
    threads=threads,
    source_modulus=None,
    source_target=1,
    top_k=2,
    perturb_groups=2,
    trade_repairs=0,
    initial_certificate=source,
    auxiliary_bits=0,
  )
  report = {
    "status": status,
    "elapsed_seconds": time.monotonic() - started,
    "iterations": len(history),
    "history_tail": history[-1] if history else None,
  }
  if coefficients is None or status != "sat":
    tail = history[-1] if history else {}
    if (
      iterations == 1
      and "worst_global_violation" in tail
      and float(tail["worst_global_violation"]) > 1e-7
    ):
      report["status"] = "fixed_chart_lp_infeasible"
    return None, report
  bits, features, margins, _semantics, _groups = truth_table(problem)
  for flat in (
    active_face_integer_coefficients(
      coefficients, features, margins, selected,
    ),
    primitive_integer_coefficients(coefficients),
  ):
    if flat is None:
      continue
    exact = flat_to_modular_coefficients(flat, problem.n, 0)
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(problem, exact, 0)
    )
    if not verified:
      report["verification_message"] = message
      continue
    return {
      "format": "cryptoqubo.append-gap-tree-certificate.v1",
      "method": "projected-chart-continuous-lp-exactified",
      "status": "sat", "modulus": modulus, "target": 1,
      "left_basis": list(left_basis), "right_basis": list(right_basis),
      "auxiliary_bits": 0, "selected_rows": list(map(int, selected)),
      "coefficients": list(exact), "zero_witnesses": witnesses,
      "max_abs_coefficient": max(map(abs, exact)),
      "continuous_report": report,
    }, report
  report["status"] = "rational_reconstruction_failure"
  return None, report


def one_shot_grouped_certificate(
  modulus: int, left_basis, right_basis, *, coefficient_bound: int,
  timeout: float, threads: int,
):
  """Choose the semantic transversal and separator in one legacy ILP.

  This is the fast feasibility fallback for a radix whose inherited chart
  does not transfer. It deliberately does not optimize coefficients: a SAT
  leaf is admitted first and the catalog polishers handle max-Q/nnz/L1 later.
  """
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
    _coverage_proved=True,
  )
  groups = problem.semantic_groups()
  group_ids = {
    semantic: index for index, semantic in enumerate(sorted(groups))
  }
  mintermgroups = {
    tuple(row): group_ids[semantic]
    for semantic, rows in groups.items()
    for row in rows
  }

  def relation(*row):
    left_width = len(problem.left_basis)
    left = sum(
      bit * weight
      for bit, weight in zip(row[:left_width], problem.left_basis)
    ) % problem.modulus
    right = sum(
      bit * weight
      for bit, weight in zip(row[left_width:], problem.right_basis)
    ) % problem.modulus
    return None if left * right % problem.modulus == 1 else False

  started = time.monotonic()
  result, status = get_qubo_unenc_solve(
    relation, problem.n, 0, nomin=True, mtermgroups=mintermgroups,
    coefficient_bound=coefficient_bound, timeout=timeout,
    threads=threads, return_status=True, msg=False,
  )
  report = {
    "status": status,
    "elapsed_seconds": time.monotonic() - started,
    "coefficient_bound": coefficient_bound,
  }
  if result is None:
    return None, report
  coefficients = tuple(shuffle_coeffs(result[0], problem.n, 0))
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
  )
  if not verified:
    raise AssertionError(message)
  bits, features, _margins, _semantics, semantic_groups = truth_table(problem)
  energies = features @ np.asarray(coefficients, dtype=np.int64)
  selected = [
    int(group[np.argmin(energies[group])]) for group in semantic_groups
  ]
  return {
    "format": "cryptoqubo.append-gap-tree-certificate.v1",
    "method": "legacy-grouped-one-shot-feasibility",
    "status": "sat", "modulus": modulus, "target": 1,
    "left_basis": list(left_basis), "right_basis": list(right_basis),
    "auxiliary_bits": 0, "selected_rows": selected,
    "coefficients": list(coefficients), "zero_witnesses": witnesses,
    "max_abs_coefficient": max(map(abs, coefficients)),
    "one_shot_report": report,
  }, report


def benders_bound(
  modulus: int, left_basis, right_basis, *, output_dir: Path,
  coefficient_bound: int, iterations: int, timeout: float,
  threads: int, seed: int,
):
  report = run_pair(
    modulus, left_basis, right_basis, coefficient_bound=coefficient_bound,
    iterations=iterations, master_seconds=timeout, oracle_seconds=timeout,
    threads=threads, seed=seed, output_dir=output_dir,
  )
  certificate_path = output_dir / "certificate.json"
  if report["status"] != "sat" or not certificate_path.exists():
    return None, report
  raw = json.loads(certificate_path.read_text(encoding="utf-8"))
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(left_basis), tuple(right_basis),
  )
  coefficients = flat_to_modular_coefficients(raw["coefficients"], problem.n, 0)
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, coefficients, 0)
  )
  if not verified:
    raise AssertionError(message)
  return {
    "format": "cryptoqubo.append-gap-tree-certificate.v1",
    "method": (
      "all-transversal-benders-maxq2" if coefficient_bound == 2
      else "all-transversal-benders-feasibility-fallback"
    ),
    "status": "sat", "modulus": modulus, "target": 1,
    "left_basis": list(left_basis), "right_basis": list(right_basis),
    "auxiliary_bits": 0,
    "selected_rows": raw["selected_rows"],
    "coefficients": list(coefficients), "zero_witnesses": witnesses,
    "max_abs_coefficient": max(map(abs, coefficients)),
  }, report


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-modulus", type=int, default=23)
  parser.add_argument("--maximum-depth", type=int, default=3)
  parser.add_argument(
    "--target-path", type=parse_path,
    help="follow only these successive target moduli (for example 5,11,23)",
  )
  parser.add_argument(
    "--balanced-target", type=int,
    help="construct the canonical floor-halving target path automatically",
  )
  parser.add_argument(
    "--append-policy", choices=("gap", "endpoints", "complete"), default="gap",
    help=(
      "gap preserves the historical q-p family; endpoints enumerates every "
      "one-digit extension whose total is n-1 or n independently per side; "
      "complete enumerates the full valid complete-interval range"
    ),
  )
  parser.add_argument(
    "--beam-per-modulus", type=int, default=0,
    help="retain only this many best child charts/modulus for the next layer; 0 keeps all",
  )
  parser.add_argument(
    "--canonical-state", action="store_true",
    help=(
      "canonicalize within-side coordinate permutations and identify nodes "
      "by modulus/radix/chart rather than by ancestry"
    ),
  )
  parser.add_argument("--root-left-width", type=int, choices=(1, 2))
  parser.add_argument("--root-right-width", type=int, choices=(1, 2))
  parser.add_argument(
    "--bounds", type=parse_bounds,
    default=(2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096),
  )
  parser.add_argument("--separator-seconds", type=float, default=5.0)
  parser.add_argument(
    "--continuous-first", action="store_true",
    help="test inherited charts by continuous LP before integer separators",
  )
  parser.add_argument(
    "--continuous-iterations", type=int, default=1,
    help="LP-guided representative updates per one-digit edge",
  )
  parser.add_argument(
    "--feasibility-only", action="store_true",
    help="skip bounded-integer coefficient polishing during tree discovery",
  )
  parser.add_argument(
    "--one-shot-fallback", action="store_true",
    help="choose a fresh transversal with the grouped legacy feasibility ILP",
  )
  parser.add_argument(
    "--one-shot-bound", type=int, default=4096,
    help="coefficient box for the non-optimizing one-shot feasibility fallback",
  )
  parser.add_argument("--benders-q2", action="store_true")
  parser.add_argument(
    "--benders-iterations", type=int, default=20,
    help="bounded Q2 cuts per edge; exhaustion/time limit remains explicit",
  )
  parser.add_argument(
    "--feasibility-benders-iterations", type=int, default=200,
    help="larger all-transversal fallback used only when no chart is feasible",
  )
  parser.add_argument(
    "--skip-feasibility-benders", action="store_true",
    help="record unresolved edges instead of running the expensive final Benders pass",
  )
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260814)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  if args.maximum_modulus < 2 or args.maximum_depth < 0:
    parser.error("maximum modulus/depth is invalid")
  if args.target_path and args.balanced_target is not None:
    parser.error("--target-path and --balanced-target are mutually exclusive")
  if args.balanced_target is not None:
    if args.balanced_target < 2:
      parser.error("--balanced-target must be at least two")
    args.target_path = balanced_target_path(args.balanced_target)
  if args.target_path:
    args.maximum_depth = len(args.target_path)
    args.maximum_modulus = max(args.maximum_modulus, max(args.target_path))

  root_pairs = (
    ((args.root_left_width, args.root_right_width),)
    if args.root_left_width and args.root_right_width else
    tuple(itertools.product((1, 2), repeat=2))
  )
  args.output_dir.mkdir(parents=True, exist_ok=True)
  nodes = {}
  frontier = []
  for left_width, right_width in root_pairs:
    certificate = root_certificate(left_width, right_width)
    if args.canonical_state:
      certificate = canonicalize_certificate_coordinates(certificate)
    identity = node_identity(certificate)
    path = args.output_dir / "certificates" / f"{identity}.json"
    atomic_json(path, certificate)
    node = {
      "id": identity, "parent": None, "depth": 0,
      "certificate": str(path), **certificate,
    }
    nodes[identity] = node
    frontier.append(node)

  edges = []
  started = time.monotonic()
  for depth in range(args.maximum_depth):
    following = []
    seen_children = set()
    for parent_index, parent in enumerate(frontier):
      source = json.loads(Path(parent["certificate"]).read_text(encoding="utf-8"))
      upper = min(args.maximum_modulus, 2 * int(source["modulus"]) + 1)
      targets = (
        (args.target_path[depth],) if args.target_path
        else range(int(source["modulus"]) + 1, upper + 1)
      )
      for modulus in targets:
        if not (int(source["modulus"]) < modulus <= upper):
          edge = {
            "parent": parent["id"], "source_modulus": source["modulus"],
            "target_modulus": modulus, "depth": depth + 1,
            "status": "outside_doubling_band",
          }
          edges.append(edge)
          continue
        if args.append_policy == "gap":
          gap_pair = append_gap_bases(source, modulus)
          basis_pairs = () if gap_pair is None else (gap_pair,)
        elif args.append_policy == "endpoints":
          basis_pairs = endpoint_append_basis_pairs(source, modulus)
        else:
          basis_pairs = complete_append_basis_pairs(source, modulus)
        if not basis_pairs:
          edges.append({
            "parent": parent["id"],
            "source_modulus": source["modulus"],
            "target_modulus": modulus, "depth": depth + 1,
            "append_policy": args.append_policy,
            "status": "radix_coverage_reject",
          })
          continue
        for basis_index, (left_basis, right_basis) in enumerate(basis_pairs):
          edge = {
            "parent": parent["id"], "source_modulus": source["modulus"],
            "target_modulus": modulus, "depth": depth + 1,
            "append_policy": args.append_policy,
            "basis_option": basis_index,
            "left_addition": int(left_basis[-1]),
            "right_addition": int(right_basis[-1]),
            "left_basis": list(left_basis), "right_basis": list(right_basis),
          }
          seed = args.seed + len(edges) * 1009 + parent_index
          certificate = None
          continuous_report = None
          if args.continuous_first:
            certificate, continuous_report = continuous_projected_chart(
              source, modulus, left_basis, right_basis,
              timeout=args.separator_seconds, threads=args.threads,
              seed=seed, iterations=args.continuous_iterations,
            )
          edge["continuous_projected_status"] = (
            continuous_report.get("status")
            if continuous_report else "not_requested"
          )
          attempts = []
          if certificate is None and not args.feasibility_only:
            certificate, attempts = exact_projected_chart(
              source, modulus, left_basis, right_basis, bounds=args.bounds,
              timeout=args.separator_seconds, threads=args.threads, seed=seed,
            )
          edge["projected_attempts"] = attempts
          known = known_basis_certificate(modulus, left_basis, right_basis)
          if known is not None and (
            certificate is None
            or known["max_abs_coefficient"] < certificate["max_abs_coefficient"]
          ):
            certificate = known
            edge["known_basis_enrichment"] = True
          else:
            edge["known_basis_enrichment"] = False
          one_shot_report = None
          if certificate is None and args.one_shot_fallback:
            certificate, one_shot_report = one_shot_grouped_certificate(
              modulus, left_basis, right_basis,
              coefficient_bound=args.one_shot_bound,
              timeout=args.separator_seconds, threads=args.threads,
            )
          edge["one_shot_status"] = (
            one_shot_report.get("status")
            if one_shot_report else "not_needed"
          )
          q2_report = None
          suffix = f"{parent['id']}_to_{modulus}_o{basis_index}"
          if args.benders_q2 and (
            certificate is None or certificate["max_abs_coefficient"] > 2
          ):
            benders_dir = args.output_dir / "benders_q2" / suffix
            q2_certificate, q2_report = benders_bound(
              modulus, left_basis, right_basis, output_dir=benders_dir,
              coefficient_bound=2,
              iterations=args.benders_iterations,
              timeout=args.separator_seconds, threads=args.threads,
              seed=seed + 97,
            )
            if q2_certificate is not None:
              certificate = q2_certificate
          edge["q2_benders_status"] = (
            q2_report.get("status") if q2_report else "not_needed"
          )
          feasibility_report = None
          if certificate is None and not args.skip_feasibility_benders:
            fallback_dir = args.output_dir / "benders_feasibility" / suffix
            certificate, feasibility_report = benders_bound(
              modulus, left_basis, right_basis, output_dir=fallback_dir,
              coefficient_bound=max(args.bounds),
              iterations=args.feasibility_benders_iterations,
              timeout=args.separator_seconds, threads=args.threads,
              seed=seed + 193,
            )
          edge["feasibility_benders_status"] = (
            feasibility_report.get("status")
            if feasibility_report else "not_needed"
          )
          if certificate is None:
            edge["status"] = "no_certificate_within_bounds"
            edges.append(edge)
            continue
          if args.canonical_state:
            certificate = canonicalize_certificate_coordinates(certificate)
          identity = node_identity(
            certificate, None if args.canonical_state else parent["id"],
          )
          edge.update(
            status="sat", child=identity,
            max_abs_coefficient=certificate["max_abs_coefficient"],
            total_variables=(len(left_basis) + len(right_basis)),
          )
          edges.append(edge)
          # The path is part of the state: equal radices with different parent
          # charts remain distinct unless their full child identity coincides.
          if identity in nodes or identity in seen_children:
            continue
          seen_children.add(identity)
          path = args.output_dir / "certificates" / f"{identity}.json"
          atomic_json(path, certificate)
          child = {
            "id": identity, "parent": parent["id"], "depth": depth + 1,
            "certificate": str(path), **certificate,
          }
          nodes[identity] = child
          following.append(child)
      atomic_json(args.output_dir / "tree.partial.json", {
        "status": "running", "nodes": list(nodes.values()), "edges": edges,
      })
    if args.beam_per_modulus:
      grouped = {}
      for child in following:
        grouped.setdefault(int(child["modulus"]), []).append(child)
      frontier = []
      for modulus in sorted(grouped):
        frontier.extend(sorted(
          grouped[modulus], key=lambda child: (
            len(child["left_basis"]) + len(child["right_basis"]),
            int(child["max_abs_coefficient"]),
            not shared_radix(child["left_basis"], child["right_basis"]),
            child["id"],
          ),
        )[:args.beam_per_modulus])
    else:
      frontier = following
    if not frontier:
      break

  status_counts = Counter(edge["status"] for edge in edges)
  modulus_rows = []
  for modulus in range(2, args.maximum_modulus + 1):
    candidates = [node for node in nodes.values() if node["modulus"] == modulus]
    if not candidates:
      modulus_rows.append({"modulus": modulus, "status": "missing"})
      continue
    best = min(candidates, key=lambda node: (
      len(node["left_basis"]) + len(node["right_basis"]),
      node["max_abs_coefficient"],
      not shared_radix(node["left_basis"], node["right_basis"]),
      node["id"],
    ))
    modulus_rows.append({
      "modulus": modulus, "status": "sat", "node": best["id"],
      "depth": best["depth"],
      "variables": len(best["left_basis"]) + len(best["right_basis"]),
      "max_abs_coefficient": best["max_abs_coefficient"],
      "left_basis": best["left_basis"], "right_basis": best["right_basis"],
      "q2": best["max_abs_coefficient"] <= 2,
      "candidate_count": len(candidates),
    })
  payload = {
    "format": "cryptoqubo.append-gap-leaf-tree.v1", "status": "complete",
    "scope": {
      "maximum_modulus": args.maximum_modulus,
      "maximum_depth": args.maximum_depth,
      "beam_per_modulus": args.beam_per_modulus,
      "append_policy": args.append_policy,
      "target_path": list(args.target_path) if args.target_path else None,
      "root_pairs": list(map(list, root_pairs)),
      "bounds": list(args.bounds), "benders_q2": args.benders_q2,
      "continuous_first": args.continuous_first,
      "continuous_iterations": args.continuous_iterations,
      "feasibility_only": args.feasibility_only,
      "skip_feasibility_benders": args.skip_feasibility_benders,
      "canonical_state": args.canonical_state,
      "grammar": {
        "gap": "one q-p coordinate appended to each operand per edge",
        "endpoints": (
          "one compact endpoint-covering coordinate independently per operand"
        ),
        "complete": (
          "every nonzero one-coordinate complete-interval extension "
          "independently per operand"
        ),
      }[args.append_policy],
    },
    "node_count": len(nodes), "edge_count": len(edges),
    "edge_status_counts": dict(sorted(status_counts.items())),
    "moduli": modulus_rows, "nodes": list(nodes.values()), "edges": edges,
    "elapsed_seconds": time.monotonic() - started,
  }
  atomic_json(args.output_dir / "tree.json", payload)
  lines = [
    f"# {args.append_policy} leaf tree", "# n status depth vars maxQ q2 candidates L R",
  ]
  for row in modulus_rows:
    if row["status"] != "sat":
      lines.append(f"n={row['modulus']} missing")
    else:
      lines.append(
        f"n={row['modulus']} sat depth={row['depth']} vars={row['variables']} "
        f"maxQ={row['max_abs_coefficient']} q2={str(row['q2']).lower()} "
        f"candidates={row['candidate_count']} "
        f"L={tuple(row['left_basis'])} R={tuple(row['right_basis'])}"
      )
  (args.output_dir / "tree.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": "complete", "nodes": len(nodes), "edges": len(edges),
    "edge_status_counts": payload["edge_status_counts"],
    "covered_moduli": sum(row["status"] == "sat" for row in modulus_rows),
    "q2_moduli": [row["modulus"] for row in modulus_rows if row.get("q2")],
    "seconds": payload["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
