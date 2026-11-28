#!/usr/bin/env python3
"""Rank and exactly search radix pairs for variable-output modular squares.

The input radix must represent every residue modulo ``n``; the output radix
only needs to represent the quadratic residues.  Candidate pairs are ranked
by the sizes of their existential raw-code domains, quotiented by the exact
symmetry

    input -> u * input, output -> u**2 * output

for units ``u`` modulo ``n``.  Each retained pair is then decided with the
coefficient-bound-free normalized Gurobi formulation.
"""

from __future__ import annotations

import argparse
import heapq
import itertools
import json
import math
from pathlib import Path
import random
import sys
import time
from typing import Iterable, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases
from sat_qubo.modular_qubo import (
  ExistentialModularSquareProblem,
  synthesize_existential_modular_multiplication_qubo_scipy,
  synthesize_grouped_integer_existential_qubo,
  synthesize_normalized_existential_modular_multiplication_qubo,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import _integerize


def parse_basis(value: str) -> tuple[int, ...]:
  try:
    basis = tuple(int(part) for part in value.split(","))
  except ValueError as error:
    raise argparse.ArgumentTypeError("basis weights must be integers") from error
  if not basis or any(weight <= 0 for weight in basis):
    raise argparse.ArgumentTypeError("basis weights must be positive")
  return basis


def residue_counts(modulus: int, basis: Sequence[int]) -> tuple[int, ...]:
  """Count raw subset-sum representatives of each modular residue."""
  counts = [0] * modulus
  for bits in itertools.product((0, 1), repeat=len(basis)):
    residue = sum(bit * weight for bit, weight in zip(bits, basis)) % modulus
    counts[residue] += 1
  return tuple(counts)


def square_domain_score(
    modulus: int,
    input_counts: Sequence[int],
    output_counts: Sequence[int],
) -> tuple[int, int, int]:
  """Rank pairs by their weakest, total, then largest semantic domain."""
  domains = tuple(
    input_counts[value] * output_counts[value * value % modulus]
    for value in range(modulus)
  )
  return min(domains), sum(domains), -max(domains)


def canonical_square_radix_pair(
    modulus: int,
    input_basis: Sequence[int],
    output_basis: Sequence[int],
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  """Canonicalize the exact unit-scaling symmetry of modular squaring."""
  return min(
    (
      tuple(sorted(unit * weight % modulus for weight in input_basis)),
      tuple(sorted(unit * unit * weight % modulus for weight in output_basis)),
    )
    for unit in range(1, modulus)
    if math.gcd(unit, modulus) == 1
  )


def ranked_bases(
    modulus: int,
    width: int,
    cover: set[int],
    limit: int,
    enumeration_limit: int | None,
    preferred_total: int | None = None,
) -> tuple[list[tuple[tuple[int, ...], tuple[int, ...],
                          tuple[int, ...]]], int, bool]:
  """Keep only the strongest bases while streaming the exact enumerator."""
  heap = []
  enumerated = 0
  truncated = False
  for basis in find_valid_bases(
      modulus, width, cover=cover, nowrap=False
  ):
    if enumeration_limit is not None and enumerated >= enumeration_limit:
      truncated = True
      break
    enumerated += 1
    basis = tuple(int(weight) for weight in basis)
    # ``find_valid_bases`` normalizes modular weights.  A zero-weight bit is
    # pure redundancy and cannot improve a variable-minimal result.
    if any(weight == 0 for weight in basis):
      continue
    counts = residue_counts(modulus, basis)
    covered_counts = tuple(counts[value] for value in sorted(cover))
    representation_score = (
      min(covered_counts),
      sum(covered_counts),
      -max(covered_counts),
    )
    score = (
      (
        int(sum(basis) == preferred_total),
        -abs(sum(basis) - preferred_total),
        -len(set(basis)),
        *representation_score,
      )
      if preferred_total is not None else representation_score
    )
    item = (score, basis, counts)
    if limit == 0:
      heap.append(item)
    elif len(heap) < limit:
      heapq.heappush(heap, item)
    elif item > heap[0]:
      heapq.heapreplace(heap, item)
  return sorted(heap, reverse=True), enumerated, truncated


def ranked_pairs(
    modulus: int,
    inputs: Iterable[
      tuple[tuple[int, int, int], tuple[int, ...], tuple[int, ...]]
    ],
    outputs: Iterable[
      tuple[tuple[int, int, int], tuple[int, ...], tuple[int, ...]]
    ],
) -> list[tuple[tuple[int, int, int], tuple[int, ...], tuple[int, ...]]]:
  """Rank unique square radix pairs after exact unit-symmetry reduction."""
  result = {}
  for (_input_score, input_basis, input_counts), (
      _output_score, output_basis, output_counts
  ) in itertools.product(inputs, outputs):
    canonical = canonical_square_radix_pair(
      modulus, input_basis, output_basis
    )
    score = square_domain_score(modulus, input_counts, output_counts)
    current = result.get(canonical)
    candidate = (score, input_basis, output_basis)
    if current is None or candidate > current:
      result[canonical] = candidate
  return sorted(result.values(), reverse=True)


def write_payload(path: Path | None, payload: dict) -> None:
  if path is None:
    return
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def fixed_codebooks(
    problem: ExistentialModularSquareProblem,
    trials: int,
) -> Iterable[tuple[str, dict[tuple[int, int], tuple[int, ...]]]]:
  """Yield cheap deterministic witness selections for LP pre-solving."""
  groups = problem.semantic_groups()
  policies = (
    "minimum_hamming",
    "maximum_hamming",
    "lexicographic",
    "reverse_lexicographic",
  )
  for policy in policies[:trials]:
    yield policy, dict(problem.canonical_codebook(policy))
  for trial in range(max(0, trials - len(policies))):
    generator = random.Random(
      (problem.modulus << 24)
      ^ (sum(problem.input_basis) << 12)
      ^ sum(problem.output_basis)
      ^ trial
    )
    weights = tuple(
      generator.randrange(-1000000, 1000001)
      for _ in range(problem.n)
    )
    codebook = {
      semantic: min(
        rows,
        key=lambda bits: (
          sum(weight * bit for weight, bit in zip(weights, bits)),
          bits,
        ),
      )
      for semantic, rows in groups.items()
    }
    yield f"linear-order-{trial}", codebook


def alternating_square_codebook(
    problem: ExistentialModularSquareProblem,
    *,
    restarts: int,
    steps: int,
    timeout: float,
    seed: int = 0,
) -> tuple[dict[tuple[int, int], tuple[int, ...]] | None, dict]:
  """Choose square witnesses by alternating continuous normalized LPs."""
  import numpy as np
  from scipy.optimize import linprog
  from scipy.sparse import bmat, csr_array, vstack

  started = time.monotonic()
  originals = tuple(itertools.product((0, 1), repeat=problem.n))
  bits = np.asarray(originals, dtype=np.int8)
  spins = 2 * bits - 1
  columns = [spins[:, index] for index in range(problem.n)]
  columns.extend(
    spins[:, first] * spins[:, second]
    for first in range(problem.n)
    for second in range(first + 1, problem.n)
  )
  features = np.column_stack(columns).astype(float)
  invalid = np.asarray(
    [not problem.is_valid(original) for original in originals], dtype=float
  )
  groups = problem.semantic_groups()
  row_for_original = {
    original: row for row, original in enumerate(originals)
  }
  semantics = tuple(sorted(groups))
  domains = tuple(
    tuple(row_for_original[original] for original in groups[semantic])
    for semantic in semantics
  )
  feature_count = features.shape[1]
  global_constraints = bmat([[
    csr_array(-features),
    csr_array(invalid.reshape(-1, 1)),
    csr_array((len(originals), 1)),
  ]], format="csr")
  global_rhs = np.ones(len(originals))
  objective = np.zeros(feature_count + 2)
  objective[-2] = -0.02
  objective[-1] = 1.0
  bounds = (
    [(-1.0, 1.0)] * feature_count
    + [(0.0, 2.0), (0.0, feature_count + 1.0)]
  )
  generator = random.Random(seed)
  best = None
  for restart in range(restarts):
    selected = [generator.choice(domain) for domain in domains]
    for step in range(steps):
      if time.monotonic() - started >= timeout:
        return None, {
          "status": "timeout",
          "best_score": best,
          "restarts_completed": restart,
        }
      selected_features = csr_array(features[np.asarray(selected)])
      selected_constraints = bmat([[
        selected_features,
        csr_array((len(selected), 1)),
        csr_array(-np.ones((len(selected), 1))),
      ]], format="csr")
      matrix = vstack((global_constraints, selected_constraints), format="csr")
      rhs = np.concatenate((global_rhs, -np.ones(len(selected))))
      result = linprog(
        objective,
        A_ub=matrix,
        b_ub=rhs,
        bounds=bounds,
        method="highs",
        options={
          "time_limit": max(0.01, timeout - (time.monotonic() - started))
        },
      )
      if result.x is None:
        break
      couplings = result.x[:feature_count]
      margin = float(result.x[-2])
      updated = []
      minimum_energies = []
      for domain in domains:
        energies = 1.0 + features[np.asarray(domain)] @ couplings
        choice = int(np.argmin(energies))
        updated.append(domain[choice])
        minimum_energies.append(float(energies[choice]))
      score = (
        max(minimum_energies),
        -margin,
        sum(minimum_energies),
      )
      if best is None or score < best:
        best = score
      if score[0] <= 1e-8 and margin > 1e-8:
        return {
          semantic: originals[row]
          for semantic, row in zip(semantics, updated)
        }, {
          "status": "sat",
          "score": score,
          "restart": restart,
          "step": step,
        }
      if updated == selected:
        duals = np.asarray(
          result.ineqlin.marginals[-len(selected):], dtype=float
        )
        supported = sorted(
          range(len(domains)),
          key=lambda group: abs(duals[group]),
          reverse=True,
        )
        supported = [
          group for group in supported if abs(duals[group]) > 1e-8
        ] or list(range(len(domains)))
        for group in supported[:min(3, max(1, len(supported) // 8))]:
          alternatives = [
            row for row in domains[group] if row != selected[group]
          ]
          if alternatives:
            updated[group] = generator.choice(alternatives)
      selected = updated
  return None, {
    "status": "not-found",
    "best_score": best,
    "restarts_completed": restarts,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--input-width", type=int)
  parser.add_argument("--output-width", type=int)
  parser.add_argument("--input-basis", type=parse_basis)
  parser.add_argument("--output-basis", type=parse_basis)
  parser.add_argument("--rank-limit", type=int, default=64)
  parser.add_argument(
    "--enumeration-limit",
    type=int,
    default=20000,
    help="maximum bases enumerated per side; 0 means exhaustive",
  )
  parser.add_argument("--max-pairs", type=int, default=256)
  parser.add_argument("--minimum-auxiliary-bits", type=int, default=0)
  parser.add_argument("--maximum-auxiliary-bits", type=int, default=0)
  parser.add_argument("--timeout-per-instance", type=float, default=20)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--recovery-timeout",
    type=float,
    default=60.0,
    help="seconds for each fixed-codebook coefficient recovery attempt",
  )
  parser.add_argument(
    "--fixed-codebook-trials",
    type=int,
    default=16,
    help="fast deterministic LP witness selections tried before the MILP",
  )
  parser.add_argument(
    "--alternating-seconds",
    type=float,
    default=5.0,
    help="continuous alternating-codebook search time before fixed LP/MILP",
  )
  parser.add_argument("--alternating-restarts", type=int, default=30)
  parser.add_argument("--alternating-steps", type=int, default=30)
  parser.add_argument("--grouped-integer-seconds", type=float, default=20.0)
  parser.add_argument("--grouped-coefficient-bound", type=int, default=1024)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=2.0)
  parser.add_argument("--max-output-exceptions", type=int)
  parser.add_argument("--max-input-carry-cost", type=int)
  parser.add_argument("--stop-after-feasible", action="store_true")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if args.modulus < 2:
    parser.error("modulus must be at least two")
  minimum_width = (args.modulus - 1).bit_length()
  input_width = (
    len(args.input_basis)
    if args.input_basis is not None
    else args.input_width or minimum_width
  )
  output_width = (
    len(args.output_basis)
    if args.output_basis is not None
    else args.output_width or minimum_width
  )
  if args.rank_limit < 0 or args.max_pairs < 1:
    parser.error("rank limit must be nonnegative and max pairs positive")
  if (
      args.minimum_auxiliary_bits < 0
      or args.maximum_auxiliary_bits < args.minimum_auxiliary_bits
  ):
    parser.error("auxiliary bit range is invalid")
  if args.fixed_codebook_trials < 0:
    parser.error("fixed codebook trials cannot be negative")
  if args.alternating_seconds < 0:
    parser.error("alternating seconds cannot be negative")
  if args.grouped_integer_seconds < 0:
    parser.error("grouped integer seconds cannot be negative")
  enumeration_limit = args.enumeration_limit or None

  if args.input_basis is None:
    inputs, input_count, input_truncated = ranked_bases(
      args.modulus,
      input_width,
      set(range(args.modulus)),
      args.rank_limit,
      enumeration_limit,
      preferred_total=args.modulus - 1,
    )
  else:
    input_counts = residue_counts(args.modulus, args.input_basis)
    inputs = [((min(input_counts), sum(input_counts), -max(input_counts)),
               args.input_basis, input_counts)]
    input_count, input_truncated = 1, False
  quadratic_residues = {
    value * value % args.modulus for value in range(args.modulus)
  }
  if args.output_basis is None:
    outputs, output_count, output_truncated = ranked_bases(
      args.modulus,
      output_width,
      quadratic_residues,
      args.rank_limit,
      enumeration_limit,
    )
  else:
    output_counts = residue_counts(args.modulus, args.output_basis)
    outputs = [(
      (
        min(output_counts[value] for value in quadratic_residues),
        sum(output_counts[value] for value in quadratic_residues),
        -max(output_counts[value] for value in quadratic_residues),
      ),
      args.output_basis,
      output_counts,
    )]
    output_count, output_truncated = 1, False
  pairs = ranked_pairs(args.modulus, inputs, outputs)
  payload = {
    "relation": "square",
    "modulus": args.modulus,
    "input_width": input_width,
    "output_width": output_width,
    "rank_limit": args.rank_limit,
    "enumeration_limit": enumeration_limit,
    "input_bases_enumerated": input_count,
    "output_bases_enumerated": output_count,
    "input_enumeration_truncated": input_truncated,
    "output_enumeration_truncated": output_truncated,
    "ranked_pair_count": len(pairs),
    "records": [],
  }
  print(
    f"enumerated input={input_count}{'+' if input_truncated else ''}, "
    f"output={output_count}{'+' if output_truncated else ''}; "
    f"retained {len(inputs)} x {len(outputs)} bases -> "
    f"{len(pairs)} symmetry-distinct pairs",
    flush=True,
  )

  for pair_index, (score, input_basis, output_basis) in enumerate(
      pairs[:args.max_pairs]
  ):
    problem = ExistentialModularSquareProblem(
      args.modulus, input_basis, output_basis
    )
    attempts = []
    result = None
    started = time.monotonic()
    if args.alternating_seconds:
      codebook, alternating = alternating_square_codebook(
        problem,
        restarts=args.alternating_restarts,
        steps=args.alternating_steps,
        timeout=args.alternating_seconds,
        seed=pair_index,
      )
      attempts.append({
        "auxiliary_bits": 0,
        "status": alternating["status"],
        "coefficient_bound": None,
        "method": "alternating-soft-zero-lp",
        "seconds": time.monotonic() - started,
        "detail": alternating,
      })
      if codebook is not None:
        fixed = synthesize_existential_modular_multiplication_qubo_scipy(
          problem,
          coefficient_bound=None,
          fixed_codebook=codebook,
        )
        if fixed.coefficients:
          integer_coefficients = _integerize(fixed.coefficients)
          verified, message, witnesses = (
            verify_existential_modular_multiplication_qubo(
              problem, integer_coefficients, 0
            )
          )
          if verified:
            result = fixed.__class__(
              n=fixed.n,
              nsubs=0,
              coefficients=integer_coefficients,
              status="sat",
              message=message,
              zero_witnesses=witnesses,
            )
    fixed_trials = (
      ()
      if result is not None and result.coefficients
      else fixed_codebooks(problem, args.fixed_codebook_trials)
    )
    for policy, codebook in fixed_trials:
      fixed = synthesize_existential_modular_multiplication_qubo_scipy(
        problem,
        coefficient_bound=None,
        timeout=min(2.0, args.timeout_per_instance),
        fixed_codebook=codebook,
      )
      attempts.append({
        "auxiliary_bits": 0,
        "status": fixed.status,
        "coefficient_bound": None,
        "method": f"fixed-codebook-lp:{policy}",
        "seconds": time.monotonic() - started,
      })
      if fixed.coefficients:
        integer_coefficients = _integerize(fixed.coefficients)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, integer_coefficients, 0
          )
        )
        if not verified:
          continue
        result = fixed.__class__(
          n=fixed.n,
          nsubs=0,
          coefficients=integer_coefficients,
          status="sat",
          message=message,
          zero_witnesses=witnesses,
        )
        break
    if (
        (result is None or not result.coefficients)
        and args.grouped_integer_seconds
    ):
      grouped = synthesize_grouped_integer_existential_qubo(
        problem,
        coefficient_bound=args.grouped_coefficient_bound,
        timeout=args.grouped_integer_seconds,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
      )
      attempts.append({
        "auxiliary_bits": 0,
        "status": grouped.status,
        "coefficient_bound": args.grouped_coefficient_bound,
        "method": "selector-free-grouped-integer-milp",
        "seconds": time.monotonic() - started,
      })
      if grouped.coefficients:
        result = grouped
    if result is not None and result.coefficients:
      auxiliary_range = ()
    else:
      auxiliary_range = range(
        args.minimum_auxiliary_bits,
        args.maximum_auxiliary_bits + 1,
      )
    for auxiliary_bits in auxiliary_range:
      result = synthesize_normalized_existential_modular_multiplication_qubo(
        problem,
        auxiliary_bits,
        timeout=args.timeout_per_instance,
        seed=args.seed + pair_index,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
        square_max_output_exceptions=args.max_output_exceptions,
        square_max_input_carry_cost=args.max_input_carry_cost,
        recovery_timeout=args.recovery_timeout,
      )
      attempts.append({
        "auxiliary_bits": auxiliary_bits,
        "status": result.status,
        "coefficient_bound": None,
        "method": "normalized-selector-milp",
        "max_output_exceptions": args.max_output_exceptions,
        "max_input_carry_cost": args.max_input_carry_cost,
        "candidate_zero_witnesses": result.candidate_zero_witnesses,
        "seconds": time.monotonic() - started,
      })
      if result.coefficients and (
          result.status == "sat"
          or result.status.startswith("feasible_")
      ):
        integer_coefficients = _integerize(result.coefficients)
        verified, message, witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, integer_coefficients, auxiliary_bits
          )
        )
        if not verified:
          raise RuntimeError(
            "integer reconstruction failed exact exhaustive verification: "
            + message
          )
        result = result.__class__(
          n=result.n,
          nsubs=result.nsubs,
          coefficients=integer_coefficients,
          status="sat",
          message=message,
          zero_witnesses=witnesses,
        )
        break
    record = {
      "pair_index": pair_index,
      "domain_score": score,
      "input_basis": input_basis,
      "output_basis": output_basis,
      "attempts": attempts,
      "auxiliary_bits": (
        result.nsubs if result is not None and result.coefficients else None
      ),
      "coefficients": (
        result.coefficients
        if result is not None and result.coefficients else ()
      ),
    }
    payload["records"].append(record)
    write_payload(args.output, payload)
    status = attempts[-1]["status"] if attempts else "not-run"
    print(
      f"{pair_index + 1}/{min(len(pairs), args.max_pairs)} "
      f"score={score} input={input_basis} output={output_basis}: "
      f"{status} ({time.monotonic() - started:.2f}s)",
      flush=True,
    )
    if result is not None and result.coefficients:
      payload["status"] = "sat"
      write_payload(args.output, payload)
      if args.stop_after_feasible:
        break
  else:
    payload["status"] = "exhausted"
    write_payload(args.output, payload)

  if "status" not in payload:
    payload["status"] = (
      "sat" if any(record["coefficients"] for record in payload["records"])
      else "exhausted"
    )
    write_payload(args.output, payload)


if __name__ == "__main__":
  main()
