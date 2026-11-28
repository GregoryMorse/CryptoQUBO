#!/usr/bin/env python3
"""Search compact latent coordinates for the six-input dyadic residual.

The seven original relation variables are ``x0..x5,e`` with
``e == residual(x)``.  Auxiliary truth columns are synthesized as arbitrary
Boolean functions of the satisfying relation row; they are not restricted to
the current arithmetic-state alphabet.  This directly asks whether the known
eight-state exposure can be replaced by a smaller codebook.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (  # noqa: E402
  search_alternating_relation_qubo,
)
from compiler.global_exposure_qubo import (  # noqa: E402
  FixedWitnessQubo, synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)
from scripts.run_residual_composite_seed_portfolio import _columns  # noqa: E402
from sat_qubo.bool_qubo_synthesis import sat_ideal_qubo_encoding  # noqa: E402
from sat_qubo.qubo_encoding import (  # noqa: E402
  check_encoding, ilp_ideal_qubo_encoding_allsubs,
)


KNOWN_STATE_NAMES = (
  "h01", "h03", "g0", "h05", "g2", "h02", "c4", "cf",
)


def _instance(target: Path):
  source = json.loads(target.read_text(encoding="utf-8"))
  residual = int(source["first_support_gauge_truth_candidates"][0]["truth_code"])

  def predicate(*bits: int) -> bool:
    word = sum(int(bits[index]) << index for index in range(6))
    return int(bits[6]) == ((residual >> word) & 1)

  states = _columns()
  columns = {
    name: tuple(
      (states[name] >> sum(int(bits[index]) << index for index in range(6))) & 1
      for bits in __import__("itertools").product((0, 1), repeat=7)
    )
    for name in KNOWN_STATE_NAMES
  }
  return residual, predicate, columns


def _column_mask(column) -> int:
  return sum(int(value) << index for index, value in enumerate(column))


def _legacy_to_global(coefficients, n: int, auxiliary_count: int):
  """Convert qubo_encoding.py order to constant/linear/lex-pair order."""
  coefficients = tuple(map(int, coefficients))
  original_pair = {}
  position = n
  for first in range(n):
    for second in range(first + 1, n):
      original_pair[first, second] = coefficients[position]
      position += 1
  cross = {}
  for auxiliary in range(auxiliary_count):
    for original in range(n):
      cross[original, auxiliary] = coefficients[position]
      position += 1
  auxiliary_linear = coefficients[position:position + auxiliary_count]
  position += auxiliary_count
  auxiliary_pair = {}
  for first in range(auxiliary_count):
    for second in range(first + 1, auxiliary_count):
      auxiliary_pair[first, second] = coefficients[position]
      position += 1
  constant = coefficients[position]
  linear = (*coefficients[:n], *auxiliary_linear)
  pairs = []
  for first in range(n + auxiliary_count):
    for second in range(first + 1, n + auxiliary_count):
      if second < n:
        pairs.append(original_pair[first, second])
      elif first < n:
        pairs.append(cross[first, second - n])
      else:
        pairs.append(auxiliary_pair[first - n, second - n])
  return (constant, *linear, *pairs)


def run(args) -> dict:
  residual, predicate, known = _instance(args.target)
  seed_names = tuple(filter(None, args.seed_states.split(",")))
  if seed_names and args.seed_record is not None:
    raise ValueError("choose --seed-states or --seed-record, not both")
  if seed_names and len(seed_names) != args.auxiliary_count:
    raise ValueError("--seed-states must name exactly --auxiliary-count states")
  if any(name not in known for name in seed_names):
    raise ValueError(f"unknown seed state in {seed_names!r}")
  initial = tuple(known[name] for name in seed_names) if seed_names else None
  seed_record = None
  if args.seed_record is not None:
    seed_record = json.loads(args.seed_record.read_text(encoding="utf-8"))
    masks = tuple(map(int, seed_record.get("auxiliary_truth_masks", ())))
    if args.drop_seed_coordinate is not None:
      if not 0 <= args.drop_seed_coordinate < len(masks):
        raise ValueError("--drop-seed-coordinate is outside the source codebook")
      masks = masks[:args.drop_seed_coordinate] + masks[args.drop_seed_coordinate + 1:]
    if len(masks) != args.auxiliary_count:
      raise ValueError("seed record does not reduce to --auxiliary-count columns")
    initial = tuple(
      tuple((mask >> row) & 1 for row in range(1 << 7))
      for mask in masks
    )

  common = {
    "format": "cryptoqubo.dyadic-residual-latent-codebook.v1",
    "target": str(args.target),
    "residual_truth_code": residual,
    "method": args.method,
    "auxiliary_count": args.auxiliary_count,
    "seed": args.seed,
    "seed_states": list(seed_names),
    "seed_record": str(args.seed_record) if args.seed_record else None,
    "drop_seed_coordinate": args.drop_seed_coordinate,
  }
  if args.method == "fixed":
    if initial is None:
      raise ValueError("fixed mode requires --seed-states")
    result = synthesize_fixed_witness_qubo(
      predicate, 7, initial, time_limit=args.timeout,
      maximum_iterations=args.maximum_iterations,
    )
    verified, message = verify_fixed_witness_qubo(predicate, result)
    return {
      **common, "status": result.status,
      "verified": verified, "verification_message": message,
      "coefficients": list(result.coefficients) if result.coefficients else None,
      "auxiliary_truth_masks": [_column_mask(column) for column in initial],
      "iterations": result.iterations, "cuts": result.cuts,
      "elapsed_seconds": result.elapsed, "message": result.message,
    }

  if args.method == "alternating":
    result = search_alternating_relation_qubo(
      predicate, 7, args.auxiliary_count,
      initial_auxiliary_truth_columns=initial,
      time_limit=args.timeout,
      maximum_iterations=args.maximum_iterations,
      separation_batch_size=args.separation_batch_size,
      separation_rounds_per_iteration=args.separation_rounds,
      perturb_groups=args.perturb_groups,
      top_k=args.top_k,
      seed=args.seed, threads=args.threads,
      stable_separation=args.stable_separation,
      exactification_time_limit=min(args.timeout, 300),
    )
    encoding = result.encoding
    verified, message = (
      verify_fixed_witness_qubo(predicate, encoding)
      if encoding is not None else (False, "no exact encoding")
    )
    return {
      **common, "status": result.status,
      "verified": verified, "verification_message": message,
      "coefficients": (
        list(encoding.coefficients)
        if encoding is not None and encoding.coefficients is not None else None
      ),
      "auxiliary_truth_masks": [
        _column_mask(column) for column in result.auxiliary_truth_columns
      ],
      "iterations": result.iterations, "active_rows": result.active_rows,
      "best_violation": result.best_violation,
      "elapsed_seconds": result.elapsed, "message": result.message,
      "history": list(result.history),
    }

  if args.method == "legacy":
    metadata = {}
    result = ilp_ideal_qubo_encoding_allsubs(
      predicate, 7, args.auxiliary_count,
      time_limit=args.timeout, threads=args.threads,
      solver_metadata=metadata,
    )
    if result is None:
      solver_status = str(metadata.get("status", "unknown"))
      status = "bounded_unsat" if solver_status == "infeasible" else "unknown"
      return {
        **common, "status": status, "verified": False,
        "coefficients": None, "auxiliary_truth_masks": [],
        "solver_metadata": metadata,
        "message": (
          "one-shot bounded-coefficient all-substitutions model returned no solution"
        ),
      }
    coefficients, masks = result
    coefficients = tuple(map(int, coefficients))
    masks = tuple(map(int, masks))
    verified = check_encoding(
      coefficients, predicate, 7, args.auxiliary_count,
    )
    if not verified:
      raise AssertionError("legacy all-substitutions result failed exhaustive check")
    return {
      **common, "status": "sat", "verified": True,
      "coefficients": list(coefficients),
      "auxiliary_truth_masks": list(masks),
      "solver_metadata": metadata,
      "message": "one-shot all-substitutions MILP found an exact encoding",
    }

  if args.method == "polish":
    if initial is None:
      raise ValueError("polish mode requires --seed-record or --seed-states")
    masks = tuple(_column_mask(column) for column in initial)

    def function(mask):
      return lambda *bits: (
        mask >> sum(int(bit) << (6 - index)
                    for index, bit in enumerate(bits))
      ) & 1

    from sat_qubo.qubo_encoding import ilp_ideal_qubo_encoding
    metadata = {}
    polished = ilp_ideal_qubo_encoding(
      predicate, 7, [[function(mask) for mask in masks]],
      time_limit=args.timeout, threads=args.threads,
      solver_metadata=metadata,
    )[0]
    if polished is None:
      return {
        **common, "status": "unknown", "verified": False,
        "coefficients": None, "auxiliary_truth_masks": list(masks),
        "solver_metadata": metadata,
        "message": "fixed-codebook coefficient polish returned no incumbent",
      }
    coefficients = _legacy_to_global(polished, 7, args.auxiliary_count)
    columns = tuple(
      tuple((mask >> row) & 1 for row in range(1 << 7)) for mask in masks
    )
    encoding = FixedWitnessQubo(
      "sat", 7, args.auxiliary_count, coefficients, columns,
      0, 0, 0.0, "polished latent residual codebook",
    )
    verified, message = verify_fixed_witness_qubo(predicate, encoding)
    if not verified:
      raise AssertionError(f"polished codebook failed verification: {message}")
    return {
      **common, "status": "sat", "verified": True,
      "coefficients": list(coefficients),
      "auxiliary_truth_masks": list(masks),
      "solver_metadata": metadata,
      "message": "fixed-codebook max-Q/nnz polish succeeded",
    }

  result = sat_ideal_qubo_encoding(
    predicate, 7, args.auxiliary_count,
    timeout=args.timeout,
    max_sat_iterations=args.maximum_iterations,
    minimize_conflicts=not args.no_minimize_conflicts,
    integer_coefficients=True,
  )
  return {
    **common, "status": result.status,
    "verified": result.status == "sat" and bool(result.coefficients_integral),
    "coefficients": list(result.coefficients) if result.coefficients else None,
    "auxiliary_truth_masks": list(result.substitutions or ()),
    "sat_iterations": result.sat_iterations, "lp_checks": result.lp_checks,
    "conflict_count": len(result.conflicts),
    "elapsed_seconds": result.elapsed_seconds, "message": result.message,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument(
    "--method", choices=("fixed", "alternating", "sat", "legacy", "polish"),
                      default="alternating")
  parser.add_argument("--auxiliary-count", type=int, required=True)
  parser.add_argument("--seed-states", default="")
  parser.add_argument("--seed-record", type=Path)
  parser.add_argument("--drop-seed-coordinate", type=int)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--maximum-iterations", type=int, default=1000000)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=4)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=8)
  parser.add_argument("--stable-separation", action="store_true")
  parser.add_argument("--no-minimize-conflicts", action="store_true")
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = run(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload.get(key) for key in (
      "status", "verified", "auxiliary_count", "iterations",
      "sat_iterations", "best_violation", "elapsed_seconds",
    )
  }))


if __name__ == "__main__":
  main()
