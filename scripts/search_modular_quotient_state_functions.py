#!/usr/bin/env python3
"""Exhaust every one-bit state that is a function of the modular quotient.

For true rows of ``x*y == target (mod p)``, the arithmetic quotient is
``q=(x*y-target)/p``.  This script asks the exact question suggested by the
linear-leaf review: can the single latent state bit be chosen as *any*
function ``f(q)``?  Complementing the state variable preserves QUBO
existence, so ``f(min(q))=0`` removes that symmetry.

Octahedral trade equations first reject impossible functions without an LP.
Every survivor is then passed to the independent exact fixed-witness QUBO
synthesizer.  Per-mask JSON files make a sharded server run restartable.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import itertools
import json
from pathlib import Path
import sys
from typing import Iterable

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.trade_qubo import octahedral_trade_hyperedges


@dataclass(frozen=True)
class QuotientStateProblem:
  modulus: int
  target: int
  width: int
  predicate: tuple[bool, ...]
  care: tuple[bool, ...]
  quotient_weights: tuple[int, ...]
  quotient_columns: tuple[tuple[int, ...], ...]
  quotient_by_row: tuple[int, ...]
  quotient_values: tuple[int, ...]
  true_rows: tuple[int, ...]
  true_pairs: tuple[tuple[int, int], ...]
  residual_trades: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class QuotientTradeSystem:
  rank: int
  consistent: bool
  free_dimension_mod_complement: int
  inconsistency_core: tuple[int, ...]


def bounded_weights(maximum: int) -> tuple[int, ...]:
  """Return the unique bounded-binary weights used by the leaf catalog."""

  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def encode_bounded(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    if value:
      raise ValueError("a zero-width bounded word cannot encode a value")
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  bits = tuple(
    (remainder >> bit) & 1 for bit in range(len(weights) - 1)
  ) + (final,)
  if sum(bit * weight for bit, weight in zip(bits, weights)) != value:
    raise AssertionError("bounded quotient encoder failed")
  return bits


def make_problem(modulus: int, target: int = 1) -> QuotientStateProblem:
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  target %= modulus
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row: tuple[int, ...]) -> tuple[int, int]:
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  pairs = tuple(values(row) for row in rows)
  care = tuple(left < modulus and right < modulus for left, right in pairs)
  predicate = tuple(
    cared and left * right % modulus == target
    for cared, (left, right) in zip(care, pairs)
  )
  quotient_weights = bounded_weights(max(0, modulus - 2))
  quotient_by_row = tuple(
    min(max(0, (left * right - target) // modulus), modulus - 2)
    for left, right in pairs
  )
  quotient_bits = tuple(
    encode_bounded(value, quotient_weights) for value in quotient_by_row
  )
  quotient_columns = tuple(
    tuple(bits[index] for bits in quotient_bits)
    for index in range(len(quotient_weights))
  )
  true_rows = tuple(index for index, value in enumerate(predicate) if value)
  true_pairs = tuple(pairs[index] for index in true_rows)
  quotient_values = tuple(sorted({quotient_by_row[row] for row in true_rows}))

  trades = octahedral_trade_hyperedges(
    predicate, input_count, care_mask=care
  )
  residual_trades = tuple(
    edge for edge in trades
    if all(
      sum(column[row] for row in edge) % 2 == 0
      for column in quotient_columns
    )
  )
  return QuotientStateProblem(
    modulus, target, width, predicate, care, quotient_weights,
    quotient_columns, quotient_by_row, quotient_values, true_rows, true_pairs,
    residual_trades,
  )


def state_value(problem: QuotientStateProblem, mask: int, row: int) -> int:
  """Evaluate the quotient truth table encoded by ``mask`` on one row."""

  quotient = problem.quotient_by_row[row]
  try:
    index = problem.quotient_values.index(quotient)
  except ValueError:
    return 0
  return (mask >> index) & 1


def pair_for_row(problem: QuotientStateProblem, row: int) -> tuple[int, int]:
  input_count = 2 * problem.width
  bits = tuple(
    (row >> (input_count - 1 - index)) & 1 for index in range(input_count)
  )
  return tuple(
    sum(
      bits[side * problem.width + bit] << bit
      for bit in range(problem.width)
    )
    for side in range(2)
  )


def trade_compatible(problem: QuotientStateProblem, mask: int) -> bool:
  """Check the necessary XOR=1 equation for every residual trade."""

  return all(
    sum(state_value(problem, mask, row) for row in edge) % 2 == 1
    for edge in problem.residual_trades
  )


def quotient_trade_system(problem: QuotientStateProblem) -> QuotientTradeSystem:
  """Reduce the residual XOR equations onto quotient-value labels.

  An inconsistent system is an exact, coefficient-free proof that no state
  bit of the form ``f(q)`` can expose the relation.  Provenance records an odd
  set of trades whose quotient incidences cancel, leaving ``0 = 1``.
  """

  value_index = {
    value: index for index, value in enumerate(problem.quotient_values)
  }
  pivots: dict[int, tuple[int, int, int]] = {}
  rank = 0
  for edge_index, edge in enumerate(problem.residual_trades):
    mask = 0
    for row in edge:
      mask ^= 1 << value_index[problem.quotient_by_row[row]]
    rhs = 1
    provenance = 1 << edge_index
    while mask:
      pivot = mask.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = (mask, rhs, provenance)
        rank += 1
        break
      other_mask, other_rhs, other_provenance = pivots[pivot]
      mask ^= other_mask
      rhs ^= other_rhs
      provenance ^= other_provenance
    else:
      if rhs:
        core = tuple(
          index for index in range(len(problem.residual_trades))
          if (provenance >> index) & 1
        )
        return QuotientTradeSystem(rank, False, -1, core)
  # Four-entry equations are invariant under complementing every label, so
  # fixing the first quotient label removes exactly one free dimension.
  free = max(0, len(problem.quotient_values) - rank - 1)
  return QuotientTradeSystem(rank, True, free, ())


def quotient_function_masks(
  problem: QuotientStateProblem,
) -> tuple[int, ...]:
  """Enumerate quotient functions modulo the global complement symmetry."""

  # Bit zero corresponds to the smallest realized quotient and is fixed to 0.
  return tuple(range(0, 1 << len(problem.quotient_values), 2))


def hypothesis_names(problem: QuotientStateProblem, mask: int) -> tuple[str, ...]:
  """Name familiar arithmetic functions when their truth tables coincide."""

  values = problem.quotient_values
  truth = tuple((mask >> index) & 1 for index in range(len(values)))
  candidates: list[tuple[str, tuple[int, ...]]] = []
  candidates.append(("quotient-parity", tuple(value & 1 for value in values)))
  maximum_bits = max(values, default=0).bit_length()
  for bit in range(maximum_bits):
    candidates.append((
      f"quotient-bit-{bit}", tuple((value >> bit) & 1 for value in values)
    ))
    candidates.append((
      f"gray-bit-{bit}",
      tuple(((value ^ (value >> 1)) >> bit) & 1 for value in values),
    ))
  for threshold in values[1:]:
    candidates.append((
      f"quotient-at-least-{threshold}",
      tuple(int(value >= threshold) for value in values),
    ))
  for start_index in range(1, len(values)):
    for end_index in range(start_index, len(values)):
      low, high = values[start_index], values[end_index]
      candidates.append((
        f"quotient-interval-{low}-{high}",
        tuple(int(low <= value <= high) for value in values),
      ))
  return tuple(name for name, candidate in candidates if candidate == truth)


def state_column(
  problem: QuotientStateProblem, mask: int,
) -> tuple[int, ...]:
  # Values on false rows are irrelevant to fixed-witness synthesis: all state
  # fibers above a cared false row are constrained.  Zero keeps files stable.
  true = frozenset(problem.true_rows)
  return tuple(
    state_value(problem, mask, row) if row in true else 0
    for row in range(len(problem.predicate))
  )


def _selected_masks(
  masks: Iterable[int], shard_index: int, shard_count: int,
) -> tuple[int, ...]:
  return tuple(
    mask for position, mask in enumerate(masks)
    if position % shard_count == shard_index
  )


def _write_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output-dir", type=Path)
  parser.add_argument(
    "--analysis-output", type=Path,
    help="optional JSON file for the coefficient-free quotient-state audit",
  )
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=120.0)
  parser.add_argument("--maximum-iterations", type=int, default=5000)
  parser.add_argument("--cut-batch-size", type=int, default=8192)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--eager", action="store_true")
  parser.add_argument("--dry-run", action="store_true")
  parser.add_argument("--stop-on-sat", action="store_true")
  args = parser.parse_args()
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("shard index must lie in [0, shard count)")

  problem = make_problem(args.modulus, args.target)
  trade_system = quotient_trade_system(problem)
  masks = quotient_function_masks(problem)
  survivors = tuple(mask for mask in masks if trade_compatible(problem, mask))
  selected = _selected_masks(survivors, args.shard_index, args.shard_count)
  analysis = {
    "format": "cryptoqubo.modular-quotient-function-audit.v1",
    "event": "quotient_function_space",
    "modulus": problem.modulus,
    "target": problem.target,
    "quotient_values": problem.quotient_values,
    "functions_mod_complement": len(masks),
    "residual_trades": len(problem.residual_trades),
    "quotient_trade_rank": trade_system.rank,
    "quotient_trade_consistent": trade_system.consistent,
    "quotient_trade_free_dimension_mod_complement": (
      trade_system.free_dimension_mod_complement
    ),
    "inconsistency_core": [
      {
        "trade_index": trade_index,
        "rows": problem.residual_trades[trade_index],
        "pairs": [
          pair_for_row(problem, row)
          for row in problem.residual_trades[trade_index]
        ],
        "quotients": [
          problem.quotient_by_row[row]
          for row in problem.residual_trades[trade_index]
        ],
      }
      for trade_index in trade_system.inconsistency_core
    ],
    "trade_survivors": len(survivors),
    "shard": [args.shard_index, args.shard_count],
    "selected": len(selected),
  }
  if args.analysis_output is not None:
    _write_json(args.analysis_output, analysis)
  print(json.dumps(analysis), flush=True)
  if args.dry_run:
    return

  output_dir = args.output_dir or (
    ROOT / "research_results" / "linear_leaf" / "quotient_functions"
    / f"p{problem.modulus}"
  )
  for position, mask in enumerate(selected, 1):
    path = output_dir / f"mask_{mask:0{max(1, (len(problem.quotient_values) + 3) // 4)}x}.json"
    if path.exists():
      try:
        prior = json.loads(path.read_text(encoding="utf-8"))
      except (OSError, json.JSONDecodeError):
        prior = {}
      if prior.get("status") in ("sat", "infeasible", "trade_infeasible"):
        if prior.get("status") == "sat" and args.stop_on_sat:
          break
        continue

    column = state_column(problem, mask)
    result = synthesize_fixed_witness_qubo(
      problem.predicate,
      2 * problem.width,
      problem.quotient_columns + (column,),
      care_mask=problem.care,
      time_limit=float(args.time_limit),
      maximum_iterations=int(args.maximum_iterations),
      cut_batch_size=int(args.cut_batch_size),
      eager_constraints=bool(args.eager),
      threads=int(args.threads),
    )
    payload = {
      "format": "cryptoqubo.modular-quotient-function-search.v1",
      "modulus": problem.modulus,
      "target": problem.target,
      "quotient_values": problem.quotient_values,
      "function_mask": mask,
      "hypothesis_names": hypothesis_names(problem, mask),
      "trade_compatible": True,
      "status": result.status,
      "result": {
        key: value for key, value in asdict(result).items()
        if key != "auxiliary_truth_columns"
      },
    }
    if result.status == "sat":
      color_witnesses = [
        (left, right, state_value(problem, mask, row))
        for row, (left, right) in zip(problem.true_rows, problem.true_pairs)
      ]
      payload["certificate"] = {
        "format": "cryptoqubo.modular-quotient-leaf.v1",
        "modulus": problem.modulus,
        "target": problem.target,
        "state_bits": 1,
        "residue_weights": tuple(1 << bit for bit in range(problem.width)),
        "quotient_weights": problem.quotient_weights,
        "exponent_weights": (),
        "exponent_positions": (),
        "exponent_linear_masks": None,
        "witness": "quotient_function",
        "primitive_root": None,
        "exponent_code": None,
        "exponent_offset": 0,
        "scale": None,
        "color_witnesses": color_witnesses,
        "correction_products": (),
        "canonical_binary": True,
        "out_of_range_is_dont_care": True,
        "canonical_quotient": False,
        "input_variables": 2 * problem.width,
        "auxiliary_variables": len(problem.quotient_weights) + 1,
        "result": payload["result"],
      }
    _write_json(path, payload)
    print(json.dumps({
      "event": "candidate",
      "position": position,
      "selected": len(selected),
      "mask": mask,
      "names": payload["hypothesis_names"],
      "status": result.status,
      "seconds": result.elapsed,
      "path": str(path),
    }), flush=True)
    if result.status == "sat" and args.stop_on_sat:
      break


if __name__ == "__main__":
  main()
