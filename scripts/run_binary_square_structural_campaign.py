#!/usr/bin/env python3
"""Search a ranked bank of structural coordinates for a binary-square lift."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
from time import perf_counter
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
  square_column_trace,
)


def _parse_ints(text: str) -> tuple[int, ...]:
  try:
    return tuple(int(value) for value in text.split(",") if value)
  except ValueError as error:
    raise argparse.ArgumentTypeError(
      "value must be a comma-separated integer list"
    ) from error


def _shifted_width_five_coordinate(x: int, output_shift: int) -> int:
  y = x * x

  def xb(index: int) -> int:
    return (x >> index) & 1

  def yb(index: int) -> int:
    return (y >> index) & 1

  return (
    xb(5) * yb(8 + output_shift)
    ^ xb(5) * yb(7 + output_shift)
    ^ xb(5) * yb(output_shift)
    ^ xb(4) * yb(6 + output_shift)
    ^ xb(4) * yb(5 + output_shift)
    ^ xb(4) * yb(output_shift)
    ^ xb(3) * yb(4 + output_shift)
    ^ xb(3) * yb(3 + output_shift)
    ^ xb(1) * yb(output_shift)
    ^ yb(7 + output_shift) * yb(5 + output_shift)
  )


def _shifted_width_five_carry_coordinate(x: int, shift: int) -> int:
  trace = square_column_trace(x, 6)

  def column(index: int):
    return trace[index + shift]

  return (
    column(0).diagonal
    ^ (column(4).total & 1)
    ^ ((column(7).total >> 1) & 1)
    ^ (column(8).total & 1)
    ^ (column(3).total & 1) * (column(4).total & 1)
    ^ (column(4).total & 1) * int(column(5).cross_products >= 1)
    ^ (column(4).total & 1) * (column(7).cross_products & 1)
    ^ (column(5).cross_products & 1) * (column(5).total & 1)
    ^ column(6).diagonal * (column(6).total & 1)
  )


def _candidate_bank(width: int) -> tuple[tuple[str, tuple[int, ...]], ...]:
  if width != 6:
    raise ValueError("the current shifted-coordinate bank is defined for width 6")
  size = 1 << width
  candidates: dict[tuple[int, ...], tuple[int, str]] = {}
  low_mask = (1 << (width - 1)) - 1
  excluded = {
    tuple(
      x for x in range(size)
      if (x & low_mask) in frozenset(support)
    )
    for support in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[width - 1]
  }

  def add(name: str, values, priority: int) -> None:
    bits = tuple(int(value) for value in values)
    if bits[0]:
      bits = tuple(1 ^ value for value in bits)
      name = f"not({name})"
    support = tuple(index for index, value in enumerate(bits) if value)
    if not support or len(support) == size or support in excluded:
      return
    previous = candidates.get(support)
    if previous is None or (priority, name) < previous:
      candidates[support] = (priority, name)

  add(
    "shift-width5-output+1",
    (_shifted_width_five_coordinate(x, 1) for x in range(size)),
    0,
  )
  add(
    "shift-width5-output+2",
    (_shifted_width_five_coordinate(x, 2) for x in range(size)),
    0,
  )
  add(
    "shift-width5-carry-columns+1",
    (_shifted_width_five_carry_coordinate(x, 1) for x in range(size)),
    0,
  )
  add(
    "shift-width5-carry-columns+2",
    (_shifted_width_five_carry_coordinate(x, 2) for x in range(size)),
    0,
  )

  xbits = [
    tuple((x >> bit) & 1 for x in range(size)) for bit in range(width)
  ]
  ybits = [
    tuple((x * x >> bit) & 1 for x in range(size))
    for bit in range(2 * width)
  ]
  for first in range(width):
    for second in range(first + 1, width):
      add(
        f"x{first}*x{second}",
        (a * b for a, b in zip(xbits[first], xbits[second])),
        30,
      )
  for xbit in range(width):
    for ybit in range(2 * width):
      add(
        f"x{xbit}*y{ybit}",
        (a * b for a, b in zip(xbits[xbit], ybits[ybit])),
        4 + abs(ybit - (2 * xbit - 1)),
      )
  for first in range(2 * width):
    for second in range(first + 1, 2 * width):
      add(
        f"y{first}*y{second}",
        (a * b for a, b in zip(ybits[first], ybits[second])),
        35,
      )

  traces = [square_column_trace(x, width) for x in range(size)]
  for column in range(2 * width):
    for field in (
      "cross_products", "carry_in", "total", "carry_out"
    ):
      values = tuple(getattr(trace[column], field) for trace in traces)
      maximum = max(values)
      for bit in range(maximum.bit_length()):
        add(
          f"{field}[{column}].b{bit}",
          ((value >> bit) & 1 for value in values),
          2,
        )
      for threshold in range(1, maximum + 1):
        add(
          f"{field}[{column}]>={threshold}",
          (value >= threshold for value in values),
          3,
        )
        add(
          f"{field}[{column}]=={threshold}",
          (value == threshold for value in values),
          4,
        )

  ordered = sorted(
    (priority, name, support)
    for support, (priority, name) in candidates.items()
  )
  return tuple((name, support) for _priority, name, support in ordered)


def _conflicts(payload) -> tuple[OneBitRefinementConflict, ...]:
  return tuple(
    OneBitRefinementConflict(
      tuple((int(row), int(bit)) for row, bit in item["choices"]),
      tuple(int(row) for row in item["lower_rows"]),
    )
    for item in payload.get("conflicts", ())
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--width", type=int, default=6)
  parser.add_argument("--radii", type=_parse_ints, default=(0,))
  parser.add_argument("--global-offset", type=int, default=0)
  parser.add_argument("--candidate-offset", type=int, default=0)
  parser.add_argument("--candidate-limit", type=int)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--attempt-time", type=float, default=90)
  parser.add_argument("--total-time", type=float)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument(
    "--resume-conflicts",
    type=Path,
    help="seed a new shard with universal conflicts from another checkpoint",
  )
  parser.add_argument("--checkpoint", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    raise ValueError("shard index must be smaller than shard count")
  if args.width - 1 not in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS:
    raise ValueError("the preceding width has no checked-in codebook")

  bank = _candidate_bank(args.width)[args.global_offset:]
  bank = tuple(
    candidate for index, candidate in enumerate(bank)
    if index % args.shard_count == args.shard_index
  )
  bank = bank[args.candidate_offset:]
  if args.candidate_limit is not None:
    bank = bank[:args.candidate_limit]

  payload: dict[str, object]
  if args.checkpoint.exists():
    payload = json.loads(args.checkpoint.read_text(encoding="utf-8"))
  else:
    inherited_payload = {}
    if args.resume_conflicts is not None:
      inherited_payload = json.loads(
        args.resume_conflicts.read_text(encoding="utf-8")
      )
    payload = {
      "relation": "unsigned-binary-square",
      "width": args.width,
      "radii": args.radii,
      "candidate_bank_size": len(_candidate_bank(args.width)),
      "shard_index": args.shard_index,
      "shard_count": args.shard_count,
      "inherited_conflicts": len(
        inherited_payload.get("conflicts", ())
      ),
      "attempts": [],
      "conflicts": inherited_payload.get("conflicts", []),
      "status": "running",
    }
  conflicts = _conflicts(payload)
  completed = {
    (str(item["candidate"]), int(item["radius"]))
    for item in payload["attempts"]
  }

  source_width = args.width - 1
  low_mask = (1 << source_width) - 1
  source_supports = KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS[source_width]
  lifted_supports = tuple(
    tuple(
      x for x in range(1 << args.width)
      if (x & low_mask) in frozenset(support)
    )
    for support in source_supports
  )
  table = binary_square_relation_table(args.width)
  scaffold = binary_square_auxiliary_columns(args.width, lifted_supports)
  trade_hyperedges = octahedral_trade_hyperedges(
    table, 3 * args.width
  )
  active_trade_hyperedges = tuple(
    edge for edge in trade_hyperedges
    if all(sum(column[row] for row in edge) % 2 == 0 for column in scaffold)
  )
  payload["trade_hyperedges"] = len(trade_hyperedges)
  payload["active_trade_hyperedges"] = len(active_trade_hyperedges)
  output_bits = 2 * args.width
  started = perf_counter()

  for name, support in bank:
    for radius in args.radii:
      if (name, radius) in completed:
        continue
      if (
        args.total_time is not None
        and perf_counter() - started >= args.total_time
      ):
        payload["status"] = "time-limit"
        args.checkpoint.write_text(
          json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        return
      support_set = frozenset(support)
      seed = tuple(
        int(valid and (index >> output_bits) in support_set)
        for index, valid in enumerate(table)
      )
      result = synthesize_one_bit_refinement_qubo(
        table,
        3 * args.width,
        scaffold,
        seed_column=seed,
        maximum_seed_distance=radius,
        initial_conflicts=conflicts,
        trade_hyperedges=trade_hyperedges,
        time_limit=args.attempt_time,
        maximum_iterations=args.maximum_iterations,
        cut_batch_size=args.cut_batch_size,
      )
      conflicts = result.conflicts
      attempt: dict[str, object] = {
        "candidate": name,
        "seed_support": support,
        "radius": radius,
        "status": result.status,
        "sat_iterations": result.sat_iterations,
        "coefficient_checks": result.coefficient_checks,
        "lower_rows": result.lower_rows,
        "seconds": result.elapsed,
        "message": result.message,
        "conflict_count": len(conflicts),
      }
      if result.encoding is not None and result.encoding.coefficients is not None:
        refinement_support = tuple(
          index >> output_bits
          for index, value in enumerate(result.refinement_column)
          if value and table[index]
        )
        coefficients = result.encoding.coefficients
        attempt["refinement_support"] = refinement_support
        attempt["coefficients"] = coefficients
        attempt["metrics"] = {
          "total_variables": (
            3 * args.width + len(lifted_supports) + 1
          ),
          "nonzero_coefficients": sum(value != 0 for value in coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
        }
        payload["solution"] = attempt
        payload["status"] = "sat"
      payload["attempts"].append(attempt)
      payload["conflicts"] = [asdict(conflict) for conflict in conflicts]
      args.checkpoint.parent.mkdir(parents=True, exist_ok=True)
      args.checkpoint.write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
      )
      print(json.dumps({
        "candidate": name,
        "radius": radius,
        "status": result.status,
        "conflicts": len(conflicts),
        "seconds": result.elapsed,
      }), flush=True)
      if result.encoding is not None:
        return

  payload["status"] = "exhausted"
  args.checkpoint.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
