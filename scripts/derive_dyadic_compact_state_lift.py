#!/usr/bin/env python3
"""Search for a bounded-memory affine lift of inversion modulo powers of two.

The older quotient lift represents the new Hensel bit as an XOR of several
small majority cells and retains every cell.  This program asks the stronger
question directly.  For a subset ``S`` of existing coordinates, is there a
Boolean function ``f(S)`` such that

    new Hensel bit = f(S) XOR (an affine function of old coordinates),

and does the graph ``z=f(S)`` have a zero-auxiliary ideal quadratic penalty?

One successful bounded-fanin gate per lift gives a genuinely linear-state
compiler.  The search is exact: coset membership is GF(2) elimination over
complete truth columns, every gate penalty is checked on its full cube, and
every emitted modular inverse identity is exhaustively verified.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import (  # noqa: E402
  BinarySpan, Signal, _base, _column, _extend_columns, _gate_candidates,
  verify,
)
from sat_qubo.modular_qubo import (  # noqa: E402
  solve_power_of_two_modular_linear_system,
)


@dataclass(frozen=True)
class GateCertificate:
  inputs: tuple[int, ...]
  truth_table: int
  coefficients: tuple[int, ...]
  maximum_coefficient: int


def optimized_exponent_eleven_base() -> tuple[int, int, list[Signal]]:
  """Return the verified nine-majority affine basis at modulus 2048."""
  exponent = 11
  width = exponent - 1
  rows = 1 << width
  input_weights = (682, 1228, 1592, 240, 992, 1984, 1920, 1792, 1536, 1024)
  signals = [
    Signal(
      f"x{bit}", _column((word >> bit) & 1 for word in range(rows)),
      weight, "input",
    )
    for bit, weight in enumerate(input_weights)
  ]

  def majority_column(indices: tuple[int, int, int]) -> int:
    first, second, third = (signals[index].column for index in indices)
    return (first & second) | (first & third) | (second & third)

  gates = (
    ((0, 1, 2), 448),
    ((0, 1, 3), 384),
    ((0, 1, 4), 256),
    ((0, 1, 5), 1536),
    ((0, 1, 6), 1024),
    ((0, 2, 3), 1280),
    ((0, 2, 5), 1024),
    ((1, 2, 4), 512),
  )
  for indices, weight in gates:
    signals.append(Signal(
      "maj(" + ",".join(f"x{i}" for i in indices) + ")",
      majority_column(indices), weight, "majority", indices, (0, 0, 0),
    ))
  nested_inputs = (3, 4, 10)  # x3, x4, and M(x0,x1,x2).
  signals.append(Signal(
    "maj(x3,x4,maj(x0,x1,x2))",
    majority_column(nested_inputs), 1024, "majority", nested_inputs,
    (0, 0, 0),
  ))
  offset = 1
  verify(exponent, offset, signals)
  return exponent, offset, signals


def solve_modular_affine_weights(
    exponent: int, signals: list[Signal],
) -> tuple[int, tuple[int, ...]] | None:
  """Solve inverse = offset + sum(weight_i*signal_i) modulo 2**exponent.

  This must preserve the complete solution space at every 2-adic level.
  Choosing one arbitrary GF(2) representative and lifting only that point is
  incomplete: a different nullspace representative can be the only one that
  lifts at the next bit.  The specialized Howell/Smith solver performs exact
  unit elimination and even-row division over ``Z/(2**r)`` without search.
  """
  rows = 1 << (exponent - 1)
  modulus = 1 << exponent
  targets = tuple(pow(1 + 2 * row, -1, modulus) for row in range(rows))
  matrix = tuple(
    (1, *((signal.column >> row) & 1 for signal in signals))
    for row in range(rows)
  )
  solved = solve_power_of_two_modular_linear_system(
    matrix, targets, modulus,
  )
  if solved is None:
    return None
  values = solved.particular
  return values[0], tuple(values[1:])


def greedily_compact_state_basis(
    exponent: int, signals: list[Signal],
) -> tuple[int, list[Signal], tuple[str, ...]]:
  """Delete every individually redundant nonlinear state to a fixed point."""
  retained = list(signals)
  removed = []
  changed = True
  while changed:
    changed = False
    # Newest states first exposes whether a lift introduced needless history.
    for index in range(len(retained) - 1, -1, -1):
      if retained[index].kind == "input":
        continue
      trial = retained[:index] + retained[index + 1:]
      solution = solve_modular_affine_weights(exponent, trial)
      if solution is None:
        continue
      removed.append(retained[index].name)
      retained = trial
      changed = True
      break
  solution = solve_modular_affine_weights(exponent, retained)
  if solution is None:
    raise AssertionError("compaction destroyed affine feasibility")
  offset, weights = solution
  retained = [
    Signal(signal.name, signal.column, weight, signal.kind,
           signal.inputs, signal.phases)
    for signal, weight in zip(retained, weights)
  ]
  verify(exponent, offset, retained)
  return offset, retained, tuple(removed)


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (*bits, *(bits[i] * bits[j]
                   for i in range(len(bits))
                   for j in range(i + 1, len(bits))), 1)


def synthesize_ideal_graph(
    input_count: int,
    truth_table: int,
    coefficient_cap: int,
) -> GateCertificate | None:
  """Return a minimum-max-coefficient integer graph penalty, if one exists."""
  variable_count = input_count + 1
  feature_count = variable_count * (variable_count + 1) // 2 + 1
  # q coefficients followed by the maximum-magnitude variable t.
  objective = np.zeros(feature_count + 1)
  objective[-1] = 1
  lower = np.full(feature_count + 1, -coefficient_cap, dtype=float)
  upper = np.full(feature_count + 1, coefficient_cap, dtype=float)
  lower[-1] = 0
  rows = []
  lows = []
  highs = []
  for inputs in itertools.product((0, 1), repeat=input_count):
    pattern = sum(bit << index for index, bit in enumerate(inputs))
    correct = (truth_table >> pattern) & 1
    for output in (0, 1):
      row = np.zeros(feature_count + 1)
      row[:feature_count] = _features((*inputs, output))
      rows.append(row)
      if output == correct:
        lows.append(0)
        highs.append(0)
      else:
        lows.append(1)
        highs.append(np.inf)
  # |q_i| <= t.
  for index in range(feature_count):
    positive = np.zeros(feature_count + 1)
    positive[index] = 1
    positive[-1] = -1
    rows.append(positive)
    lows.append(-np.inf)
    highs.append(0)
    negative = np.zeros(feature_count + 1)
    negative[index] = -1
    negative[-1] = -1
    rows.append(negative)
    lows.append(-np.inf)
    highs.append(0)
  result = milp(
    objective,
    integrality=np.ones(feature_count + 1),
    bounds=Bounds(lower, upper),
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lows), np.asarray(highs),
    ),
    options={"time_limit": 10.0, "presolve": True},
  )
  if result.x is None:
    return None
  coefficients = tuple(int(round(value)) for value in result.x[:feature_count])
  maximum = max(abs(value) for value in coefficients)
  # Independent complete-cube audit.
  for inputs in itertools.product((0, 1), repeat=input_count):
    pattern = sum(bit << index for index, bit in enumerate(inputs))
    correct = (truth_table >> pattern) & 1
    for output in (0, 1):
      energy = sum(c * f for c, f in zip(
        coefficients, _features((*inputs, output)),
      ))
      if output == correct and energy != 0:
        raise AssertionError("graph certificate does not vanish on its graph")
      if output != correct and energy < 1:
        raise AssertionError("graph certificate has no unit off-graph gap")
  return GateCertificate((), truth_table, coefficients, maximum)


def _minterm_columns(
    signals: list[Signal], chosen: tuple[int, ...], rows: int,
) -> tuple[int, ...]:
  columns = [0] * (1 << len(chosen))
  for row in range(rows):
    pattern = 0
    for bit, index in enumerate(chosen):
      pattern |= ((signals[index].column >> row) & 1) << bit
    columns[pattern] |= 1 << row
  return tuple(columns)


def find_compact_gate(
    target: int,
    signals: list[Signal],
    rows: int,
    maximum_fanin: int,
    coefficient_cap: int,
    required_inputs: tuple[int, ...] = (),
) -> tuple[GateCertificate, int]:
  """Find f(S) plus affine provenance representing target exactly."""
  affine_columns = ((1 << rows) - 1, *(signal.column for signal in signals))
  # Prefer raw coordinates over accumulated state, then smaller support.
  order = tuple(range(len(signals)))
  cache: dict[tuple[int, int], GateCertificate | None] = {}
  for fanin in range(1, maximum_fanin + 1):
    if fanin < len(required_inputs):
      continue
    remaining = tuple(index for index in order if index not in required_inputs)
    chosen_sets = (
      tuple(sorted((*required_inputs, *tail)))
      for tail in itertools.combinations(
        remaining, fanin - len(required_inputs),
      )
    )
    for chosen in chosen_sets:
      minterms = _minterm_columns(signals, chosen, rows)
      span = BinarySpan((*affine_columns, *minterms))
      remainder, provenance = span.reduce(target)
      if remainder:
        continue
      truth_table = 0
      start = len(affine_columns)
      for pattern in range(1 << fanin):
        if provenance & (1 << (start + pattern)):
          truth_table |= 1 << pattern
      # Constant and affine functions do not warrant a new state; their
      # minterm contribution can be folded into the affine provenance.
      values = tuple((truth_table >> p) & 1 for p in range(1 << fanin))
      if all(value == values[0] for value in values):
        continue
      key = (fanin, truth_table)
      if key not in cache:
        cache[key] = synthesize_ideal_graph(
          fanin, truth_table, coefficient_cap,
        )
      gate = cache[key]
      if gate is None:
        continue
      # Recompute affine provenance after fixing the recovered f column.  This
      # avoids depending on a non-unique minterm-basis representation.
      function_column = 0
      for pattern, column in enumerate(minterms):
        if (truth_table >> pattern) & 1:
          function_column ^= column
      affine_span = BinarySpan(affine_columns)
      residual, affine_provenance = affine_span.reduce(
        target ^ function_column,
      )
      if residual:
        continue
      return GateCertificate(
        chosen, truth_table, gate.coefficients, gate.maximum_coefficient,
      ), affine_provenance
  raise ValueError(
    f"no ideal bounded-state lift through fanin {maximum_fanin} and "
    f"max|Q| {coefficient_cap}"
  )


def _primitive_truth_table(signal: Signal) -> int:
  arity = len(signal.inputs)
  truth = 0
  for pattern in range(1 << arity):
    values = [((pattern >> bit) & 1) ^ signal.phases[bit]
              for bit in range(arity)]
    if signal.kind == "and":
      output = int(all(values))
    elif signal.kind == "majority":
      output = int(sum(values) >= 2)
    else:
      raise ValueError(f"unsupported primitive kind {signal.kind}")
    truth |= output << pattern
  return truth


def find_nested_two_gate_lift(
    target: int,
    signals: list[Signal],
    rows: int,
    maximum_output_fanin: int,
    coefficient_cap: int,
) -> tuple[Signal, GateCertificate, GateCertificate, int]:
  """Find primitive g1 and ideal g2(old,g1) closing the affine coset."""
  candidates = _gate_candidates(signals, rows)
  # Simple, uncomplemented majority/AND cells first; nested complements and
  # mixed cells remain in the complete tail of this deterministic ordering.
  candidates.sort(key=lambda signal: (
    sum(signal.phases), signal.kind != "majority", signal.name,
  ))
  primitive_cache: dict[tuple[int, int], GateCertificate | None] = {}
  for number, first in enumerate(candidates):
    truth = _primitive_truth_table(first)
    key = (len(first.inputs), truth)
    if key not in primitive_cache:
      primitive_cache[key] = synthesize_ideal_graph(
        len(first.inputs), truth, coefficient_cap,
      )
    first_graph = primitive_cache[key]
    if first_graph is None:
      continue
    augmented = [*signals, first]
    try:
      second, provenance = find_compact_gate(
        target, augmented, rows, maximum_output_fanin, coefficient_cap,
        required_inputs=(len(signals),),
      )
    except ValueError:
      # The first state can instead enter only through its decoder weight.
      # Then the second gate closes target XOR g1 over the old coordinates.
      try:
        second, old_provenance = find_compact_gate(
          target ^ first.column, signals, rows, maximum_output_fanin,
          coefficient_cap,
        )
      except ValueError:
        continue
      provenance = old_provenance | (1 << (len(signals) + 1))
    return first, GateCertificate(
      first.inputs, truth, first_graph.coefficients,
      first_graph.maximum_coefficient,
    ), second, provenance
  raise ValueError(
    f"no nested two-gate lift among {len(candidates)} primitive first cells"
  )


def lift_compact(
    exponent: int,
    offset: int,
    old_signals: list[Signal],
    maximum_fanin: int,
    coefficient_cap: int,
    maximum_new_gates: int = 1,
) -> tuple[int, int, list[Signal], dict]:
  old_rows = 1 << (exponent - 1)
  new_exponent = exponent + 1
  rows = old_rows * 2
  modulus = 1 << new_exponent
  lift_bit = 1 << exponent
  signals = _extend_columns(old_signals, old_rows)
  signals.append(Signal(
    f"x{exponent - 1}", ((1 << old_rows) - 1) << old_rows,
    0, "input",
  ))
  delta_values = []
  for word in range(rows):
    represented = offset + sum(
      signal.weight * ((signal.column >> word) & 1)
      for signal in signals
    )
    target = pow(1 + 2 * word, -1, modulus)
    difference = (target - represented) % modulus
    if difference not in (0, lift_bit):
      raise AssertionError("source identity did not lift by one Boolean bit")
    delta_values.append(difference // lift_bit)
  delta = _column(delta_values)
  first_signal = None
  first_graph = None
  try:
    gate, provenance = find_compact_gate(
      delta, signals, rows, maximum_fanin, coefficient_cap,
    )
  except ValueError as one_gate_error:
    if maximum_new_gates < 2:
      raise one_gate_error
    first_signal, first_graph, gate, provenance = find_nested_two_gate_lift(
      delta, signals, rows, maximum_fanin, coefficient_cap,
    )
    signals.append(first_signal)
  if provenance & 1:
    offset += lift_bit
  updated = []
  for index, signal in enumerate(signals):
    updated.append(Signal(
      signal.name,
      signal.column,
      (signal.weight + (lift_bit if provenance & (1 << (index + 1)) else 0))
      % modulus,
      signal.kind,
      signal.inputs,
      signal.phases,
    ))
  minterms = _minterm_columns(signals, gate.inputs, rows)
  column = 0
  for pattern, minterm in enumerate(minterms):
    if (gate.truth_table >> pattern) & 1:
      column ^= minterm
  name = "gate(" + ",".join(signals[i].name for i in gate.inputs) + ")"
  updated.append(Signal(
    name, column, lift_bit, "truth_gate", gate.inputs,
    tuple((gate.truth_table >> p) & 1 for p in range(1 << len(gate.inputs))),
  ))
  offset %= modulus
  verify(new_exponent, offset, updated)
  state_count = sum(signal.kind != "input" for signal in updated)
  gate_records = []
  if first_signal is not None and first_graph is not None:
    gate_records.append({
      "kind": first_signal.kind,
      "input_indices": list(first_signal.inputs),
      "input_names": [updated[index].name for index in first_signal.inputs],
      "truth_table": first_graph.truth_table,
      "graph_coefficients": list(first_graph.coefficients),
      "graph_maximum_coefficient": first_graph.maximum_coefficient,
    })
  gate_records.append({
    "kind": "truth_gate",
    "input_indices": list(gate.inputs),
    "input_names": [signals[index].name for index in gate.inputs],
    "truth_table": gate.truth_table,
    "graph_coefficients": list(gate.coefficients),
    "graph_maximum_coefficient": gate.maximum_coefficient,
  })
  record = {
    "source_exponent": exponent,
    "exponent": new_exponent,
    "modulus": modulus,
    "new_gates": len(gate_records),
    "gates": gate_records,
    "fanin": len(gate.inputs),
    "input_indices": list(gate.inputs),
    "input_names": [signals[index].name for index in gate.inputs],
    "truth_table": gate.truth_table,
    "graph_coefficients": list(gate.coefficients),
    "graph_maximum_coefficient": gate.maximum_coefficient,
    "signals": len(updated),
    "state_signals": state_count,
    "radix_variables": 2 * (new_exponent - 1) + state_count,
  }
  return new_exponent, offset, updated, record


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-exponent", type=int, default=14)
  parser.add_argument("--maximum-fanin", type=int, default=6)
  parser.add_argument("--coefficient-cap", type=int, default=16)
  parser.add_argument("--maximum-new-gates", type=int, choices=(1, 2), default=2)
  parser.add_argument("--direct-cells-per-lift", type=int)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--optimized-r11-base", action="store_true")
  args = parser.parse_args()
  if not 7 <= args.maximum_exponent <= 18:
    parser.error("require 7 <= maximum exponent <= 18")
  if not 1 <= args.maximum_fanin <= 8:
    parser.error("require 1 <= maximum fanin <= 8")
  exponent, offset, signals = (
    optimized_exponent_eleven_base() if args.optimized_r11_base else _base()
  )
  records = []
  status = "sat"
  message = "verified through requested exponent"
  while exponent < args.maximum_exponent:
    try:
      if args.direct_cells_per_lift is not None:
        from scripts.derive_dyadic_quadratic_gate_lift import lift
        exponent, offset, signals, record = lift(
          exponent, offset, signals, args.direct_cells_per_lift,
        )
      else:
        exponent, offset, signals, record = lift_compact(
          exponent, offset, signals, args.maximum_fanin,
          args.coefficient_cap, args.maximum_new_gates,
        )
      records.append(record)
      print(json.dumps(record), flush=True)
    except ValueError as error:
      status = "not_found"
      message = str(error)
      break
  payload = {
    "format": "cryptoqubo.dyadic-compact-state-lift.v1",
    "status": status,
    "message": message,
    "base_exponent": 11 if args.optimized_r11_base else 7,
    "maximum_requested_exponent": args.maximum_exponent,
    "maximum_fanin": args.maximum_fanin,
    "coefficient_cap": args.coefficient_cap,
    "direct_cells_per_lift": args.direct_cells_per_lift,
    "reached_exponent": exponent,
    "offset": offset,
    "records": records,
    "signals": [asdict(signal) for signal in signals],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": status,
    "reached_exponent": exponent,
    "signals": len(signals),
    "message": message,
  }))


if __name__ == "__main__":
  main()
