"""Beam synthesis for exact-cost generalized Boolean gate circuits.

This is a practical upper-bound search, not a global circuit optimizer. It
uses packed truth-table columns, complemented-wire canonicalization, arbitrary
depth, and explicit DAG reuse. AND plus complemented edges represents both
AND and OR; XOR plus a complemented output represents both XOR and XNOR.

Every expansion is priced by :mod:`compiler.generalized_gate_qubo`, so the
search objective is the actual constructive auxiliary count rather than
ordinary gate count.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from time import perf_counter
from typing import Sequence

from .generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  and_or_gate_auxiliaries,
  xor_gate_auxiliaries,
)


__all__ = [
  "GeneralizedGateSynthesisResult",
  "synthesize_generalized_gate_circuit",
  "truth_columns_from_values",
]


@dataclass(frozen=True)
class _Wire:
  name: str
  column: int
  reference: GateInput


@dataclass(frozen=True)
class _State:
  wires: tuple[_Wire, ...]
  gates: tuple[GeneralizedGate, ...]
  auxiliary_cost: int


@dataclass(frozen=True)
class GeneralizedGateSynthesisResult:
  status: str
  circuit: GeneralizedGateCircuit | None
  explored_states: int
  generated_gates: int
  elapsed: float
  message: str


def truth_columns_from_values(
  values: Sequence[int],
  output_bits: int,
) -> tuple[int, ...]:
  if output_bits < 1:
    raise ValueError("output_bits must be positive")
  return tuple(
    sum(
      ((int(value) >> output) & 1) << row
      for row, value in enumerate(values)
    )
    for output in range(output_bits)
  )


def _input_column(input_count: int, position: int) -> int:
  return sum(
    ((row >> position) & 1) << row
    for row in range(1 << input_count)
  )


def _canonical(column: int, mask: int) -> tuple[int, bool]:
  complement = mask ^ column
  return (
    (column, False) if column <= complement else (complement, True)
  )


def _distance(first: int, second: int) -> int:
  return (first ^ second).bit_count()


def synthesize_generalized_gate_circuit(
  input_count: int,
  target_columns: Sequence[int],
  *,
  max_gates: int = 8,
  max_fanin: int = 6,
  beam_width: int = 256,
  pool_limit: int = 12,
  branch_limit: int = 256,
  time_limit: float | None = None,
  care_mask: int | None = None,
  max_auxiliary_cost: int | None = None,
) -> GeneralizedGateSynthesisResult:
  """Search a reusable arbitrary-depth generalized-gate DAG.

  Target columns use one bit per input row, with row ``x`` stored at bit
  ``x``. The search is exact in its cost accounting but heuristic in topology.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  if not target_columns:
    raise ValueError("at least one target column is required")
  if min(max_gates, max_fanin, beam_width, pool_limit, branch_limit) < 1:
    raise ValueError("search bounds must be positive")
  if max_auxiliary_cost is not None and max_auxiliary_cost < 0:
    raise ValueError("max_auxiliary_cost must be nonnegative")
  rows = 1 << input_count
  full_mask = (1 << rows) - 1
  mask = full_mask if care_mask is None else int(care_mask)
  if mask <= 0 or mask > full_mask:
    raise ValueError("care_mask must be a nonempty subset of input rows")
  raw_targets = tuple(int(column) & mask for column in target_columns)
  if any(int(column) < 0 or int(column) > full_mask for column in target_columns):
    raise ValueError("target column lies outside the truth-table mask")
  target_keys = frozenset(_canonical(column, mask)[0] for column in raw_targets)

  input_names = tuple(f"x{index}" for index in range(input_count))
  wires_by_column: dict[int, _Wire] = {
    0: _Wire("0", 0, GateInput("0"))
  }
  for index, name in enumerate(input_names):
    raw = _input_column(input_count, index) & mask
    column, inverted = _canonical(raw, mask)
    wires_by_column.setdefault(
      column, _Wire(name, column, GateInput(name, inverted))
    )
  initial = _State(tuple(wires_by_column.values()), (), 0)
  started = perf_counter()
  deadline = None if time_limit is None else started + time_limit
  explored = 0
  generated = 0

  def completed(state: _State) -> bool:
    return target_keys.issubset({wire.column for wire in state.wires})

  def finish(state: _State) -> GeneralizedGateSynthesisResult:
    by_column = {wire.column: wire for wire in state.wires}
    bindings = []
    for raw in raw_targets:
      column, inverted = _canonical(raw, mask)
      reference = by_column[column].reference
      bindings.append(GateInput(
        reference.wire, reference.inverted ^ inverted
      ))
    circuit = GeneralizedGateCircuit(
      input_names,
      tuple(f"y{index}" for index in range(len(raw_targets))),
      state.gates,
      tuple(bindings),
    )
    if circuit.cost.total_auxiliaries != state.auxiliary_cost:
      raise AssertionError("incremental and final circuit costs differ")
    return GeneralizedGateSynthesisResult(
      "sat",
      circuit,
      explored,
      generated,
      perf_counter() - started,
      "beam synthesis found and exactly scored a generalized-gate DAG",
    )

  if completed(initial):
    return finish(initial)
  beam = [initial]

  for _depth in range(1, max_gates + 1):
    if deadline is not None and perf_counter() >= deadline:
      break
    candidates: dict[frozenset[int], _State] = {}
    for state in beam:
      if deadline is not None and perf_counter() >= deadline:
        break
      explored += 1
      existing = {wire.column for wire in state.wires}
      missing = tuple(target_keys - existing)

      def wire_rank(wire: _Wire):
        return (
          min((_distance(wire.column, target) for target in missing), default=0),
          0 if wire.name.startswith("x") else 1,
          wire.name,
        )

      pool = tuple(sorted(state.wires, key=wire_rank)[:pool_limit])
      best_gate_for_column = {}
      maximum = min(max_fanin, len(pool))
      for fanin in range(2, maximum + 1):
        if deadline is not None and perf_counter() >= deadline:
          break
        for selected in combinations(pool, fanin):
          if (
            deadline is not None
            and generated & 1023 == 0
            and perf_counter() >= deadline
          ):
            break
          # XOR/XNOR: complemented inputs only toggle the result, already
          # represented by canonical output complementation.
          raw = 0
          for wire in selected:
            raw ^= wire.column
          column, output_inverted = _canonical(raw, mask)
          if column not in (0, *existing):
            gate = GeneralizedGate(
              f"g{len(state.gates)}",
              "xor",
              tuple(wire.reference for wire in selected),
              output_inverted=output_inverted,
            )
            increment = xor_gate_auxiliaries(fanin) + int(
              column not in target_keys
            )
            proposal = (increment, fanin, gate)
            if (
              column not in best_gate_for_column
              or proposal[:2] < best_gate_for_column[column][:2]
            ):
              best_gate_for_column[column] = proposal

          # AND/OR: enumerate literal phases. Output complementation supplies
          # NAND/NOR and De Morgan duals at no additional cost.
          for phases in range(1 << fanin):
            if (
              deadline is not None
              and phases & 255 == 0
              and perf_counter() >= deadline
            ):
              break
            raw = mask
            inputs = []
            for position, wire in enumerate(selected):
              phase = bool(phases & (1 << position))
              raw &= mask ^ wire.column if phase else wire.column
              inputs.append(GateInput(
                wire.reference.wire,
                wire.reference.inverted ^ phase,
              ))
            column, output_inverted = _canonical(raw, mask)
            if column in (0, *existing):
              continue
            gate = GeneralizedGate(
              f"g{len(state.gates)}",
              "and",
              tuple(inputs),
              output_inverted=output_inverted,
            )
            increment = and_or_gate_auxiliaries(fanin) + int(
              column not in target_keys
            )
            proposal = (increment, fanin, gate)
            if (
              column not in best_gate_for_column
              or proposal[:2] < best_gate_for_column[column][:2]
            ):
              best_gate_for_column[column] = proposal

      ranked_gates = sorted(
        best_gate_for_column.items(),
        key=lambda item: (
          item[1][0],
          0 if item[0] in target_keys else 1,
          min(
            (_distance(item[0], target) for target in missing),
            default=0,
          ),
          item[1][1],
          item[0],
        ),
      )[:branch_limit]
      for column, (increment, _fanin, gate) in ranked_gates:
        if (
          max_auxiliary_cost is not None
          and state.auxiliary_cost + increment > max_auxiliary_cost
        ):
          continue
        generated += 1
        new_wire = _Wire(
          gate.output, column, GateInput(gate.output)
        )
        proposed = _State(
          state.wires + (new_wire,),
          state.gates + (gate,),
          state.auxiliary_cost + increment,
        )
        key = frozenset(wire.column for wire in proposed.wires)
        incumbent = candidates.get(key)
        if (
          incumbent is None
          or proposed.auxiliary_cost < incumbent.auxiliary_cost
        ):
          candidates[key] = proposed

    if not candidates:
      break
    complete = [state for state in candidates.values() if completed(state)]
    if complete:
      return finish(min(
        complete,
        key=lambda state: (
          state.auxiliary_cost,
          len(state.gates),
        ),
      ))

    def state_rank(state: _State):
      columns = tuple(wire.column for wire in state.wires)
      missing = tuple(target_keys - set(columns))
      distance = sum(
        min(_distance(column, target) for column in columns)
        for target in missing
      )
      return (
        state.auxiliary_cost + len(missing),
        len(missing),
        distance,
        state.auxiliary_cost,
        len(state.gates),
      )

    beam = sorted(candidates.values(), key=state_rank)[:beam_width]

  return GeneralizedGateSynthesisResult(
    "unknown",
    None,
    explored,
    generated,
    perf_counter() - started,
    "beam synthesis reached its search bound",
  )
