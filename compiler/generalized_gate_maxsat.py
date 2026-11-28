"""Weighted-MaxSAT selection of reusable exact-cost generalized-gate DAGs.

Candidate truth columns and their acyclic generalized-gate producers are
generated layer by layer. Weighted MaxSAT then chooses a closed subgraph:
every retained internal signal costs one physical variable and every selected
gate costs its constructive logarithmic quadratization width. Target signals
and primary inputs have zero wire cost.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from time import perf_counter
from typing import Sequence

from pysat.examples.rc2 import RC2
from pysat.card import CardEnc, EncType
from pysat.formula import WCNF

from .generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  and_or_gate_auxiliaries,
  xor_gate_auxiliaries,
)
from .generalized_gate_synthesis import GeneralizedGateSynthesisResult


__all__ = ["synthesize_generalized_gate_circuit_maxsat"]


@dataclass(frozen=True)
class _Signal:
  column: int
  depth: int
  primary_reference: GateInput | None = None


@dataclass(frozen=True)
class _Candidate:
  output: int
  operation: str
  inputs: tuple[tuple[int, bool], ...]
  output_inverted: bool
  local_cost: int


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


def synthesize_generalized_gate_circuit_maxsat(
  input_count: int,
  target_columns: Sequence[int],
  *,
  max_depth: int = 6,
  max_fanin: int = 6,
  source_pool_limit: int = 18,
  signals_per_layer: int = 128,
  candidates_per_signal: int = 6,
  generation_time_limit: float | None = 60,
  care_mask: int | None = None,
  max_auxiliary_cost: int | None = None,
  allowed_output_patterns: Sequence[Sequence[int]] | None = None,
) -> GeneralizedGateSynthesisResult:
  """Generate a layered gate pool and select its minimum-cost closed DAG.

  When ``allowed_output_patterns`` is supplied, target columns are guidance
  and guaranteed seed circuits rather than fixed outputs. MaxSAT jointly
  selects one reachable truth signal (or complement) per semantic output and
  enforces that every cared row forms one of its allowed output words.
  """

  if input_count < 1 or not target_columns:
    raise ValueError("positive input_count and target columns are required")
  if min(
    max_depth, max_fanin, source_pool_limit, signals_per_layer,
    candidates_per_signal,
  ) < 1:
    raise ValueError("all pool bounds must be positive")
  if max_auxiliary_cost is not None and max_auxiliary_cost < 0:
    raise ValueError("max_auxiliary_cost must be nonnegative")

  rows = 1 << input_count
  full_mask = (1 << rows) - 1
  mask = full_mask if care_mask is None else int(care_mask)
  if mask <= 0 or mask > full_mask:
    raise ValueError("care_mask must be a nonempty truth-table subset")
  raw_targets = tuple(int(column) & mask for column in target_columns)
  target_pairs = tuple(_canonical(column, mask) for column in raw_targets)
  target_keys = frozenset(column for column, _phase in target_pairs)
  relational = allowed_output_patterns is not None
  allowed = None
  if relational:
    if len(allowed_output_patterns) != rows:
      raise ValueError("allowed_output_patterns needs one entry per row")
    output_limit = 1 << len(raw_targets)
    allowed = tuple(frozenset(map(int, patterns)) for patterns in allowed_output_patterns)
    for row, patterns in enumerate(allowed):
      if mask & (1 << row):
        if not patterns:
          raise ValueError("every cared row needs an allowed output pattern")
        if min(patterns) < 0 or max(patterns) >= output_limit:
          raise ValueError("an allowed output pattern has the wrong width")
  input_names = tuple(f"x{index}" for index in range(input_count))

  signals: dict[int, _Signal] = {
    0: _Signal(0, 0, GateInput("0"))
  }
  for index, name in enumerate(input_names):
    column, inverted = _canonical(
      _input_column(input_count, index) & mask, mask
    )
    signals.setdefault(
      column, _Signal(column, 0, GateInput(name, inverted))
    )
  producers: dict[int, list[_Candidate]] = {}
  started = perf_counter()
  deadline = (
    None if generation_time_limit is None
    else started + generation_time_limit
  )
  generated = 0

  def add_seed_candidate(depth: int, candidate: _Candidate) -> None:
    current = signals.get(candidate.output)
    if current is None:
      signals[candidate.output] = _Signal(candidate.output, depth)
    elif current.depth < depth:
      return
    producers.setdefault(candidate.output, []).append(candidate)

  # Espresso is deliberately only a seed: it guarantees that each target has
  # at least one complete two-level producer. MaxSAT and the generated
  # multi-level pool remain responsible for the actual weighted optimization.
  from .modular_logic_synthesis import _espresso_outputs

  output_values = []
  for row in range(rows):
    if not (mask & (1 << row)):
      output_values.append(None)
      continue
    output_values.append(sum(
      ((column >> row) & 1) << output
      for output, column in enumerate(raw_targets)
    ))
  for target_index, target in enumerate(raw_targets):
    for polarity in (False, True):
      bit_values = tuple(
        None if value is None
        else ((value >> target_index) & 1)
        for value in output_values
      )
      cubes = _espresso_outputs(
        input_count, 1, bit_values, (polarity,)
      )[0]
      cube_signals = []
      expression = 0
      for cube in cubes:
        raw = mask
        candidate_inputs = []
        for literal in cube.literals:
          input_index = abs(literal) - 1
          input_column, canonical_inverted = _canonical(
            _input_column(input_count, input_index) & mask, mask
          )
          literal_inverted = literal < 0
          phase = canonical_inverted ^ literal_inverted
          raw &= mask ^ input_column if phase else input_column
          candidate_inputs.append((input_column, phase))
        expression |= raw
        cube_column, cube_output_inverted = _canonical(raw, mask)
        cube_signals.append((cube_column, cube_output_inverted))
        if len(candidate_inputs) >= 2 and cube_column not in signals:
          add_seed_candidate(1, _Candidate(
            cube_column,
            "and",
            tuple(candidate_inputs),
            cube_output_inverted,
            and_or_gate_auxiliaries(len(candidate_inputs)),
          ))

      expression_column, expression_inverted = _canonical(
        expression, mask
      )
      expected_column, _expected_inverted = _canonical(target, mask)
      if expression_column != expected_column:
        raise AssertionError("Espresso seed has the wrong truth column")
      if expression_column in signals:
        continue
      if len(cube_signals) == 1:
        # The cube producer already creates this canonical truth column.
        continue
      if len(cube_signals) >= 2:
        # OR(cubes) == NOT(AND(NOT(cubes))). The candidate stores the
        # canonical output column, so fold both complements into its phases.
        inputs = tuple(
          (column, inverted ^ True)
          for column, inverted in cube_signals
        )
        raw_and = mask
        for column, inverted in inputs:
          raw_and &= mask ^ column if inverted else column
        output, output_inverted = _canonical(raw_and, mask)
        if output != expression_column:
          raise AssertionError("Espresso OR seed canonicalization failed")
        add_seed_candidate(2, _Candidate(
          output,
          "and",
          inputs,
          output_inverted,
          and_or_gate_auxiliaries(len(inputs)),
        ))

  def expired() -> bool:
    return deadline is not None and perf_counter() >= deadline

  def signal_rank(signal: _Signal) -> tuple:
    return (
      0 if signal.column in target_keys else 1,
      min(
        _distance(signal.column, target) for target in target_keys
      ),
      signal.depth,
      signal.column,
    )

  for depth in range(1, max_depth + 1):
    if expired():
      break
    earlier = tuple(
      signal for signal in signals.values() if signal.depth < depth
    )
    primaries = tuple(
      signal for signal in earlier if signal.primary_reference is not None
    )
    ranked = tuple(sorted(earlier, key=signal_rank))
    pool_by_column = {
      signal.column: signal
      for signal in (*primaries, *ranked[:source_pool_limit])
    }
    pool = tuple(pool_by_column.values())
    proposed: dict[int, list[_Candidate]] = {}
    maximum = min(max_fanin, len(pool))

    def retain(candidate: _Candidate) -> None:
      nonlocal generated
      generated += 1
      bucket = proposed.setdefault(candidate.output, [])
      key = (
        candidate.local_cost,
        len(candidate.inputs),
        candidate.operation,
        candidate.inputs,
        candidate.output_inverted,
      )
      if any(
        key == (
          old.local_cost,
          len(old.inputs),
          old.operation,
          old.inputs,
          old.output_inverted,
        )
        for old in bucket
      ):
        return
      bucket.append(candidate)
      bucket.sort(key=lambda item: (
        item.local_cost,
        len(item.inputs),
        item.operation,
        item.inputs,
        item.output_inverted,
      ))
      del bucket[candidates_per_signal:]

    for fanin in range(2, maximum + 1):
      if expired():
        break
      for selected in combinations(pool, fanin):
        if generated & 2047 == 0 and expired():
          break
        if max(signal.depth for signal in selected) != depth - 1:
          continue
        input_columns = tuple(signal.column for signal in selected)

        raw = 0
        for column in input_columns:
          raw ^= column
        output, output_inverted = _canonical(raw, mask)
        if output not in signals or signals[output].depth == depth:
          if output != 0:
            retain(_Candidate(
              output,
              "xor",
              tuple((column, False) for column in input_columns),
              output_inverted,
              xor_gate_auxiliaries(fanin),
            ))

        for phases in range(1 << fanin):
          if phases & 255 == 0 and expired():
            break
          raw = mask
          inputs = []
          for position, column in enumerate(input_columns):
            inverted = bool(phases & (1 << position))
            raw &= mask ^ column if inverted else column
            inputs.append((column, inverted))
          output, output_inverted = _canonical(raw, mask)
          if output == 0:
            continue
          if output not in signals or signals[output].depth == depth:
            retain(_Candidate(
              output,
              "and",
              tuple(inputs),
              output_inverted,
              and_or_gate_auxiliaries(fanin),
            ))

    new_columns = tuple(
      column for column in proposed if column not in signals
    )
    ranked_new = sorted(
      new_columns,
      key=lambda column: (
        0 if column in target_keys else 1,
        min(_distance(column, target) for target in target_keys),
        min(item.local_cost for item in proposed[column]),
        column,
      ),
    )[:signals_per_layer]
    retained = set(ranked_new)
    retained.update(
      column for column in proposed
      if column in signals and signals[column].depth == depth
    )
    for column in retained:
      signals.setdefault(column, _Signal(column, depth))
      producers.setdefault(column, []).extend(proposed[column])

    if target_keys.issubset(signals):
      # Continue generating deeper shared alternatives, unless the pool is
      # already nearly at its deadline.
      if expired():
        break

  if not target_keys.issubset(signals):
    return GeneralizedGateSynthesisResult(
      "unknown",
      None,
      len(signals),
      generated,
      perf_counter() - started,
      "candidate generation did not reach every target truth column",
    )

  wcnf = WCNF()
  next_variable = 1
  signal_variables = {}
  for column in sorted(signals):
    signal_variables[column] = next_variable
    next_variable += 1
  candidate_variables = {}
  all_candidates = []
  for column in sorted(producers):
    for candidate in producers[column]:
      candidate_variables[len(all_candidates)] = next_variable
      next_variable += 1
      all_candidates.append(candidate)

  primary_keys = {
    column for column, signal in signals.items()
    if signal.primary_reference is not None
  }
  fixed_target_keys = frozenset() if relational else target_keys
  for column in primary_keys | fixed_target_keys:
    wcnf.append([signal_variables[column]])

  candidates_by_output: dict[int, list[int]] = {}
  for index, candidate in enumerate(all_candidates):
    gate_variable = candidate_variables[index]
    output_variable = signal_variables[candidate.output]
    candidates_by_output.setdefault(candidate.output, []).append(
      gate_variable
    )
    wcnf.append([-gate_variable, output_variable])
    for input_column, _inverted in candidate.inputs:
      wcnf.append([-gate_variable, signal_variables[input_column]])
    if candidate.local_cost:
      wcnf.append([-gate_variable], weight=candidate.local_cost)

  binding_variables: dict[tuple[int, int, bool], int] = {}
  bindings_by_signal: dict[int, list[int]] = {}
  row_output_variables: dict[tuple[int, int], int] = {}
  if relational:
    for output in range(len(raw_targets)):
      choices = []
      for column in sorted(signals):
        for inverted in (False, True):
          variable = next_variable
          next_variable += 1
          binding_variables[(output, column, inverted)] = variable
          bindings_by_signal.setdefault(column, []).append(variable)
          choices.append(variable)
          wcnf.append([-variable, signal_variables[column]])
      cardinality = CardEnc.equals(
        choices,
        bound=1,
        top_id=next_variable - 1,
        encoding=EncType.seqcounter,
      )
      next_variable = cardinality.nv + 1
      wcnf.extend(cardinality.clauses)

    for output in range(len(raw_targets)):
      for row in range(rows):
        variable = next_variable
        next_variable += 1
        row_output_variables[(output, row)] = variable
    for (output, column, inverted), binding in binding_variables.items():
      for row in range(rows):
        value = ((column >> row) & 1) ^ int(inverted)
        output_variable = row_output_variables[(output, row)]
        wcnf.append([
          -binding, output_variable if value else -output_variable
        ])
    for row, patterns in enumerate(allowed):
      if not (mask & (1 << row)):
        continue
      for pattern in range(1 << len(raw_targets)):
        if pattern in patterns:
          continue
        wcnf.append([
          (
            -row_output_variables[(output, row)]
            if pattern & (1 << output)
            else row_output_variables[(output, row)]
          )
          for output in range(len(raw_targets))
        ])

  for column, signal in signals.items():
    if column in primary_keys:
      continue
    choices = candidates_by_output.get(column, ())
    if not choices:
      wcnf.append([-signal_variables[column]])
      continue
    wcnf.append([-signal_variables[column], *choices])
    if relational:
      # An active signal is an internal physical variable unless at least one
      # semantic output aliases it.
      wcnf.append(
        [-signal_variables[column], *bindings_by_signal.get(column, ())],
        weight=1,
      )
    elif column not in target_keys:
      wcnf.append([-signal_variables[column]], weight=1)

  with RC2(wcnf, adapt=True, exhaust=True, incr=False) as solver:
    model = solver.compute()
    optimum = solver.cost
  if model is None or (
    max_auxiliary_cost is not None and optimum > max_auxiliary_cost
  ):
    return GeneralizedGateSynthesisResult(
      "unknown",
      None,
      len(signals),
      generated,
      perf_counter() - started,
      (
        f"candidate MaxSAT optimum {optimum} exceeds auxiliary budget "
        f"{max_auxiliary_cost}"
        if model is not None else "candidate MaxSAT instance is infeasible"
      ),
    )

  selected = set(literal for literal in model if literal > 0)
  selected_producer = {}
  for index, candidate in enumerate(all_candidates):
    if candidate_variables[index] in selected:
      selected_producer.setdefault(candidate.output, candidate)

  if relational:
    selected_bindings = []
    for output in range(len(raw_targets)):
      choices = [
        (column, inverted)
        for (candidate_output, column, inverted), variable
        in binding_variables.items()
        if candidate_output == output and variable in selected
      ]
      if len(choices) != 1:
        raise AssertionError("MaxSAT did not select exactly one output signal")
      selected_bindings.append(choices[0])
    required = {column for column, _inverted in selected_bindings}
  else:
    selected_bindings = list(target_pairs)
    required = set(target_keys)
  stack = list(required)
  while stack:
    column = stack.pop()
    if column in primary_keys:
      continue
    candidate = selected_producer.get(column)
    if candidate is None:
      raise AssertionError("active nonprimary signal has no producer")
    for input_column, _inverted in candidate.inputs:
      if input_column not in required:
        required.add(input_column)
        stack.append(input_column)

  wire_names = {}
  gates = []
  for signal in sorted(
    (signals[column] for column in required if column not in primary_keys),
    key=lambda item: (item.depth, item.column),
  ):
    candidate = selected_producer[signal.column]
    inputs = []
    for input_column, inverted in candidate.inputs:
      source = signals[input_column]
      if source.primary_reference is not None:
        reference = source.primary_reference
        inputs.append(GateInput(
          reference.wire, reference.inverted ^ inverted
        ))
      else:
        inputs.append(GateInput(wire_names[input_column], inverted))
    output = f"g{len(gates)}"
    wire_names[signal.column] = output
    gates.append(GeneralizedGate(
      output,
      candidate.operation,
      tuple(inputs),
      candidate.output_inverted,
    ))

  bindings = []
  for target, inverted in selected_bindings:
    signal = signals[target]
    if signal.primary_reference is not None:
      reference = signal.primary_reference
      bindings.append(GateInput(
        reference.wire, reference.inverted ^ inverted
      ))
    else:
      bindings.append(GateInput(wire_names[target], inverted))
  circuit = GeneralizedGateCircuit(
    input_names,
    tuple(f"y{index}" for index in range(len(raw_targets))),
    tuple(gates),
    tuple(bindings),
  )
  if circuit.cost.total_auxiliaries != optimum:
    raise AssertionError(
      "MaxSAT objective and reconstructed circuit cost disagree"
    )
  return GeneralizedGateSynthesisResult(
    "sat",
    circuit,
    len(signals),
    generated,
    perf_counter() - started,
    "weighted MaxSAT selected the minimum-cost generated gate subgraph",
  )
