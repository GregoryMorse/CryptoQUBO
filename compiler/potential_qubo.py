"""Discover and assemble finite-state telescoping QUBO potentials.

This module turns an ordered functional relation into a stationary transition
system, then synthesizes one quadratic transition tile together with state
potentials.  The local tile is allowed to be negative.  Its reduced cost

``tile(parameter, input, state_in, output, state_out)
   + potential(parameter, state_in)
   - potential(parameter, state_out)``

is nonnegative on every transition.  State potentials therefore telescope
when tile copies are summed.  A counterexample-guided path loop excludes
spurious zero-cost accepting paths.  The resulting finite certificate proves
that every assembled global QUBO is nonnegative and has exactly the requested
projected zero set.

The transition-system extraction itself uses only the truth table and an
ordered block layout.  Internal states are decoded by zero-input continuation,
which recovers ordinary carry states without being told their arithmetic
formula.  Coefficient discovery is currently a small continuous Gurobi LP;
all returned data are rationally reconstructed, scaled to integers, and
verified by exact arithmetic.  Thus Gurobi is outside the trusted certificate.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import (
  _pair_position,
  _predicate_table,
  evaluate_qubo,
  qubo_coefficient_count,
  qubo_features,
)

__all__ = [
  "AssembledPotentialQubo",
  "BlockRelationLayout",
  "LearnedTransitionSystem",
  "TransitionPotentialCertificate",
  "assemble_transition_potential_qubo",
  "discover_block_transition_system",
  "synthesize_transition_potential",
  "verify_transition_potential",
]


def _bits_to_int(bits: Sequence[int | bool]) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


def _little_bits_to_int(bits: Sequence[int | bool]) -> int:
  return sum(int(bit) << index for index, bit in enumerate(bits))


def _little_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> index) & 1 for index in range(width))


def _row_from_index(index: int, width: int) -> tuple[int, ...]:
  return tuple((index >> (width - 1 - bit)) & 1 for bit in range(width))


@dataclass(frozen=True)
class BlockRelationLayout:
  """Ordered coordinates for learning a finite-state relation.

  ``blocks`` are consumed in transition order.  Each item contains
  ``(input_indices, output_indices)``.  Parameter and symbol coordinates keep
  their listed bit order; state and terminal coordinates are least-significant
  first so a binary carry is represented naturally.
  """

  input_count: int
  parameter_indices: tuple[int, ...]
  blocks: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]
  terminal_state_indices: tuple[int, ...]
  state_bits: int
  initial_state: int = 0

  def __post_init__(self) -> None:
    if self.input_count < 1:
      raise ValueError("input_count must be positive")
    if self.state_bits < 1:
      raise ValueError("state_bits must be positive")
    if not self.blocks:
      raise ValueError("at least one transition block is required")
    if not 0 <= self.initial_state < 1 << self.state_bits:
      raise ValueError("initial state is outside the state code")
    input_widths = {len(item[0]) for item in self.blocks}
    output_widths = {len(item[1]) for item in self.blocks}
    if len(input_widths) != 1 or len(output_widths) != 1:
      raise ValueError("every block must use the same symbol widths")
    if not next(iter(input_widths)) or not next(iter(output_widths)):
      raise ValueError("empty transition symbols are unsupported")
    coordinates = list(self.parameter_indices)
    for inputs, outputs in self.blocks:
      coordinates.extend(inputs)
      coordinates.extend(outputs)
    coordinates.extend(self.terminal_state_indices)
    if any(index < 0 or index >= self.input_count for index in coordinates):
      raise ValueError("layout coordinate outside the semantic input")
    if len(set(coordinates)) != len(coordinates):
      raise ValueError("layout coordinates must be disjoint")
    if len(self.terminal_state_indices) != self.state_bits:
      raise ValueError("terminal state must expose exactly state_bits bits")

  @property
  def parameter_bits(self) -> int:
    return len(self.parameter_indices)

  @property
  def symbol_input_bits(self) -> int:
    return len(self.blocks[0][0])

  @property
  def symbol_output_bits(self) -> int:
    return len(self.blocks[0][1])


Transition = tuple[int, int, tuple[int, ...], tuple[int, ...], int]


@dataclass(frozen=True)
class LearnedTransitionSystem:
  """Stationary transition system extracted from a finite truth table."""

  layout: BlockRelationLayout
  transitions: tuple[Transition, ...]
  accepting_states: tuple[tuple[int, ...], ...]
  boundary_states: tuple[tuple[int, ...], ...]
  true_row_states: tuple[tuple[int, tuple[int, ...]], ...]

  @property
  def state_count(self) -> int:
    return 1 << self.layout.state_bits

  @property
  def parameter_count(self) -> int:
    return 1 << self.layout.parameter_bits

  def accepting(self, parameter: int) -> tuple[int, ...]:
    return self.accepting_states[parameter]

  def states_for_true_row(self, row_index: int) -> tuple[int, ...]:
    return dict(self.true_row_states)[row_index]


def discover_block_transition_system(
  predicate: Callable[..., bool] | Sequence[bool],
  layout: BlockRelationLayout,
) -> LearnedTransitionSystem:
  """Learn carry-like states by zero-input continuation.

  For a prefix ending at boundary ``j``, future input symbols are fixed to
  zero.  The first ``state_bits`` future output/terminal bits are the canonical
  state code.  This is exactly binary carry decoding for column arithmetic,
  but the routine never evaluates an arithmetic expression.
  """

  table = _predicate_table(predicate, layout.input_count)
  true_indices = tuple(index for index, value in enumerate(table) if value)
  true_rows = {index: _row_from_index(index, layout.input_count)
               for index in true_indices}
  if not true_rows:
    raise ValueError("an empty relation has no transition system")
  parameter_count = 1 << layout.parameter_bits
  seen_parameters = {
    _bits_to_int(tuple(row[index] for index in layout.parameter_indices))
    for row in true_rows.values()
  }
  if seen_parameters != set(range(parameter_count)):
    raise ValueError("every parameter code must have at least one true row")

  def parameter(row: Sequence[int]) -> int:
    return _bits_to_int(tuple(row[index] for index in layout.parameter_indices))

  def decoded_state(prefix_row: Sequence[int], boundary: int) -> int:
    candidates = []
    for candidate in true_rows.values():
      if parameter(candidate) != parameter(prefix_row):
        continue
      matches = True
      for block in range(boundary):
        inputs, outputs = layout.blocks[block]
        if any(candidate[index] != prefix_row[index]
               for index in inputs + outputs):
          matches = False
          break
      if not matches:
        continue
      for block in range(boundary, len(layout.blocks)):
        inputs, _ = layout.blocks[block]
        if any(candidate[index] for index in inputs):
          matches = False
          break
      if matches:
        candidates.append(candidate)
    if not candidates:
      raise ValueError(
        f"prefix at boundary {boundary} has no zero-input continuation"
      )
    decoded = set()
    for candidate in candidates:
      continuation = []
      for block in range(boundary, len(layout.blocks)):
        continuation.extend(candidate[index]
                            for index in layout.blocks[block][1])
      continuation.extend(candidate[index]
                          for index in layout.terminal_state_indices)
      if len(continuation) < layout.state_bits:
        raise ValueError("continuation is too short to decode the state")
      decoded.add(_little_bits_to_int(continuation[:layout.state_bits]))
    if len(decoded) != 1:
      raise ValueError(
        f"zero-input continuation is not state-deterministic at boundary {boundary}"
      )
    return next(iter(decoded))

  transitions: set[Transition] = set()
  accepting = [set() for _ in range(parameter_count)]
  boundary_sets = [set() for _ in range(len(layout.blocks) + 1)]
  row_states = []
  for row_index, row in true_rows.items():
    states = [layout.initial_state]
    for boundary in range(1, len(layout.blocks)):
      states.append(decoded_state(row, boundary))
    terminal = _little_bits_to_int(
      tuple(row[index] for index in layout.terminal_state_indices)
    )
    states.append(terminal)
    parameter_code = parameter(row)
    for block, (inputs, outputs) in enumerate(layout.blocks):
      transitions.add((
        parameter_code,
        states[block],
        tuple(row[index] for index in inputs),
        tuple(row[index] for index in outputs),
        states[block + 1],
      ))
    accepting[parameter_code].add(terminal)
    for boundary, state in enumerate(states):
      boundary_sets[boundary].add(state)
    row_states.append((row_index, tuple(states)))

  system = LearnedTransitionSystem(
    layout=layout,
    transitions=tuple(sorted(transitions)),
    accepting_states=tuple(tuple(sorted(values)) for values in accepting),
    boundary_states=tuple(tuple(sorted(values)) for values in boundary_sets),
    true_row_states=tuple(sorted(row_states)),
  )

  # The stationary union of learned transitions must recognize the original
  # finite relation exactly.  This catches stage aliases that need a phase bit.
  edge_map: dict[tuple[int, int, tuple[int, ...], tuple[int, ...]], set[int]] = {}
  for p, state_in, symbol_in, symbol_out, state_out in system.transitions:
    edge_map.setdefault((p, state_in, symbol_in, symbol_out), set()).add(state_out)
  for row_index in range(1 << layout.input_count):
    row = _row_from_index(row_index, layout.input_count)
    p = parameter(row)
    states = {layout.initial_state}
    for inputs, outputs in layout.blocks:
      symbol_in = tuple(row[index] for index in inputs)
      symbol_out = tuple(row[index] for index in outputs)
      states = {
        target
        for state in states
        for target in edge_map.get((p, state, symbol_in, symbol_out), ())
      }
    terminal = _little_bits_to_int(
      tuple(row[index] for index in layout.terminal_state_indices)
    )
    recognized = terminal in states and terminal in system.accepting(p)
    if recognized != table[row_index]:
      raise ValueError(
        "the stationary transition union does not recognize the relation; "
        "add a phase coordinate or refine the block layout"
      )
  return system


@dataclass(frozen=True)
class TransitionPotentialCertificate:
  system: LearnedTransitionSystem
  tile_coefficients: tuple[int, ...] | None
  potentials: tuple[tuple[int, ...], ...]
  status: str
  iterations: int
  path_cuts: int
  elapsed: float
  message: str


def _tile_values(
  system: LearnedTransitionSystem,
  parameter: int,
  state_in: int,
  symbol_in: Sequence[int],
  symbol_out: Sequence[int],
  state_out: int,
) -> tuple[int, ...]:
  layout = system.layout
  parameter_bits = tuple(
    (parameter >> (layout.parameter_bits - 1 - index)) & 1
    for index in range(layout.parameter_bits)
  )
  return (
    parameter_bits
    + tuple(symbol_in)
    + _little_bits(state_in, layout.state_bits)
    + tuple(symbol_out)
    + _little_bits(state_out, layout.state_bits)
  )


def _all_edges(system: LearnedTransitionSystem):
  layout = system.layout
  for parameter in range(system.parameter_count):
    for state_in in range(system.state_count):
      for symbol_in in product((0, 1), repeat=layout.symbol_input_bits):
        for symbol_out in product((0, 1), repeat=layout.symbol_output_bits):
          for state_out in range(system.state_count):
            yield (
              parameter, state_in, tuple(symbol_in), tuple(symbol_out), state_out
            )


def _primitive_pair(
  coefficients: Sequence[int], potentials: Sequence[Sequence[int]],
) -> tuple[tuple[int, ...], tuple[tuple[int, ...], ...]]:
  divisor = 0
  for value in coefficients:
    divisor = gcd(divisor, abs(int(value)))
  for row in potentials:
    for value in row:
      divisor = gcd(divisor, abs(int(value)))
  if not divisor:
    raise ValueError("zero transition certificate")
  return (
    tuple(int(value) // divisor for value in coefficients),
    tuple(tuple(int(value) // divisor for value in row) for row in potentials),
  )


def _bad_zero_path(
  system: LearnedTransitionSystem,
  coefficients: Sequence[int],
  potentials: Sequence[Sequence[int]],
) -> tuple[Transition, ...] | None:
  legal = set(system.transitions)
  for parameter in range(system.parameter_count):
    zero_edges: dict[int, list[tuple[Transition, bool]]] = {}
    for edge in _all_edges(system):
      if edge[0] != parameter:
        continue
      _, state_in, symbol_in, symbol_out, state_out = edge
      reduced = (
        evaluate_qubo(
          coefficients,
          _tile_values(
            system, parameter, state_in, symbol_in, symbol_out, state_out
          ),
        )
        + potentials[parameter][state_in]
        - potentials[parameter][state_out]
      )
      if reduced == 0:
        zero_edges.setdefault(state_in, []).append((edge, edge not in legal))
    start = (system.layout.initial_state, False)
    parents: dict[
      tuple[int, bool], tuple[tuple[int, bool], Transition] | None
    ] = {start: None}
    queue = [start]
    for node in queue:
      state, bad = node
      if bad and state in system.accepting(parameter):
        path = []
        cursor = node
        while parents[cursor] is not None:
          previous, edge = parents[cursor]
          path.append(edge)
          cursor = previous
        return tuple(reversed(path))
      for edge, invalid in zero_edges.get(state, ()):
        target = (edge[-1], bad or invalid)
        if target not in parents:
          parents[target] = (node, edge)
          queue.append(target)
  return None


def verify_transition_potential(
  certificate: TransitionPotentialCertificate,
) -> tuple[bool, str]:
  """Verify a telescoping certificate using only exact integer arithmetic."""

  if certificate.status != "sat" or certificate.tile_coefficients is None:
    return False, "the result contains no potential certificate"
  system = certificate.system
  coefficients = certificate.tile_coefficients
  layout = system.layout
  tile_width = (
    layout.parameter_bits + layout.symbol_input_bits + 2 * layout.state_bits
    + layout.symbol_output_bits
  )
  if len(coefficients) != qubo_coefficient_count(tile_width):
    return False, "tile coefficient dimension is incorrect"
  potentials = certificate.potentials
  if len(potentials) != system.parameter_count or any(
    len(row) != system.state_count for row in potentials
  ):
    return False, "potential table dimension is incorrect"
  legal = set(system.transitions)
  for parameter in range(system.parameter_count):
    if potentials[parameter][layout.initial_state] != 0:
      return False, "an initial potential is nonzero"
    accepting = set(system.accepting(parameter))
    for state, value in enumerate(potentials[parameter]):
      if value < 0:
        return False, "a state potential is negative"
      if (state in accepting) != (value == 0):
        return False, "the zero-potential states are not exactly accepting"
  for edge in _all_edges(system):
    parameter, state_in, symbol_in, symbol_out, state_out = edge
    reduced = (
      evaluate_qubo(
        coefficients,
        _tile_values(
          system, parameter, state_in, symbol_in, symbol_out, state_out
        ),
      )
      + potentials[parameter][state_in]
      - potentials[parameter][state_out]
    )
    if reduced < 0:
      return False, "a transition has negative reduced cost"
    if edge in legal and reduced != 0:
      return False, "a legal transition has positive reduced cost"
  if _bad_zero_path(system, coefficients, potentials) is not None:
    return False, "an invalid zero-cost accepting path remains"
  return True, "exact finite telescoping certificate passed"


def synthesize_transition_potential(
  system: LearnedTransitionSystem,
  *,
  time_limit: float | None = None,
  maximum_iterations: int = 1000,
  max_denominator: int = 1_000_000,
  progress: Callable[[str, dict[str, int | float]], None] | None = None,
) -> TransitionPotentialCertificate:
  """Discover a quadratic tile and state potentials by path-cut CEGAR."""

  if maximum_iterations < 1:
    raise ValueError("maximum_iterations must be positive")
  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError as error:  # pragma: no cover - environment dependent
    raise RuntimeError("gurobipy is required for potential discovery") from error
  started = perf_counter()
  layout = system.layout
  tile_width = (
    layout.parameter_bits + layout.symbol_input_bits + 2 * layout.state_bits
    + layout.symbol_output_bits
  )
  coefficient_count = qubo_coefficient_count(tile_width)
  model = gp.Model("transition-potential")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  if time_limit is not None:
    model.Params.TimeLimit = max(0.01, time_limit)
  coefficients = [
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  ]
  absolute = [model.addVar(lb=0, name=f"abs_q_{index}")
              for index in range(coefficient_count)]
  potentials = [[
    model.addVar(lb=0, name=f"p_{parameter}_{state}")
    for state in range(system.state_count)
  ] for parameter in range(system.parameter_count)]
  for value, bound in zip(coefficients, absolute):
    model.addConstr(bound >= value)
    model.addConstr(bound >= -value)
  for parameter in range(system.parameter_count):
    model.addConstr(potentials[parameter][layout.initial_state] == 0)
    accepting = set(system.accepting(parameter))
    for state in range(system.state_count):
      if state in accepting:
        model.addConstr(potentials[parameter][state] == 0)
      else:
        model.addConstr(potentials[parameter][state] >= 1)
  legal = set(system.transitions)
  edge_expressions = {}
  for edge in _all_edges(system):
    parameter, state_in, symbol_in, symbol_out, state_out = edge
    features = qubo_features(_tile_values(
      system, parameter, state_in, symbol_in, symbol_out, state_out
    ))
    expression = gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(features, coefficients) if feature
    ) + potentials[parameter][state_in] - potentials[parameter][state_out]
    edge_expressions[edge] = expression
    model.addConstr(expression >= 0)
    if edge in legal:
      model.addConstr(expression == 0)
  model.setObjective(
    gp.quicksum(absolute)
    + gp.quicksum(value for row in potentials for value in row),
    GRB.MINIMIZE,
  )

  path_cuts = 0
  last_message = ""
  for iteration in range(1, maximum_iterations + 1):
    if time_limit is not None:
      remaining = time_limit - (perf_counter() - started)
      if remaining <= 0:
        break
      model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      return TransitionPotentialCertificate(
        system, None, (), "infeasible", iteration, path_cuts,
        perf_counter() - started,
        "the stationary quadratic-potential ansatz is infeasible",
      )
    if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
      last_message = f"Gurobi stopped with status {model.Status}"
      break

    rational_coefficients = [
      Fraction(value.X).limit_denominator(max_denominator)
      for value in coefficients
    ]
    rational_potentials = [[
      Fraction(value.X).limit_denominator(max_denominator)
      for value in row
    ] for row in potentials]
    denominator = 1
    for value in rational_coefficients:
      denominator = lcm(denominator, value.denominator)
    for row in rational_potentials:
      for value in row:
        denominator = lcm(denominator, value.denominator)
    integer_coefficients = tuple(
      value.numerator * (denominator // value.denominator)
      for value in rational_coefficients
    )
    integer_potentials = tuple(tuple(
      value.numerator * (denominator // value.denominator) for value in row
    ) for row in rational_potentials)
    integer_coefficients, integer_potentials = _primitive_pair(
      integer_coefficients, integer_potentials
    )
    provisional = TransitionPotentialCertificate(
      system, integer_coefficients, integer_potentials, "sat", iteration,
      path_cuts, perf_counter() - started, "provisional",
    )
    valid, exact_message = verify_transition_potential(provisional)
    if valid:
      return TransitionPotentialCertificate(
        system, integer_coefficients, integer_potentials, "sat", iteration,
        path_cuts, perf_counter() - started,
        "discovered by transition path cuts; " + exact_message,
      )
    bad_path = _bad_zero_path(
      system, integer_coefficients, integer_potentials
    )
    if bad_path is None:
      # Rational reconstruction failed an exact inequality rather than path
      # separation.  A tighter denominator usually resolves a numerical basis;
      # report rather than learning an unsound cut.
      last_message = "rational reconstruction failed: " + exact_message
      break
    path_energy = gp.quicksum(
      gp.quicksum(
        feature * coefficient
        for feature, coefficient in zip(
          qubo_features(_tile_values(system, *edge)), coefficients
        ) if feature
      )
      for edge in bad_path
    )
    model.addConstr(path_energy >= 1)
    path_cuts += 1
    if progress is not None:
      progress("potential-path-cut", {
        "elapsed": perf_counter() - started,
        "iteration": iteration,
        "path_cuts": path_cuts,
        "path_length": len(bad_path),
      })
  return TransitionPotentialCertificate(
    system, None, (), "unknown", maximum_iterations, path_cuts,
    perf_counter() - started,
    last_message or "potential discovery reached its bound",
  )


@dataclass(frozen=True)
class AssembledPotentialQubo:
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...]
  boundary_coordinates: tuple[tuple[int | None, ...], ...]
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]


def assemble_transition_potential_qubo(
  certificate: TransitionPotentialCertificate,
) -> AssembledPotentialQubo:
  """Sum a discovered tile over the source layout's finite block sequence."""

  valid, message = verify_transition_potential(certificate)
  if not valid:
    raise ValueError(message)
  assert certificate.tile_coefficients is not None
  system = certificate.system
  layout = system.layout
  boundary_coordinates: list[tuple[int | None, ...]] = []
  boundary_coordinates.append(tuple(None for _ in range(layout.state_bits)))
  next_auxiliary = layout.input_count
  for boundary in range(1, len(layout.blocks)):
    states = system.boundary_states[boundary]
    coordinates = []
    for coordinate in range(layout.state_bits):
      values = {(state >> coordinate) & 1 for state in states}
      if values == {0}:
        coordinates.append(None)
      elif values == {1}:
        raise ValueError(
          "constant-one internal state coordinates are not yet supported"
        )
      else:
        coordinates.append(next_auxiliary)
        next_auxiliary += 1
    boundary_coordinates.append(tuple(coordinates))
  boundary_coordinates.append(tuple(layout.terminal_state_indices))
  auxiliary_count = next_auxiliary - layout.input_count
  variable_count = next_auxiliary
  result = [0] * qubo_coefficient_count(variable_count)

  def add_linear(variable: int | None, coefficient: int) -> None:
    if variable is not None:
      result[1 + variable] += coefficient

  def add_pair(
    first: int | None, second: int | None, coefficient: int
  ) -> None:
    if first is None or second is None:
      return
    if first == second:
      add_linear(first, coefficient)
    else:
      result[_pair_position(
        variable_count, min(first, second), max(first, second)
      )] += coefficient

  tile = certificate.tile_coefficients
  for block, (inputs, outputs) in enumerate(layout.blocks):
    mapping = (
      layout.parameter_indices
      + inputs
      + boundary_coordinates[block]
      + outputs
      + boundary_coordinates[block + 1]
    )
    result[0] += tile[0]
    for local, variable in enumerate(mapping):
      add_linear(variable, tile[1 + local])
    position = 1 + len(mapping)
    for first in range(len(mapping)):
      for second in range(first + 1, len(mapping)):
        add_pair(mapping[first], mapping[second], tile[position])
        position += 1
    if position != len(tile):
      raise AssertionError("tile dimension does not match the block mapping")

  columns = [[] for _ in range(auxiliary_count)]
  state_lookup = dict(system.true_row_states)
  for row_index in range(1 << layout.input_count):
    states = state_lookup.get(row_index)
    for boundary in range(1, len(layout.blocks)):
      for coordinate, variable in enumerate(boundary_coordinates[boundary]):
        if variable is None:
          continue
        value = 0 if states is None else (states[boundary] >> coordinate) & 1
        columns[variable - layout.input_count].append(value)
  return AssembledPotentialQubo(
    layout.input_count,
    auxiliary_count,
    tuple(result),
    tuple(boundary_coordinates),
    tuple(tuple(column) for column in columns),
  )
