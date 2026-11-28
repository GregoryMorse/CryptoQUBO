"""Phase-specific telescoping QUBOs and automatic one-bit state refinement.

The stationary potential compiler is deliberately strict: one transition tile
must work at every layer.  This module refines that ansatz in two orthogonal
ways.  Each layer receives its own quadratic tile (automatic phase splitting),
and an internal boundary state may be split by an automatically generated
Boolean history/future feature.  A split adds exactly one QUBO auxiliary bit.

All coefficient variables are continuous.  Counterexample paths add linear
cuts, the final solution is reconstructed over the rationals and scaled to
integers, and an exact finite-state verifier is the trusted acceptance test.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import ceil, gcd, lcm, log2
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import (
  _pair_position,
  evaluate_qubo,
  qubo_coefficient_count,
  qubo_features,
)
from .potential_qubo import (
  AssembledPotentialQubo,
  LearnedTransitionSystem,
  _bits_to_int,
  _row_from_index,
)

__all__ = [
  "LayeredPotentialCertificate",
  "LayeredTransitionSystem",
  "RefinementCandidate",
  "assemble_layered_potential_qubo",
  "automatic_refinement_candidates",
  "boundary_refinement_partition",
  "layered_auxiliary_truth_columns",
  "make_layered_transition_system",
  "synthesize_layered_potential",
  "verify_layered_potential",
]


LayerEdge = tuple[int, int, tuple[int, ...], tuple[int, ...], int]


@dataclass(frozen=True)
class LayeredTransitionSystem:
  source: LearnedTransitionSystem
  boundary_widths: tuple[int, ...]
  transitions: tuple[tuple[LayerEdge, ...], ...]
  accepting_states: tuple[tuple[int, ...], ...]
  true_row_codes: tuple[tuple[int, tuple[int, ...]], ...]
  refinement_names: tuple[str, ...] = ()

  @property
  def parameter_count(self) -> int:
    return self.source.parameter_count

  def state_count(self, boundary: int) -> int:
    return 1 << self.boundary_widths[boundary]

  def accepting(self, parameter: int) -> tuple[int, ...]:
    return self.accepting_states[parameter]


@dataclass(frozen=True)
class RefinementCandidate:
  boundary: int
  name: str
  column: tuple[int, ...]
  split_groups: int
  balance: int


def _minimum_width(count: int) -> int:
  if count <= 1:
    return 0
  return ceil(log2(count))


def make_layered_transition_system(
  source: LearnedTransitionSystem,
  refinements: Sequence[RefinementCandidate] = (),
) -> LayeredTransitionSystem:
  """Create phase-specific state codes, optionally splitting boundaries."""

  layout = source.layout
  layer_count = len(layout.blocks)
  by_boundary: dict[int, list[RefinementCandidate]] = {}
  for refinement in refinements:
    if not 1 <= refinement.boundary < layer_count:
      raise ValueError("only internal boundaries may be refined")
    if len(refinement.column) != 1 << layout.input_count:
      raise ValueError("a refinement column has the wrong truth-table length")
    by_boundary.setdefault(refinement.boundary, []).append(refinement)

  base_maps = []
  widths = [0]
  for boundary in range(1, layer_count):
    states = source.boundary_states[boundary]
    mapping = {state: code for code, state in enumerate(states)}
    base_maps.append(mapping)
    widths.append(_minimum_width(len(states)) + len(by_boundary.get(boundary, ())))
  widths.append(layout.state_bits)

  source_rows = dict(source.true_row_states)
  row_codes = []
  for row_index, states in source.true_row_states:
    codes = [0]
    for boundary in range(1, layer_count):
      base_width = _minimum_width(len(source.boundary_states[boundary]))
      code = base_maps[boundary - 1][states[boundary]]
      for offset, refinement in enumerate(by_boundary.get(boundary, ())):
        code |= int(refinement.column[row_index]) << (base_width + offset)
      codes.append(code)
    codes.append(states[-1])
    row_codes.append((row_index, tuple(codes)))

  transitions = [set() for _ in range(layer_count)]
  accepting = [set() for _ in range(source.parameter_count)]
  for row_index, codes in row_codes:
    row = _row_from_index(row_index, layout.input_count)
    parameter = _bits_to_int(tuple(row[index] for index in layout.parameter_indices))
    for layer, (inputs, outputs) in enumerate(layout.blocks):
      transitions[layer].add((
        parameter,
        codes[layer],
        tuple(row[index] for index in inputs),
        tuple(row[index] for index in outputs),
        codes[layer + 1],
      ))
    accepting[parameter].add(codes[-1])

  result = LayeredTransitionSystem(
    source=source,
    boundary_widths=tuple(widths),
    transitions=tuple(tuple(sorted(edges)) for edges in transitions),
    accepting_states=tuple(tuple(sorted(values)) for values in accepting),
    true_row_codes=tuple(sorted(row_codes)),
    refinement_names=tuple(refinement.name for refinement in refinements),
  )

  # Phase-specific recognition must be exact even after a state split.
  edge_maps = []
  for edges in result.transitions:
    mapping: dict[
      tuple[int, int, tuple[int, ...], tuple[int, ...]], set[int]
    ] = {}
    for parameter, state_in, symbol_in, symbol_out, state_out in edges:
      mapping.setdefault(
        (parameter, state_in, symbol_in, symbol_out), set()
      ).add(state_out)
    edge_maps.append(mapping)
  table = {row for row, _ in source.true_row_states}
  for row_index in range(1 << layout.input_count):
    row = _row_from_index(row_index, layout.input_count)
    parameter = _bits_to_int(tuple(row[index] for index in layout.parameter_indices))
    states = {0}
    for layer, (inputs, outputs) in enumerate(layout.blocks):
      symbol_in = tuple(row[index] for index in inputs)
      symbol_out = tuple(row[index] for index in outputs)
      states = {
        target
        for state in states
        for target in edge_maps[layer].get(
          (parameter, state, symbol_in, symbol_out), ()
        )
      }
    terminal = sum(
      row[index] << coordinate
      for coordinate, index in enumerate(layout.terminal_state_indices)
    )
    recognized = terminal in states and terminal in result.accepting(parameter)
    if recognized != (row_index in table):
      raise ValueError("the layered refinement changed the recognized relation")
  return result


def automatic_refinement_candidates(
  source: LearnedTransitionSystem,
  *,
  max_feature_degree: int = 2,
  include_state_features: bool = False,
) -> tuple[RefinementCandidate, ...]:
  """Generate nonredundant one-bit splits from degree-one/two row features."""

  if max_feature_degree not in (1, 2, 3):
    raise ValueError("max_feature_degree must be one, two, or three")
  layout = source.layout
  true_rows = tuple(row for row, _ in source.true_row_states)
  state_lookup = dict(source.true_row_states)
  all_rows = tuple(
    _row_from_index(row, layout.input_count)
    for row in range(1 << layout.input_count)
  )
  feature_columns: list[tuple[str, tuple[int, ...]]] = []
  for index in range(layout.input_count):
    feature_columns.append((
      f"x{index}",
      tuple(row[index] for row in all_rows),
    ))
  if max_feature_degree >= 2:
    for first, second in combinations(range(layout.input_count), 2):
      feature_columns.append((
        f"x{first}^x{second}",
        tuple(row[first] ^ row[second] for row in all_rows),
      ))
      feature_columns.append((
        f"x{first}&x{second}",
        tuple(row[first] & row[second] for row in all_rows),
      ))
  if max_feature_degree >= 3:
    for first, second, third in combinations(range(layout.input_count), 3):
      feature_columns.append((
        f"xor(x{first},x{second},x{third})",
        tuple(row[first] ^ row[second] ^ row[third] for row in all_rows),
      ))
      feature_columns.append((
        f"maj(x{first},x{second},x{third})",
        tuple(int(row[first] + row[second] + row[third] >= 2)
              for row in all_rows),
      ))
      feature_columns.append((
        f"and(x{first},x{second},x{third})",
        tuple(row[first] & row[second] & row[third] for row in all_rows),
      ))
  if include_state_features:
    base = make_layered_transition_system(source)
    state_columns = layered_auxiliary_truth_columns(base)
    primitives = [
      (f"x{index}", tuple(row[index] for row in all_rows))
      for index in range(layout.input_count)
    ] + [
      (f"c{index}", column) for index, column in enumerate(state_columns)
    ]
    first_state = layout.input_count
    for index in range(first_state, len(primitives)):
      feature_columns.append(primitives[index])
    if max_feature_degree >= 2:
      for first, second in combinations(range(len(primitives)), 2):
        if first < first_state and second < first_state:
          continue
        first_name, first_column = primitives[first]
        second_name, second_column = primitives[second]
        feature_columns.append((
          f"{first_name}^{second_name}",
          tuple(a ^ b for a, b in zip(first_column, second_column)),
        ))
        feature_columns.append((
          f"{first_name}&{second_name}",
          tuple(a & b for a, b in zip(first_column, second_column)),
        ))
    if max_feature_degree >= 3:
      for first, second, third in combinations(range(len(primitives)), 3):
        if third < first_state:
          continue
        first_name, first_column = primitives[first]
        second_name, second_column = primitives[second]
        third_name, third_column = primitives[third]
        label = f"{first_name},{second_name},{third_name}"
        feature_columns.append((
          f"xor({label})",
          tuple(a ^ b ^ c for a, b, c in zip(
            first_column, second_column, third_column
          )),
        ))
        feature_columns.append((
          f"maj({label})",
          tuple(int(a + b + c >= 2) for a, b, c in zip(
            first_column, second_column, third_column
          )),
        ))
        feature_columns.append((
          f"and({label})",
          tuple(a & b & c for a, b, c in zip(
            first_column, second_column, third_column
          )),
        ))

  candidates = []
  seen: set[tuple[int, tuple[int, ...]]] = set()
  for boundary in range(1, len(layout.blocks)):
    for name, source_column in feature_columns:
      signature = tuple(source_column[row] for row in true_rows)
      if signature and signature[0]:
        signature = tuple(1 - value for value in signature)
      key = (boundary, signature)
      if key in seen:
        continue
      seen.add(key)
      groups: dict[tuple[int, int], set[int]] = {}
      for row_index, bit in zip(true_rows, signature):
        row = _row_from_index(row_index, layout.input_count)
        parameter = _bits_to_int(
          tuple(row[index] for index in layout.parameter_indices)
        )
        groups.setdefault(
          (parameter, state_lookup[row_index][boundary]), set()
        ).add(bit)
      split_groups = sum(values == {0, 1} for values in groups.values())
      if not split_groups:
        continue
      column = [0] * (1 << layout.input_count)
      for row_index, value in zip(true_rows, signature):
        column[row_index] = value
      ones = sum(signature)
      candidates.append(RefinementCandidate(
        boundary,
        f"boundary{boundary}:{name}",
        tuple(column),
        split_groups,
        min(ones, len(signature) - ones),
      ))
  return tuple(sorted(
    candidates,
    key=lambda candidate: (
      -candidate.split_groups, -candidate.balance,
      candidate.boundary, candidate.name,
    ),
  ))


def boundary_refinement_partition(
  source: LearnedTransitionSystem,
  boundary: int,
) -> tuple[int, ...]:
  """Partition true rows by the history visible at one internal boundary.

  A Boolean refinement of this partition is a legitimate phase-state bit: it
  depends only on the fixed parameters and on symbols consumed before the
  boundary.  False rows receive ``-1`` because witness functions are only
  defined on the relation.
  """

  layout = source.layout
  if not 1 <= boundary < len(layout.blocks):
    raise ValueError("only internal boundaries have refinement histories")
  visible = list(layout.parameter_indices)
  for layer in range(boundary):
    inputs, outputs = layout.blocks[layer]
    visible.extend(inputs)
    visible.extend(outputs)
  labels: dict[tuple[int, ...], int] = {}
  partition = [-1] * (1 << layout.input_count)
  for row_index, _states in source.true_row_states:
    row = _row_from_index(row_index, layout.input_count)
    signature = tuple(row[index] for index in visible)
    if signature not in labels:
      labels[signature] = len(labels)
    partition[row_index] = labels[signature]
  return tuple(partition)


def layered_auxiliary_truth_columns(
  system: LayeredTransitionSystem,
) -> tuple[tuple[int, ...], ...]:
  """Return internal boundary-code bits as complete semantic truth columns."""

  columns = [
    []
    for _ in range(sum(system.boundary_widths[1:-1]))
  ]
  row_codes = dict(system.true_row_codes)
  for row_index in range(1 << system.source.layout.input_count):
    codes = row_codes.get(row_index)
    position = 0
    for boundary in range(1, len(system.boundary_widths) - 1):
      for coordinate in range(system.boundary_widths[boundary]):
        value = 0 if codes is None else (codes[boundary] >> coordinate) & 1
        columns[position].append(value)
        position += 1
  return tuple(tuple(column) for column in columns)


def _parameter_bits(system: LayeredTransitionSystem, parameter: int) -> tuple[int, ...]:
  width = system.source.layout.parameter_bits
  return tuple(
    (parameter >> (width - 1 - index)) & 1 for index in range(width)
  )


def _state_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> index) & 1 for index in range(width))


def _edge_values(
  system: LayeredTransitionSystem, layer: int, edge: LayerEdge
) -> tuple[int, ...]:
  parameter, state_in, symbol_in, symbol_out, state_out = edge
  return (
    _parameter_bits(system, parameter)
    + tuple(symbol_in)
    + _state_bits(state_in, system.boundary_widths[layer])
    + tuple(symbol_out)
    + _state_bits(state_out, system.boundary_widths[layer + 1])
  )


def _all_layer_edges(system: LayeredTransitionSystem, layer: int):
  layout = system.source.layout
  for parameter in range(system.parameter_count):
    for state_in in range(system.state_count(layer)):
      for symbol_in in product((0, 1), repeat=layout.symbol_input_bits):
        for symbol_out in product((0, 1), repeat=layout.symbol_output_bits):
          for state_out in range(system.state_count(layer + 1)):
            yield (
              parameter, state_in, tuple(symbol_in), tuple(symbol_out), state_out
            )


@dataclass(frozen=True)
class LayeredPotentialCertificate:
  system: LayeredTransitionSystem
  tile_coefficients: tuple[tuple[int, ...], ...] | None
  potentials: tuple[tuple[tuple[int, ...], ...], ...]
  status: str
  iterations: int
  path_cuts: int
  elapsed: float
  message: str


def _bad_layered_zero_path(
  system: LayeredTransitionSystem,
  tiles: Sequence[Sequence[int]],
  potentials: Sequence[Sequence[Sequence[int]]],
) -> tuple[tuple[int, LayerEdge], ...] | None:
  legal = tuple(set(edges) for edges in system.transitions)
  for parameter in range(system.parameter_count):
    nodes: dict[tuple[int, bool], tuple[tuple[int, LayerEdge], ...]] = {
      (0, False): ()
    }
    for layer in range(len(system.transitions)):
      next_nodes = {}
      for (state_in, bad), path in nodes.items():
        for edge in _all_layer_edges(system, layer):
          if edge[0] != parameter or edge[1] != state_in:
            continue
          state_out = edge[-1]
          reduced = (
            evaluate_qubo(tiles[layer], _edge_values(system, layer, edge))
            + potentials[layer][parameter][state_in]
            - potentials[layer + 1][parameter][state_out]
          )
          if reduced != 0:
            continue
          target = (state_out, bad or edge not in legal[layer])
          next_nodes.setdefault(target, path + ((layer, edge),))
      nodes = next_nodes
    for (state, bad), path in nodes.items():
      if bad and state in system.accepting(parameter):
        return path
  return None


def verify_layered_potential(
  certificate: LayeredPotentialCertificate,
) -> tuple[bool, str]:
  if certificate.status != "sat" or certificate.tile_coefficients is None:
    return False, "the result contains no layered certificate"
  system = certificate.system
  tiles = certificate.tile_coefficients
  potentials = certificate.potentials
  if len(tiles) != len(system.transitions):
    return False, "tile count does not match the layer count"
  if len(potentials) != len(system.boundary_widths):
    return False, "potential count does not match the boundaries"
  for boundary, table in enumerate(potentials):
    if len(table) != system.parameter_count or any(
      len(row) != system.state_count(boundary) for row in table
    ):
      return False, "a potential table has the wrong dimension"
  for parameter in range(system.parameter_count):
    if potentials[0][parameter][0] != 0:
      return False, "an initial potential is nonzero"
    accepting = set(system.accepting(parameter))
    for state, value in enumerate(potentials[-1][parameter]):
      if value < 0 or ((state in accepting) != (value == 0)):
        return False, "terminal potentials do not expose accepting states"
  for layer, legal_edges in enumerate(system.transitions):
    legal = set(legal_edges)
    expected = qubo_coefficient_count(len(_edge_values(
      system, layer, next(_all_layer_edges(system, layer))
    )))
    if len(tiles[layer]) != expected:
      return False, "a tile has the wrong coefficient dimension"
    for edge in _all_layer_edges(system, layer):
      parameter, state_in, _, _, state_out = edge
      reduced = (
        evaluate_qubo(tiles[layer], _edge_values(system, layer, edge))
        + potentials[layer][parameter][state_in]
        - potentials[layer + 1][parameter][state_out]
      )
      if reduced < 0:
        return False, "a layered transition has negative reduced cost"
      if edge in legal and reduced != 0:
        return False, "a legal layered transition has positive reduced cost"
  if _bad_layered_zero_path(system, tiles, potentials) is not None:
    return False, "an invalid layered zero-cost accepting path remains"
  return True, "exact layered telescoping certificate passed"


def _integer_reconstruction(
  tile_variables, potential_variables, max_denominator: int
):
  tile_values = [[
    Fraction(variable.X).limit_denominator(max_denominator)
    for variable in tile
  ] for tile in tile_variables]
  potential_values = [[[
    Fraction(variable.X).limit_denominator(max_denominator)
    for variable in row
  ] for row in boundary] for boundary in potential_variables]
  denominator = 1
  for tile in tile_values:
    for value in tile:
      denominator = lcm(denominator, value.denominator)
  for boundary in potential_values:
    for row in boundary:
      for value in row:
        denominator = lcm(denominator, value.denominator)
  tiles = tuple(tuple(
    value.numerator * (denominator // value.denominator) for value in tile
  ) for tile in tile_values)
  potentials = tuple(tuple(tuple(
    value.numerator * (denominator // value.denominator) for value in row
  ) for row in boundary) for boundary in potential_values)
  divisor = 0
  for tile in tiles:
    for value in tile:
      divisor = gcd(divisor, abs(value))
  for boundary in potentials:
    for row in boundary:
      for value in row:
        divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero layered certificate")
  return (
    tuple(tuple(value // divisor for value in tile) for tile in tiles),
    tuple(tuple(tuple(value // divisor for value in row) for row in boundary)
          for boundary in potentials),
  )


def synthesize_layered_potential(
  system: LayeredTransitionSystem,
  *,
  time_limit: float | None = None,
  maximum_iterations: int = 1000,
  max_denominator: int = 1_000_000,
  minimize_l1: bool = True,
  progress: Callable[[str, dict[str, int | float]], None] | None = None,
) -> LayeredPotentialCertificate:
  """Synthesize phase-specific tiles and boundary potentials."""

  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError as error:  # pragma: no cover
    raise RuntimeError("gurobipy is required for layered potential discovery") from error
  started = perf_counter()
  model = gp.Model("layered-transition-potential")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  if time_limit is not None:
    model.Params.TimeLimit = max(0.01, time_limit)
  tile_variables = []
  absolute_variables = []
  for layer in range(len(system.transitions)):
    width = len(_edge_values(system, layer, next(_all_layer_edges(system, layer))))
    count = qubo_coefficient_count(width)
    tile = [model.addVar(lb=-GRB.INFINITY, name=f"q_{layer}_{index}")
            for index in range(count)]
    absolute = [model.addVar(lb=0, name=f"aq_{layer}_{index}")
                for index in range(count)]
    for value, bound in zip(tile, absolute):
      model.addConstr(bound >= value)
      model.addConstr(bound >= -value)
    tile_variables.append(tile)
    absolute_variables.extend(absolute)
  potential_variables = []
  potential_absolute = []
  for boundary in range(len(system.boundary_widths)):
    table = []
    for parameter in range(system.parameter_count):
      row = []
      for state in range(system.state_count(boundary)):
        value = model.addVar(lb=-GRB.INFINITY,
                             name=f"p_{boundary}_{parameter}_{state}")
        bound = model.addVar(lb=0, name=f"ap_{boundary}_{parameter}_{state}")
        model.addConstr(bound >= value)
        model.addConstr(bound >= -value)
        row.append(value)
        potential_absolute.append(bound)
      table.append(row)
    potential_variables.append(table)
  for parameter in range(system.parameter_count):
    model.addConstr(potential_variables[0][parameter][0] == 0)
    accepting = set(system.accepting(parameter))
    for state in range(system.state_count(len(system.boundary_widths) - 1)):
      value = potential_variables[-1][parameter][state]
      if state in accepting:
        model.addConstr(value == 0)
      else:
        model.addConstr(value >= 1)

  legal = tuple(set(edges) for edges in system.transitions)
  for layer in range(len(system.transitions)):
    for edge in _all_layer_edges(system, layer):
      parameter, state_in, _, _, state_out = edge
      features = qubo_features(_edge_values(system, layer, edge))
      reduced = gp.quicksum(
        feature * coefficient
        for feature, coefficient in zip(features, tile_variables[layer])
        if feature
      ) + potential_variables[layer][parameter][state_in] \
        - potential_variables[layer + 1][parameter][state_out]
      model.addConstr(reduced >= 0)
      if edge in legal[layer]:
        model.addConstr(reduced == 0)
  if minimize_l1:
    model.setObjective(
      gp.quicksum(absolute_variables) + gp.quicksum(potential_absolute),
      GRB.MINIMIZE,
    )
  else:
    # Structural probes need only a point in the exposure cone.  Optimizing
    # thousands of absolute-value epigraph variables can dominate the solve
    # even when feasibility is easy.  A simplex basic feasible solution is
    # still rationally reconstructed and exactly verified below.
    model.setObjective(0.0, GRB.MINIMIZE)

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
      return LayeredPotentialCertificate(
        system, None, (), "infeasible", iteration, path_cuts,
        perf_counter() - started,
        "the phase-specific quadratic-potential ansatz is infeasible",
      )
    if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
      last_message = f"Gurobi stopped with status {model.Status}"
      break
    tiles, potentials = _integer_reconstruction(
      tile_variables, potential_variables, max_denominator
    )
    provisional = LayeredPotentialCertificate(
      system, tiles, potentials, "sat", iteration, path_cuts,
      perf_counter() - started, "provisional",
    )
    valid, exact_message = verify_layered_potential(provisional)
    if valid:
      return LayeredPotentialCertificate(
        system, tiles, potentials, "sat", iteration, path_cuts,
        perf_counter() - started,
        "discovered by phase-specific path cuts; " + exact_message,
      )
    bad_path = _bad_layered_zero_path(system, tiles, potentials)
    if bad_path is None:
      last_message = "rational reconstruction failed: " + exact_message
      break
    path_energy = gp.quicksum(
      gp.quicksum(
        feature * coefficient
        for feature, coefficient in zip(
          qubo_features(_edge_values(system, layer, edge)),
          tile_variables[layer],
        ) if feature
      )
      for layer, edge in bad_path
    )
    model.addConstr(path_energy >= 1)
    path_cuts += 1
    if progress is not None:
      progress("layered-path-cut", {
        "elapsed": perf_counter() - started,
        "iteration": iteration,
        "path_cuts": path_cuts,
      })
  return LayeredPotentialCertificate(
    system, None, (), "unknown", maximum_iterations, path_cuts,
    perf_counter() - started,
    last_message or "layered potential discovery reached its bound",
  )


def assemble_layered_potential_qubo(
  certificate: LayeredPotentialCertificate,
) -> AssembledPotentialQubo:
  valid, message = verify_layered_potential(certificate)
  if not valid:
    raise ValueError(message)
  assert certificate.tile_coefficients is not None
  system = certificate.system
  layout = system.source.layout
  next_auxiliary = layout.input_count
  boundary_coordinates: list[tuple[int | None, ...]] = [()]
  for boundary in range(1, len(layout.blocks)):
    coordinates = tuple(
      next_auxiliary + offset
      for offset in range(system.boundary_widths[boundary])
    )
    next_auxiliary += len(coordinates)
    boundary_coordinates.append(coordinates)
  boundary_coordinates.append(tuple(layout.terminal_state_indices))
  variable_count = next_auxiliary
  result = [0] * qubo_coefficient_count(variable_count)

  def add_linear(variable: int, coefficient: int) -> None:
    result[1 + variable] += coefficient

  def add_pair(first: int, second: int, coefficient: int) -> None:
    if first == second:
      add_linear(first, coefficient)
    else:
      result[_pair_position(
        variable_count, min(first, second), max(first, second)
      )] += coefficient

  for layer, tile in enumerate(certificate.tile_coefficients):
    inputs, outputs = layout.blocks[layer]
    mapping = (
      layout.parameter_indices + inputs + boundary_coordinates[layer]
      + outputs + boundary_coordinates[layer + 1]
    )
    result[0] += tile[0]
    for local, variable in enumerate(mapping):
      add_linear(variable, tile[1 + local])
    position = 1 + len(mapping)
    for first in range(len(mapping)):
      for second in range(first + 1, len(mapping)):
        add_pair(mapping[first], mapping[second], tile[position])
        position += 1
  auxiliary_count = variable_count - layout.input_count
  row_codes = dict(system.true_row_codes)
  columns = [[] for _ in range(auxiliary_count)]
  for row_index in range(1 << layout.input_count):
    codes = row_codes.get(row_index)
    for boundary in range(1, len(layout.blocks)):
      for coordinate, variable in enumerate(boundary_coordinates[boundary]):
        value = 0 if codes is None else (codes[boundary] >> coordinate) & 1
        columns[variable - layout.input_count].append(value)
  return AssembledPotentialQubo(
    layout.input_count,
    auxiliary_count,
    tuple(result),
    tuple(boundary_coordinates),
    tuple(tuple(column) for column in columns),
  )
