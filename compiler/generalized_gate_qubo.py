"""Exact auxiliary accounting for reusable generalized Boolean circuits.

The circuit basis is:

* complemented wires (NOT is free),
* multi-input AND and OR,
* multi-input XOR and XNOR.

Every gate has an explicit output wire. A nonsemantic gate output is itself a
physical auxiliary; a gate whose output aliases a semantic output does not pay
that wire cost. The compiler uses the following constructive local widths,
evaluated exactly as integer floor/ceiling logarithms:

``AND/OR(r) = ceil(log2(r)) - 1``
``XOR/XNOR(r) = floor(log2(r))``

for fan-in ``r >= 2``. Independent nonnegative gate penalties compose by
addition, so these counts give a solver-free ideal-QUBO construction for the
whole circuit. “Exact” below means exact scoring under this specified gate
library; it does not claim that the logarithmic construction is a universal
lower bound among every possible unrestricted quadratization.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence


__all__ = [
  "CompiledGeneralizedGateQubo",
  "CircuitAuxiliaryCost",
  "GateInput",
  "GeneralizedGate",
  "GeneralizedGateCircuit",
  "and_or_gate_auxiliaries",
  "compile_generalized_gate_qubo",
  "fix_compiled_qubo_variables",
  "xor_gate_auxiliaries",
]


def and_or_gate_auxiliaries(fanin: int) -> int:
  """Constructive additional width for an explicit-output AND/OR gate."""

  if fanin < 2:
    raise ValueError("a generalized gate must have fan-in at least two")
  return (fanin - 1).bit_length() - 1


def xor_gate_auxiliaries(fanin: int) -> int:
  """Constructive quotient width for an explicit-output XOR/XNOR gate."""

  if fanin < 2:
    raise ValueError("a generalized gate must have fan-in at least two")
  return fanin.bit_length() - 1


@dataclass(frozen=True, order=True)
class GateInput:
  wire: str
  inverted: bool = False


@dataclass(frozen=True)
class GeneralizedGate:
  output: str
  operation: str
  inputs: tuple[GateInput, ...]
  output_inverted: bool = False
  auxiliary_outputs: tuple[str, ...] = ()

  def __post_init__(self) -> None:
    operation = self.operation.lower()
    if operation not in ("and", "or", "xor", "xnor"):
      raise ValueError(f"unsupported generalized gate {self.operation!r}")
    object.__setattr__(self, "operation", operation)
    if len(self.inputs) < 2:
      raise ValueError("a generalized gate needs at least two inputs")
    if len({item.wire for item in self.inputs}) != len(self.inputs):
      raise ValueError("duplicate gate inputs must be simplified first")
    if self.auxiliary_outputs:
      if self.operation not in ("xor", "xnor"):
        raise ValueError("only XOR/XNOR quotient bits can be exposed")
      if len(self.auxiliary_outputs) > self.local_quadratization_auxiliaries:
        raise ValueError("too many exposed quotient outputs")
      if len(set(self.auxiliary_outputs)) != len(self.auxiliary_outputs):
        raise ValueError("exposed quotient outputs must be unique")

  @property
  def local_quadratization_auxiliaries(self) -> int:
    if self.operation in ("and", "or"):
      return and_or_gate_auxiliaries(len(self.inputs))
    return xor_gate_auxiliaries(len(self.inputs))


@dataclass(frozen=True)
class CircuitAuxiliaryCost:
  internal_gate_outputs: int
  gate_quadratization_auxiliaries: int
  total_auxiliaries: int
  and_or_gates: int
  xor_xnor_gates: int
  maximum_fanin: int

  @property
  def lexicographic_key(self) -> tuple[int, ...]:
    return (
      self.total_auxiliaries,
      self.gate_quadratization_auxiliaries,
      self.internal_gate_outputs,
      self.and_or_gates + self.xor_xnor_gates,
      self.maximum_fanin,
    )


@dataclass(frozen=True)
class CompiledGeneralizedGateQubo:
  """Sparse ideal QUBO obtained by composing generalized-gate penalties."""

  variables: tuple[str, ...]
  semantic_variables: int
  auxiliary_variables: int
  offset: int
  linear: tuple[int, ...]
  quadratic: tuple[tuple[int, int, int], ...]

  def energy(self, assignment: Mapping[str, int | bool] | Sequence[int | bool]) -> int:
    if isinstance(assignment, Mapping):
      values = tuple(int(bool(assignment[name])) for name in self.variables)
    else:
      if len(assignment) != len(self.variables):
        raise ValueError("QUBO assignment has the wrong width")
      values = tuple(map(lambda value: int(bool(value)), assignment))
    return (
      self.offset
      + sum(coefficient * value for coefficient, value in zip(self.linear, values))
      + sum(
        coefficient * values[first] * values[second]
        for first, second, coefficient in self.quadratic
      )
    )


def fix_compiled_qubo_variables(
  qubo: CompiledGeneralizedGateQubo,
  fixed: Mapping[str, int | bool],
) -> CompiledGeneralizedGateQubo:
  """Substitute fixed Boolean variables into a compiled sparse QUBO."""

  assignments = {name: int(bool(value)) for name, value in fixed.items()}
  unknown = set(assignments) - set(qubo.variables)
  if unknown:
    raise ValueError(f"cannot fix unknown QUBO variables {sorted(unknown)!r}")
  semantic_names = set(qubo.variables[:qubo.semantic_variables])
  if any(name not in semantic_names for name in assignments):
    raise ValueError("only semantic variables may be fixed")

  retained = tuple(
    name for name in qubo.variables if name not in assignments
  )
  old_position = {name: index for index, name in enumerate(qubo.variables)}
  new_position = {name: index for index, name in enumerate(retained)}
  offset = qubo.offset
  linear_by_name = {
    name: qubo.linear[index]
    for index, name in enumerate(qubo.variables)
    if name not in assignments
  }
  for name, value in assignments.items():
    offset += qubo.linear[old_position[name]] * value
  quadratic = {}
  for first, second, coefficient in qubo.quadratic:
    first_name, second_name = qubo.variables[first], qubo.variables[second]
    first_fixed = first_name in assignments
    second_fixed = second_name in assignments
    if first_fixed and second_fixed:
      offset += (
        coefficient * assignments[first_name] * assignments[second_name]
      )
    elif first_fixed:
      linear_by_name[second_name] += coefficient * assignments[first_name]
    elif second_fixed:
      linear_by_name[first_name] += coefficient * assignments[second_name]
    else:
      pair = (new_position[first_name], new_position[second_name])
      quadratic[pair] = quadratic.get(pair, 0) + coefficient
  return CompiledGeneralizedGateQubo(
    retained,
    qubo.semantic_variables - len(assignments),
    qubo.auxiliary_variables,
    offset,
    tuple(linear_by_name[name] for name in retained),
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(quadratic.items())
      if coefficient
    ),
  )


@dataclass(frozen=True)
class GeneralizedGateCircuit:
  semantic_inputs: tuple[str, ...]
  semantic_outputs: tuple[str, ...]
  gates: tuple[GeneralizedGate, ...]
  output_bindings: tuple[GateInput, ...]

  def __post_init__(self) -> None:
    if len(set(self.semantic_inputs)) != len(self.semantic_inputs):
      raise ValueError("semantic input names must be unique")
    if len(set(self.semantic_outputs)) != len(self.semantic_outputs):
      raise ValueError("semantic output names must be unique")
    if set(self.semantic_inputs) & set(self.semantic_outputs):
      raise ValueError("semantic input and output names must be disjoint")
    if len(self.output_bindings) != len(self.semantic_outputs):
      raise ValueError("every semantic output needs one binding")
    if {"0", "1"} & (
      set(self.semantic_inputs) | set(self.semantic_outputs)
    ):
      raise ValueError("'0' and '1' are reserved constant wire names")
    known = set(self.semantic_inputs) | {"0", "1"}
    gate_outputs = set()
    for gate in self.gates:
      outputs = (gate.output, *gate.auxiliary_outputs)
      if any(
        output in known
        or output in gate_outputs
        or output in self.semantic_outputs
        for output in outputs
      ):
        raise ValueError(f"gate outputs {outputs!r} are not unique")
      if any(item.wire not in known for item in gate.inputs):
        raise ValueError(f"gate {gate.output!r} uses a non-earlier wire")
      gate_outputs.update(outputs)
      known.update(outputs)
    if any(binding.wire not in known for binding in self.output_bindings):
      raise ValueError("an output binding refers to an unknown wire")

  @property
  def cost(self) -> CircuitAuxiliaryCost:
    bound_gate_outputs = {
      binding.wire
      for binding in self.output_bindings
      if binding.wire not in self.semantic_inputs
    }
    internal = sum(
      output not in bound_gate_outputs
      for gate in self.gates
      for output in (gate.output, *gate.auxiliary_outputs)
    )
    local = sum(
      gate.local_quadratization_auxiliaries - len(gate.auxiliary_outputs)
      for gate in self.gates
    )
    return CircuitAuxiliaryCost(
      internal,
      local,
      internal + local,
      sum(gate.operation in ("and", "or") for gate in self.gates),
      sum(gate.operation in ("xor", "xnor") for gate in self.gates),
      max((len(gate.inputs) for gate in self.gates), default=0),
    )

  def evaluate(
    self,
    inputs: Mapping[str, int | bool] | Sequence[int | bool],
  ) -> tuple[int, ...]:
    if isinstance(inputs, Mapping):
      values = {
        name: int(bool(inputs[name])) for name in self.semantic_inputs
      }
    else:
      if len(inputs) != len(self.semantic_inputs):
        raise ValueError("input assignment has the wrong width")
      values = dict(zip(self.semantic_inputs, map(lambda x: int(bool(x)), inputs)))
    values.update({"0": 0, "1": 1})

    for gate in self.gates:
      operands = tuple(
        values[item.wire] ^ int(item.inverted) for item in gate.inputs
      )
      if gate.operation == "and":
        value = int(all(operands))
      elif gate.operation == "or":
        value = int(any(operands))
      else:
        value = sum(operands) & 1
        if gate.operation == "xnor":
          value ^= 1
      values[gate.output] = value ^ int(gate.output_inverted)
      if gate.auxiliary_outputs:
        quotient = sum(operands) // 2
        for bit, output in enumerate(gate.auxiliary_outputs):
          values[output] = (quotient >> bit) & 1
    return tuple(
      values[binding.wire] ^ int(binding.inverted)
      for binding in self.output_bindings
    )


def _two_complete_weights(total: int) -> tuple[int, ...]:
  """Fewest positive weights whose subset sums have gaps of at most two."""

  if total < 0:
    raise ValueError("two-complete total must be nonnegative")
  if total == 0:
    return ()
  width = (total + 1).bit_length() - 1
  weights = [1 << index for index in range(1, width)]
  weights.append(total - sum(weights))
  return tuple(sorted(weights))


def compile_generalized_gate_qubo(
  circuit: GeneralizedGateCircuit,
) -> CompiledGeneralizedGateQubo:
  """Compile a circuit to a sparse sum of exact nonnegative gate penalties.

  AND/OR uses ``T(T-1)`` with a two-complete range label. XOR/XNOR uses the
  square of its parity quotient equation. Complemented wires are folded into
  affine constants and signs. Gate outputs that feed semantic outputs alias
  those variables; all other gate outputs are explicit circuit auxiliaries.
  """

  chosen_output: dict[str, tuple[str, bool]] = {}
  logical_gate_outputs = {
    output
    for gate in circuit.gates
    for output in (gate.output, *gate.auxiliary_outputs)
  }
  for name, binding in zip(circuit.semantic_outputs, circuit.output_bindings):
    if binding.wire in logical_gate_outputs:
      chosen_output.setdefault(binding.wire, (name, binding.inverted))

  internal_outputs = tuple(
    output
    for gate in circuit.gates
    for output in (gate.output, *gate.auxiliary_outputs)
    if output not in chosen_output
  )
  local_names = []
  for gate_index, gate in enumerate(circuit.gates):
    local_names.extend(
      f"__g{gate_index}_a{index}"
      for index in range(
        gate.local_quadratization_auxiliaries
        - len(gate.auxiliary_outputs)
      )
    )
  variables = (
    circuit.semantic_inputs
    + circuit.semantic_outputs
    + internal_outputs
    + tuple(local_names)
  )
  position = {name: index for index, name in enumerate(variables)}
  if len(position) != len(variables):
    raise ValueError("physical QUBO variable names must be unique")

  # A logical wire is represented as physical_variable XOR phase.
  aliases: dict[str, tuple[str | None, bool]] = {
    name: (name, False) for name in circuit.semantic_inputs
  }
  aliases.update({
    name: (name, False) for name in circuit.semantic_outputs
  })
  aliases.update({"0": (None, False), "1": (None, True)})
  for gate in circuit.gates:
    for output in (gate.output, *gate.auxiliary_outputs):
      aliases[output] = chosen_output.get(output, (output, False))

  offset = 0
  linear = [0] * len(variables)
  quadratic: dict[tuple[int, int], int] = {}

  def add_affine_product(
    weights: Mapping[int, int],
    constant: int,
    *,
    square: bool,
  ) -> None:
    nonlocal offset
    offset += constant * constant - (0 if square else constant)
    items = tuple((index, weight) for index, weight in weights.items() if weight)
    for index, weight in items:
      linear[index] += (
        weight * weight
        + 2 * constant * weight
        - (0 if square else weight)
      )
    for first_position, (first, first_weight) in enumerate(items):
      for second, second_weight in items[first_position + 1:]:
        pair = (first, second) if first < second else (second, first)
        quadratic[pair] = (
          quadratic.get(pair, 0) + 2 * first_weight * second_weight
        )

  def affine(
    references: Sequence[tuple[str | None, bool, int]],
  ) -> tuple[dict[int, int], int]:
    weights: dict[int, int] = {}
    constant = 0
    for wire, inverted, scale in references:
      physical, phase = aliases[wire] if wire is not None else (None, False)
      phase ^= inverted
      if physical is None:
        constant += scale * int(phase)
      elif phase:
        constant += scale
        index = position[physical]
        weights[index] = weights.get(index, 0) - scale
      else:
        index = position[physical]
        weights[index] = weights.get(index, 0) + scale
    return weights, constant

  local_cursor = 0
  for gate in circuit.gates:
    fanin = len(gate.inputs)
    output_phase = gate.output_inverted ^ (gate.operation == "xnor")
    inputs = tuple(
      (item.wire, item.inverted, 1) for item in gate.inputs
    )
    if gate.operation == "or":
      inputs = tuple(
        (item.wire, not item.inverted, 1) for item in gate.inputs
      )
      output_phase ^= True

    if gate.operation in ("and", "or"):
      references = inputs + ((gate.output, output_phase, -fanin),)
      weights, constant = affine(references)
      selector_weights = _two_complete_weights(fanin - 2)
      if len(selector_weights) != gate.local_quadratization_auxiliaries:
        raise AssertionError("AND/OR selector width disagrees with the scorer")
      for selector_weight in selector_weights:
        index = position[local_names[local_cursor]]
        local_cursor += 1
        weights[index] = -selector_weight
      add_affine_product(weights, constant, square=False)
    else:
      references = (
        inputs
        + ((gate.output, output_phase, -1),)
        + tuple(
          (output, False, -(2 << bit))
          for bit, output in enumerate(gate.auxiliary_outputs)
        )
      )
      weights, constant = affine(references)
      for quotient_bit in range(
        len(gate.auxiliary_outputs),
        gate.local_quadratization_auxiliaries,
      ):
        index = position[local_names[local_cursor]]
        local_cursor += 1
        weights[index] = -(2 << quotient_bit)
      add_affine_product(weights, constant, square=True)

  # Bind semantic outputs that were not selected as the physical gate wire,
  # including outputs that are affine copies of inputs or constants.
  for output_name, binding in zip(
    circuit.semantic_outputs, circuit.output_bindings
  ):
    if chosen_output.get(binding.wire) == (output_name, binding.inverted):
      continue
    physical, phase = aliases[binding.wire]
    references = [(output_name, False, 1)]
    if physical is None:
      constant = -int(phase ^ binding.inverted)
      weights = {position[output_name]: 1}
    else:
      references.append((binding.wire, binding.inverted, -1))
      weights, constant = affine(tuple(references))
    add_affine_product(weights, constant, square=True)

  if local_cursor != len(local_names):
    raise AssertionError("not all local gate auxiliaries were allocated")
  expected_auxiliaries = circuit.cost.total_auxiliaries
  actual_auxiliaries = len(variables) - (
    len(circuit.semantic_inputs) + len(circuit.semantic_outputs)
  )
  if actual_auxiliaries != expected_auxiliaries:
    raise AssertionError("compiled and scored auxiliary counts differ")
  return CompiledGeneralizedGateQubo(
    variables,
    len(circuit.semantic_inputs) + len(circuit.semantic_outputs),
    actual_auxiliaries,
    offset,
    tuple(linear),
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(quadratic.items())
      if coefficient
    ),
  )
