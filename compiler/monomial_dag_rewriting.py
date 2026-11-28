"""Cost-directed factoring of shared SOP/ANF monomial DAGs.

This module deliberately searches *circuits* rather than unrestricted QUBO
witness tables.  Espresso supplies valid SOP seeds and the Möbius transform
supplies ANF seeds.  Repeated algebraic factoring constructs arbitrary-depth
AND/OR/XOR DAGs, while structural hashing shares identical subexpressions
across every semantic output.  Each retained circuit is compiled and scored
by :mod:`compiler.generalized_gate_qubo`.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import itertools
import math
import random
from time import perf_counter
from typing import Iterable, Sequence

from .generalized_gate_qubo import (
  CompiledGeneralizedGateQubo,
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  compile_generalized_gate_qubo,
)
from .modular_logic_synthesis import LogicCube, _espresso_outputs


__all__ = [
  "MonomialDagRewriteResult",
  "binary_modular_square_circuit",
  "rewrite_exposed_xor_quotients",
  "synthesize_monomial_dag",
]


@dataclass(frozen=True)
class MonomialDagRewriteResult:
  status: str
  circuit: GeneralizedGateCircuit | None
  compiled: CompiledGeneralizedGateQubo | None
  seed_auxiliaries: int | None
  trials: int
  valid_circuits: int
  elapsed: float
  message: str
  best_source: str | None = None


@dataclass(frozen=True, order=True)
class _Literal:
  index: int
  inverted: bool = False


@dataclass(frozen=True, order=True)
class _Ref:
  wire: str
  inverted: bool = False


@dataclass(frozen=True)
class _Node:
  operation: str
  inputs: tuple[_Ref, ...]
  auxiliary_outputs: tuple[str, ...] = ()


class _DagBuilder:
  def __init__(self, input_count: int, *, flatten: bool):
    self.input_count = input_count
    self.flatten = flatten
    self.nodes: dict[str, _Node] = {}
    self.by_key: dict[tuple[str, tuple[_Ref, ...]], str] = {}
    self.owner_by_wire: dict[str, str] = {}

  @staticmethod
  def constant(value: bool) -> _Ref:
    return _Ref("1" if value else "0")

  def literal(self, literal: _Literal) -> _Ref:
    return _Ref(f"x{literal.index}", literal.inverted)

  def _constant_value(self, reference: _Ref) -> bool | None:
    if reference.wire == "0":
      return reference.inverted
    if reference.wire == "1":
      return not reference.inverted
    return None

  def make(self, operation: str, references: Iterable[_Ref]) -> _Ref:
    operation = operation.lower()
    if operation not in {"and", "or", "xor"}:
      raise ValueError(f"unsupported DAG operation {operation!r}")
    refs = list(references)

    if self.flatten:
      expanded = []
      for reference in refs:
        child = self.nodes.get(reference.wire)
        if (
          child is not None
          and not reference.inverted
          and child.operation == operation
        ):
          expanded.extend(child.inputs)
        else:
          expanded.append(reference)
      refs = expanded

    if operation in {"and", "or"}:
      # AND is absorbed by false and has true as its identity; OR is the
      # dual.  Keeping these as Boolean values also handles x AND/OR !x.
      absorbing = operation == "or"
      neutral = not absorbing
      retained = set()
      for reference in refs:
        value = self._constant_value(reference)
        if value is not None:
          if value == absorbing:
            return self.constant(absorbing)
          if value == neutral:
            continue
        if _Ref(reference.wire, not reference.inverted) in retained:
          return self.constant(absorbing)
        retained.add(reference)
      refs = sorted(retained)
      if not refs:
        return self.constant(neutral)
      if len(refs) == 1:
        return refs[0]
    else:
      phase = False
      parity: dict[str, set[bool]] = {}
      for reference in refs:
        value = self._constant_value(reference)
        if value is not None:
          phase ^= value
          continue
        parity.setdefault(reference.wire, set()).symmetric_difference_update(
          {reference.inverted}
        )
      reduced = []
      for wire, phases in parity.items():
        if len(phases) == 2:
          phase ^= True
        elif phases:
          reduced.append(_Ref(wire, next(iter(phases))))
      refs = sorted(reduced)
      if not refs:
        return self.constant(phase)
      if len(refs) == 1:
        return _Ref(refs[0].wire, refs[0].inverted ^ phase)
      # A complemented XOR output is free.
      output_phase = phase

    key = (operation, tuple(refs))
    wire = self.by_key.get(key)
    if wire is None:
      wire = f"g{len(self.nodes)}"
      self.by_key[key] = wire
      self.nodes[wire] = _Node(operation, tuple(refs))
      self.owner_by_wire[wire] = wire
    return _Ref(wire, output_phase if operation == "xor" else False)

  def make_xor_count(
    self, references: Iterable[_Ref]
  ) -> tuple[_Ref, tuple[_Ref, ...]]:
    """Create parity and expose its binary population-count quotient."""

    refs = tuple(sorted(references))
    if len(refs) < 2:
      raise ValueError("a count-XOR needs at least two inputs")
    if len({item.wire for item in refs}) != len(refs):
      raise ValueError("count-XOR inputs must use distinct wires")
    key = ("xor-count", refs)
    wire = self.by_key.get(key)
    if wire is None:
      wire = f"g{len(self.nodes)}"
      quotient_count = len(refs).bit_length() - 1
      auxiliaries = tuple(
        f"{wire}_q{bit}" for bit in range(quotient_count)
      )
      self.by_key[key] = wire
      self.nodes[wire] = _Node("xor", refs, auxiliaries)
      self.owner_by_wire[wire] = wire
      self.owner_by_wire.update(
        {output: wire for output in auxiliaries}
      )
    node = self.nodes[wire]
    return _Ref(wire), tuple(_Ref(output) for output in node.auxiliary_outputs)

  def monomial(self, term: frozenset[_Literal]) -> _Ref:
    return self.make("and", (self.literal(item) for item in sorted(term)))

  def circuit(self, outputs: Sequence[_Ref]) -> GeneralizedGateCircuit:
    reachable = set()

    def visit(reference: _Ref) -> None:
      owner = self.owner_by_wire.get(reference.wire, reference.wire)
      node = self.nodes.get(owner)
      if node is None or owner in reachable:
        return
      for child in node.inputs:
        visit(child)
      reachable.add(owner)

    for output in outputs:
      visit(output)

    gates = []
    renamed: dict[str, str] = {}
    for old_wire, node in self.nodes.items():
      if old_wire not in reachable:
        continue
      inputs = tuple(
        GateInput(renamed.get(item.wire, item.wire), item.inverted)
        for item in node.inputs
      )
      new_wire = f"g{len(gates)}"
      new_auxiliaries = tuple(
        f"{new_wire}_q{bit}"
        for bit in range(len(node.auxiliary_outputs))
      )
      renamed[old_wire] = new_wire
      renamed.update(zip(node.auxiliary_outputs, new_auxiliaries))
      gates.append(GeneralizedGate(
        new_wire,
        node.operation,
        inputs,
        auxiliary_outputs=new_auxiliaries,
      ))
    bindings = tuple(
      GateInput(renamed.get(item.wire, item.wire), item.inverted)
      for item in outputs
    )
    return GeneralizedGateCircuit(
      tuple(f"x{index}" for index in range(self.input_count)),
      tuple(f"y{index}" for index in range(len(outputs))),
      tuple(gates),
      bindings,
    )


def _remove_absorbed(
  terms: frozenset[frozenset[_Literal]],
) -> frozenset[frozenset[_Literal]]:
  ordered = sorted(terms, key=lambda term: (len(term), tuple(sorted(term))))
  result = []
  for term in ordered:
    if not any(previous <= term for previous in result):
      result.append(term)
  return frozenset(result)


def _pair_intersections(
  terms: Sequence[frozenset[_Literal]],
  *,
  maximum_pairs: int,
  generator: random.Random,
) -> Counter[frozenset[_Literal]]:
  pair_count = len(terms) * (len(terms) - 1) // 2
  result: Counter[frozenset[_Literal]] = Counter()
  if pair_count <= maximum_pairs:
    pairs = itertools.combinations(terms, 2)
  else:
    pairs = (
      generator.sample(terms, 2) for _ in range(maximum_pairs)
    )
  for first, second in pairs:
    intersection = first & second
    if intersection:
      result[intersection] += 1
  return result


def _factor_terms(
  builder: _DagBuilder,
  terms: frozenset[frozenset[_Literal]],
  *,
  outer_operation: str,
  generator: random.Random,
  divisor_histogram: Counter[frozenset[_Literal]],
  maximum_pairs: int,
  top_divisors: int,
  randomized: bool,
  depth: int = 0,
) -> _Ref:
  if outer_operation == "or":
    terms = _remove_absorbed(terms)
  if not terms:
    return builder.constant(False)
  if frozenset() in terms:
    if outer_operation == "or":
      return builder.constant(True)
    # XOR of a constant and the remaining terms.
    rest = frozenset(term for term in terms if term)
    if not rest:
      return builder.constant(True)
    reference = _factor_terms(
      builder,
      rest,
      outer_operation=outer_operation,
      generator=generator,
      divisor_histogram=divisor_histogram,
      maximum_pairs=maximum_pairs,
      top_divisors=top_divisors,
      randomized=randomized,
      depth=depth + 1,
    )
    return _Ref(reference.wire, not reference.inverted)
  if len(terms) == 1:
    return builder.monomial(next(iter(terms)))
  if depth > 64:
    return builder.make(
      outer_operation, (builder.monomial(term) for term in terms)
    )

  common = frozenset.intersection(*terms)
  if common:
    residual = frozenset(term - common for term in terms)
    return builder.make("and", (
      builder.monomial(common),
      _factor_terms(
        builder,
        residual,
        outer_operation=outer_operation,
        generator=generator,
        divisor_histogram=divisor_histogram,
        maximum_pairs=maximum_pairs,
        top_divisors=top_divisors,
        randomized=randomized,
        depth=depth + 1,
      ),
    ))

  intersections = _pair_intersections(
    tuple(terms), maximum_pairs=maximum_pairs, generator=generator
  )
  ranked = []
  for divisor in intersections:
    affected = tuple(term for term in terms if divisor <= term)
    if len(affected) < 2:
      continue
    literal_gain = (len(affected) - 1) * len(divisor)
    shared_bonus = math.log2(1 + divisor_histogram.get(divisor, 0))
    ranked.append((
      literal_gain + shared_bonus,
      len(affected),
      len(divisor),
      divisor,
    ))
  if not ranked:
    return builder.make(
      outer_operation, (builder.monomial(term) for term in terms)
    )
  ranked.sort(reverse=True)
  choices = ranked[:top_divisors]
  selected = (
    generator.choice(choices) if randomized and len(choices) > 1
    else choices[0]
  )
  divisor = selected[-1]
  affected = frozenset(term for term in terms if divisor <= term)
  unaffected = terms - affected
  residual = frozenset(term - divisor for term in affected)
  factored = builder.make("and", (
    builder.monomial(divisor),
    _factor_terms(
      builder,
      residual,
      outer_operation=outer_operation,
      generator=generator,
      divisor_histogram=divisor_histogram,
      maximum_pairs=maximum_pairs,
      top_divisors=top_divisors,
      randomized=randomized,
      depth=depth + 1,
    ),
  ))
  if not unaffected:
    return factored
  return builder.make(outer_operation, (
    _factor_terms(
      builder,
      unaffected,
      outer_operation=outer_operation,
      generator=generator,
      divisor_histogram=divisor_histogram,
      maximum_pairs=maximum_pairs,
      top_divisors=top_divisors,
      randomized=randomized,
      depth=depth + 1,
    ),
    factored,
  ))


def _direct_terms(
  builder: _DagBuilder,
  terms: frozenset[frozenset[_Literal]],
  *,
  outer_operation: str,
) -> _Ref:
  """Build an unfactored shared-monomial two-level baseline."""

  if outer_operation == "or":
    terms = _remove_absorbed(terms)
  return builder.make(
    outer_operation, (builder.monomial(term) for term in terms)
  )


def _anf_terms(column: int, input_count: int) -> frozenset[frozenset[_Literal]]:
  values = [(column >> row) & 1 for row in range(1 << input_count)]
  for bit in range(input_count):
    step = 1 << bit
    for mask in range(1 << input_count):
      if mask & step:
        values[mask] ^= values[mask ^ step]
  return frozenset(
    frozenset(
      _Literal(bit)
      for bit in range(input_count)
      if mask & (1 << bit)
    )
    for mask, coefficient in enumerate(values)
    if coefficient
  )


def _sop_terms(cubes: Sequence[LogicCube]) -> frozenset[frozenset[_Literal]]:
  return frozenset(
    frozenset(
      _Literal(abs(literal) - 1, literal < 0)
      for literal in cube.literals
    )
    for cube in cubes
  )


def _column_from_values(
  values: Sequence[int | None], output: int
) -> int:
  return sum(
    (
      0 if value is None else (int(value) >> output) & 1
    ) << row
    for row, value in enumerate(values)
  )


def _score(
  circuit: GeneralizedGateCircuit,
) -> tuple[tuple[int, ...], CompiledGeneralizedGateQubo]:
  compiled = compile_generalized_gate_qubo(circuit)
  coefficients = (
    (compiled.offset,)
    + compiled.linear
    + tuple(term[2] for term in compiled.quadratic)
  )
  maximum = max(map(abs, coefficients), default=0)
  key = (
    compiled.auxiliary_variables,
    maximum,
    len(compiled.quadratic),
    len(circuit.gates),
  )
  return key, compiled


def _circuit_truth_signatures(
  circuit: GeneralizedGateCircuit,
) -> tuple[dict[str, int], tuple[tuple[int, ...], ...]]:
  """Evaluate every wire and implicit XOR quotient as bit-packed columns."""

  rows = 1 << len(circuit.semantic_inputs)
  universe = (1 << rows) - 1
  signatures = {
    name: sum(
      ((row >> bit) & 1) << row for row in range(rows)
    )
    for bit, name in enumerate(circuit.semantic_inputs)
  }
  signatures.update({"0": 0, "1": universe})
  quotient_columns = []

  for gate in circuit.gates:
    operands = tuple(
      signatures[item.wire] ^ (universe if item.inverted else 0)
      for item in gate.inputs
    )
    if gate.operation == "and":
      value = universe
      for operand in operands:
        value &= operand
    elif gate.operation == "or":
      value = 0
      for operand in operands:
        value |= operand
    else:
      value = 0
      for operand in operands:
        value ^= operand
      if gate.operation == "xnor":
        value ^= universe
    if gate.output_inverted:
      value ^= universe
    signatures[gate.output] = value

    if gate.operation in ("xor", "xnor"):
      # Bit-sliced addition computes the complete population count for every
      # truth-table row in parallel.  Bit zero is parity; bits one and above
      # are precisely the quotient variables used by the XOR QUBO penalty.
      count_bits: list[int] = []
      for operand in operands:
        carry = operand
        bit = 0
        while carry:
          if bit == len(count_bits):
            count_bits.append(carry)
            break
          carry, count_bits[bit] = (
            count_bits[bit] & carry,
            count_bits[bit] ^ carry,
          )
          bit += 1
      quotient = tuple(
        count_bits[bit] if bit < len(count_bits) else 0
        for bit in range(
          1, gate.local_quadratization_auxiliaries + 1
        )
      )
      for bit, output in enumerate(gate.auxiliary_outputs):
        signatures[output] = quotient[bit]
    else:
      quotient = ()
    quotient_columns.append(quotient)
  return signatures, tuple(quotient_columns)


def _expose_matching_quotient(
  circuit: GeneralizedGateCircuit,
  source_index: int,
  target_wire: str,
  target_inverted: bool,
) -> GeneralizedGateCircuit | None:
  """Replace one existing signal by an XOR gate's next quotient bit."""

  source = circuit.gates[source_index]
  quotient_bit = len(source.auxiliary_outputs)
  occupied = (
    set(circuit.semantic_inputs)
    | set(circuit.semantic_outputs)
    | {
      output
      for gate in circuit.gates
      for output in (gate.output, *gate.auxiliary_outputs)
    }
  )
  quotient_wire = f"{source.output}_q{quotient_bit}"
  suffix = 0
  while quotient_wire in occupied:
    suffix += 1
    quotient_wire = f"{source.output}_q{quotient_bit}_{suffix}"

  def replace(reference: GateInput) -> GateInput:
    if reference.wire != target_wire:
      return reference
    return GateInput(
      quotient_wire, reference.inverted ^ target_inverted
    )

  gates = []
  for index, gate in enumerate(circuit.gates):
    auxiliaries = gate.auxiliary_outputs
    if index == source_index:
      auxiliaries += (quotient_wire,)
    gates.append(GeneralizedGate(
      gate.output,
      gate.operation,
      tuple(replace(item) for item in gate.inputs),
      gate.output_inverted,
      auxiliaries,
    ))
  bindings = tuple(replace(item) for item in circuit.output_bindings)

  # Prune the superseded logic and topologically reorder.  Reject a candidate
  # if the substitution would feed the quotient back into its own cone.
  owner = {
    output: index
    for index, gate in enumerate(gates)
    for output in (gate.output, *gate.auxiliary_outputs)
  }
  required: set[int] = set()

  def require(wire: str) -> None:
    index = owner.get(wire)
    if index is None or index in required:
      return
    required.add(index)
    for item in gates[index].inputs:
      require(item.wire)

  for binding in bindings:
    require(binding.wire)
  dependencies = {
    index: {
      owner[item.wire]
      for item in gates[index].inputs
      if item.wire in owner and owner[item.wire] in required
    }
    for index in required
  }
  ordered = []
  remaining = set(required)
  emitted: set[int] = set()
  while remaining:
    ready = min(
      (
        index for index in remaining
        if dependencies[index] <= emitted
      ),
      default=None,
    )
    if ready is None:
      return None
    ordered.append(gates[ready])
    remaining.remove(ready)
    emitted.add(ready)
  try:
    return GeneralizedGateCircuit(
      circuit.semantic_inputs,
      circuit.semantic_outputs,
      tuple(ordered),
      bindings,
    )
  except ValueError:
    return None


def rewrite_exposed_xor_quotients(
  circuit: GeneralizedGateCircuit,
  *,
  max_passes: int = 16,
  max_candidates_per_pass: int = 256,
) -> GeneralizedGateCircuit:
  """Reuse implicit XOR quotient bits when they equal existing DAG signals.

  For an XOR with Boolean operands ``u_i``, its exact penalty already contains
  the binary quotient in ``sum(u_i) = parity + 2*quotient``.  If the next
  quotient bit is also computed elsewhere in the circuit, exposing that bit
  and deleting the duplicate cone cannot worsen the auxiliary objective.
  Truth signatures make this rewrite representation-independent: it catches
  a carry written as a majority, SOP, factored expression, or another circuit.
  """

  if max_passes < 1:
    raise ValueError("max_passes must be positive")
  if max_candidates_per_pass < 1:
    raise ValueError("max_candidates_per_pass must be positive")
  current = circuit
  current_key, _compiled = _score(current)
  for _pass in range(max_passes):
    signatures, quotients = _circuit_truth_signatures(current)
    universe = (1 << (1 << len(current.semantic_inputs))) - 1
    wires_by_signature: dict[int, list[str]] = {}
    owners = {}
    for index, gate in enumerate(current.gates):
      for output in (gate.output, *gate.auxiliary_outputs):
        wires_by_signature.setdefault(signatures[output], []).append(output)
        owners[output] = index

    best = None
    candidates_checked = 0
    bound_wires = {item.wire for item in current.output_bindings}
    for source_index, gate in enumerate(current.gates):
      if candidates_checked >= max_candidates_per_pass:
        break
      if gate.operation not in ("xor", "xnor"):
        continue
      quotient_bit = len(gate.auxiliary_outputs)
      if quotient_bit >= gate.local_quadratization_auxiliaries:
        continue
      signature = quotients[source_index][quotient_bit]
      # Constant quotients create large, unproductive equivalence buckets.
      # Exploiting them safely requires a correlation-aware fused atom rather
      # than exposing another physical wire, so leave them to that future pass.
      if signature in (0, universe):
        continue
      matches = list(dict.fromkeys(
        [(wire, False) for wire in wires_by_signature.get(signature, ())]
        + [
          (wire, True)
          for wire in wires_by_signature.get(signature ^ universe, ())
        ]
      ))
      matches.sort(key=lambda item: (
        item[0] not in bound_wires,
        -owners[item[0]],
        item,
      ))
      source_outputs = {gate.output, *gate.auxiliary_outputs}
      for target_wire, inverted in matches:
        if candidates_checked >= max_candidates_per_pass:
          break
        if target_wire in source_outputs:
          continue
        candidates_checked += 1
        candidate = _expose_matching_quotient(
          current, source_index, target_wire, inverted
        )
        if candidate is None:
          continue
        # Auxiliary count is available without compiling the QUBO. Equal-count
        # coefficient polishing is deliberately left to the later exact
        # compiler stage; this pass is for material variable reductions.
        if candidate.cost.total_auxiliaries >= current_key[0]:
          continue
        key, _compiled = _score(candidate)
        if best is None or key < best[0]:
          best = (key, candidate)
    if best is None:
      break
    current_key, current = best
  return current


def binary_modular_square_circuit(width: int) -> GeneralizedGateCircuit:
  """Return an ``O(width**2)`` Wallace-tree circuit for ``x*x mod 2**width``.

  Off-diagonal products are shifted left once, diagonal products collapse to
  the original input bits, and a carry-save tree compresses every column to
  two bits before one final ripple addition.  High columns are discarded
  because the result is explicitly modulo ``2**width``.
  """

  if width < 1:
    raise ValueError("square width must be positive")
  builder = _DagBuilder(width, flatten=False)
  inputs = tuple(_Ref(f"x{index}") for index in range(width))
  columns: list[list[_Ref]] = [[] for _ in range(width + 1)]
  for index in range(width):
    column = 2 * index
    if column < width:
      columns[column].append(inputs[index])
  for first in range(width):
    for second in range(first + 1, width):
      column = first + second + 1
      if column < width:
        columns[column].append(builder.make(
          "and", (inputs[first], inputs[second])
        ))

  def half_adder(first: _Ref, second: _Ref) -> tuple[_Ref, _Ref]:
    summed, quotient = builder.make_xor_count((first, second))
    return summed, quotient[0]

  def full_adder(
    first: _Ref, second: _Ref, third: _Ref
  ) -> tuple[_Ref, _Ref]:
    summed, quotient = builder.make_xor_count((first, second, third))
    return summed, quotient[0]

  # Carry-save compression.  Newly generated same-column sums participate in
  # the current column; carries enter the next column.
  for column in range(width):
    while len(columns[column]) > 2:
      first, second, third = (
        columns[column].pop(),
        columns[column].pop(),
        columns[column].pop(),
      )
      summed, carry = full_adder(first, second, third)
      columns[column].append(summed)
      if column + 1 < width:
        columns[column + 1].append(carry)

  outputs = []
  carry = builder.constant(False)
  for column in range(width):
    bits = columns[column]
    carry_value = builder._constant_value(carry)
    if not bits:
      outputs.append(carry)
      carry = builder.constant(False)
    elif len(bits) == 1:
      if carry_value is False:
        outputs.append(bits[0])
        carry = builder.constant(False)
      else:
        summed, carry = half_adder(bits[0], carry)
        outputs.append(summed)
    else:
      if carry_value is False:
        summed, carry = half_adder(bits[0], bits[1])
      else:
        summed, carry = full_adder(bits[0], bits[1], carry)
      outputs.append(summed)
  circuit = builder.circuit(outputs)
  for value in range(1 << width):
    inputs_value = tuple(
      (value >> bit) & 1 for bit in range(width)
    )
    actual = sum(
      bit << output
      for output, bit in enumerate(circuit.evaluate(inputs_value))
    )
    if actual != value * value % (1 << width):
      raise AssertionError("Wallace square circuit failed exact validation")
  return circuit


def synthesize_monomial_dag(
  input_count: int,
  output_values: Sequence[int | None],
  output_bits: int,
  *,
  trials: int = 64,
  seed: int = 0,
  time_limit: float | None = None,
  maximum_pairs: int = 10_000,
  top_divisors: int = 8,
  max_auxiliary_cost: int | None = None,
  additional_circuits: Sequence[GeneralizedGateCircuit] = (),
) -> MonomialDagRewriteResult:
  """Factor shared SOP/ANF circuits and return the best exact QUBO score."""

  if input_count < 1 or output_bits < 1:
    raise ValueError("positive input and output widths are required")
  if len(output_values) != 1 << input_count:
    raise ValueError("output_values must contain one row per input word")
  if not any(value is not None for value in output_values):
    raise ValueError("the circuit care set is empty")
  if min(trials, maximum_pairs, top_divisors) < 1:
    raise ValueError("search bounds must be positive")
  if max_auxiliary_cost is not None and max_auxiliary_cost < 0:
    raise ValueError("max_auxiliary_cost must be nonnegative")

  started = perf_counter()
  deadline = None if time_limit is None else started + time_limit
  care_rows = tuple(
    row for row, value in enumerate(output_values) if value is not None
  )
  columns = tuple(
    _column_from_values(output_values, output)
    for output in range(output_bits)
  )

  sop_options = []
  for output in range(output_bits):
    bit_values = tuple(
      None if value is None else (int(value) >> output) & 1
      for value in output_values
    )
    choices = []
    for inverted in (False, True):
      cubes = _espresso_outputs(
        input_count, 1, bit_values, (inverted,)
      )[0]
      choices.append((_sop_terms(cubes), inverted))
    sop_options.append(tuple(choices))
  anf_options = tuple((_anf_terms(column, input_count), False) for column in columns)

  all_collections = [
    terms for choices in sop_options for terms, _inverted in choices
  ] + [terms for terms, _inverted in anf_options]
  histogram: Counter[frozenset[_Literal]] = Counter()
  histogram_generator = random.Random(seed ^ 0xA5A5A5A5)
  for terms in all_collections:
    histogram.update(_pair_intersections(
      tuple(terms),
      maximum_pairs=maximum_pairs,
      generator=histogram_generator,
    ))

  best = None
  seed_auxiliaries = None
  valid = 0
  completed_trials = 0
  for index, circuit in enumerate(additional_circuits):
    if (
      len(circuit.semantic_inputs) != input_count
      or len(circuit.semantic_outputs) != output_bits
    ):
      raise ValueError("an additional circuit has incompatible dimensions")
    if any(
      sum(
        bit << output
        for output, bit in enumerate(circuit.evaluate(tuple(
          (row >> bit) & 1 for bit in range(input_count)
        )))
      ) != output_values[row]
      for row in care_rows
    ):
      raise ValueError("an additional circuit violates the target map")
    rewritten = rewrite_exposed_xor_quotients(circuit)
    source = f"additional-circuit-{index}"
    if rewritten != circuit:
      circuit = rewritten
      source += "-quotient-rewrite"
    key, compiled = _score(circuit)
    candidate = (key, circuit, compiled, source)
    if best is None or key < best[0]:
      best = candidate
  for trial in range(trials):
    if deadline is not None and perf_counter() >= deadline:
      break
    completed_trials += 1
    generator = random.Random(seed + 104729 * trial)
    flatten = trial % 2 == 0
    builder = _DagBuilder(input_count, flatten=flatten)
    outputs = []
    for output in range(output_bits):
      if trial == 0:
        representation = "sop"
        direct = True
        randomized = False
      elif trial == 1:
        representation = "sop"
        direct = False
        randomized = False
      elif trial == 2:
        representation = "anf"
        direct = False
        randomized = False
      else:
        representation = generator.choice(("sop", "anf", "sop"))
        direct = False
        randomized = True
      if representation == "sop":
        choices = sop_options[output]
        if trial < 3:
          terms, inverted = min(
            choices, key=lambda item: (
              len(item[0]),
              sum(map(len, item[0])),
              item[1],
            )
          )
        else:
          terms, inverted = generator.choice(choices)
        reference = (
          _direct_terms(builder, terms, outer_operation="or")
          if direct else
          _factor_terms(
            builder,
            terms,
            outer_operation="or",
            generator=generator,
            divisor_histogram=histogram,
            maximum_pairs=maximum_pairs,
            top_divisors=top_divisors,
            randomized=randomized,
          )
        )
        outputs.append(_Ref(
          reference.wire, reference.inverted ^ inverted
        ))
      else:
        terms, inverted = anf_options[output]
        reference = _factor_terms(
          builder,
          terms,
          outer_operation="xor",
          generator=generator,
          divisor_histogram=histogram,
          maximum_pairs=maximum_pairs,
          top_divisors=top_divisors,
          randomized=randomized,
        )
        outputs.append(_Ref(
          reference.wire, reference.inverted ^ inverted
        ))

    circuit = builder.circuit(outputs)
    if any(
      sum(
        bit << output
        for output, bit in enumerate(circuit.evaluate(tuple(
          (row >> bit) & 1 for bit in range(input_count)
        )))
      ) != output_values[row]
      for row in care_rows
    ):
      raise AssertionError("rewritten monomial DAG failed exact truth-table validation")
    original_circuit = circuit
    circuit = rewrite_exposed_xor_quotients(circuit)
    if any(
      sum(
        bit << output
        for output, bit in enumerate(circuit.evaluate(tuple(
          (row >> bit) & 1 for bit in range(input_count)
        )))
      ) != output_values[row]
      for row in care_rows
    ):
      raise AssertionError("quotient exposure changed the target truth table")
    valid += 1
    key, compiled = _score(circuit)
    if trial == 0:
      seed_auxiliaries = compiled.auxiliary_variables
    source = f"monomial-rewrite-{trial}"
    if circuit != original_circuit:
      source += "-quotient-rewrite"
    candidate = (key, circuit, compiled, source)
    if best is None or key < best[0]:
      best = candidate
      if max_auxiliary_cost is not None and key[0] <= max_auxiliary_cost:
        # Continue searching for lexicographic improvements inside the time
        # limit, but a budget-feasible construction is already certified.
        pass

  if best is None:
    return MonomialDagRewriteResult(
      "unknown", None, None, seed_auxiliaries, completed_trials, valid,
      perf_counter() - started, "no complete circuit trial finished",
    )
  key, circuit, compiled, best_source = best
  status = (
    "sat"
    if max_auxiliary_cost is None or key[0] <= max_auxiliary_cost
    else "over_budget"
  )
  return MonomialDagRewriteResult(
    status,
    circuit,
    compiled,
    seed_auxiliaries,
    completed_trials,
    valid,
    perf_counter() - started,
    (
      "factored shared monomial DAG meets the auxiliary budget"
      if status == "sat"
      else (
        f"best factored DAG uses {key[0]} auxiliaries, exceeding budget "
        f"{max_auxiliary_cost}"
      )
    ),
    best_source,
  )
