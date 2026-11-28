"""Direct weighted-MaxSAT synthesis of generalized-gate Boolean chains.

Unlike the truth-column pool mapper, this encoding chooses gate topology,
fanin, complemented edges, output aliases, and allowed output codewords in
one model. Solver variables used by the CNF encoding are not QUBO variables;
the weighted objective is exactly the compiled circuit auxiliary count.
"""

from __future__ import annotations

from dataclasses import dataclass
from time import perf_counter
from typing import Sequence

from pysat.card import CardEnc, EncType
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF
from pysat.solvers import Solver

from .generalized_gate_qubo import (
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
)
from .generalized_gate_synthesis import GeneralizedGateSynthesisResult


__all__ = ["synthesize_generalized_gate_chain_maxsat"]


@dataclass
class _Variables:
  next: int = 1

  def one(self) -> int:
    result = self.next
    self.next += 1
    return result


def _add_equivalence(
  formula: WCNF, output: int, value: int | bool
) -> None:
  if isinstance(value, bool):
    formula.append([output if value else -output])
  else:
    formula.append([-output, value])
    formula.append([output, -value])


def _add_xor(
  formula: WCNF,
  output: int,
  first: int,
  second: int,
) -> None:
  formula.append([first, second, -output])
  formula.append([-first, -second, -output])
  formula.append([first, -second, output])
  formula.append([-first, second, output])


def _add_guarded_even_parity3(
  formula: WCNF,
  first: int,
  second: int,
  third: int,
  guards: Sequence[int],
) -> None:
  formula.append([*guards, first, second, -third])
  formula.append([*guards, first, -second, third])
  formula.append([*guards, -first, second, third])
  formula.append([*guards, -first, -second, -third])


def synthesize_generalized_gate_chain_maxsat(
  input_count: int,
  output_count: int,
  allowed_output_patterns: Sequence[Sequence[int]],
  *,
  max_gates: int,
  care_mask: int | None = None,
  max_auxiliary_cost: int | None = None,
) -> GeneralizedGateSynthesisResult:
  """Directly synthesize a minimum-cost chain for an allowed output relation."""

  if min(input_count, output_count, max_gates) < 1:
    raise ValueError("positive input/output/gate counts are required")
  rows = 1 << input_count
  full_mask = (1 << rows) - 1
  mask = full_mask if care_mask is None else int(care_mask)
  if mask <= 0 or mask > full_mask:
    raise ValueError("care_mask must be a nonempty truth-table subset")
  if len(allowed_output_patterns) != rows:
    raise ValueError("allowed patterns need one entry per input row")
  limit = 1 << output_count
  allowed = tuple(frozenset(map(int, patterns)) for patterns in allowed_output_patterns)
  for row, patterns in enumerate(allowed):
    if mask & (1 << row):
      if not patterns:
        raise ValueError("every cared row needs an allowed output word")
      if min(patterns) < 0 or max(patterns) >= limit:
        raise ValueError("an allowed output word has the wrong width")
  if max_auxiliary_cost is not None and max_auxiliary_cost < 0:
    raise ValueError("max_auxiliary_cost must be nonnegative")

  started = perf_counter()
  formula = WCNF()
  variables = _Variables()
  active = [variables.one() for _ in range(max_gates)]
  xor_operation = [variables.one() for _ in range(max_gates)]
  output_inverted = [variables.one() for _ in range(max_gates)]
  gate_values = [
    [variables.one() for _row in range(rows)]
    for _gate in range(max_gates)
  ]

  # Each gate may select constant zero, every primary input, and every earlier
  # gate, in either polarity. The selector triples are (used, positive,
  # negative), where positive/negative are mutually exclusive.
  selectors = []
  source_descriptors = []
  for gate in range(max_gates):
    # Constants never improve a nontrivial AND/XOR chain: selecting the
    # neutral value removes an input, while selecting the absorbing value
    # makes a constant that an output binding can provide directly.
    sources = [("input", index) for index in range(input_count)]
    sources.extend(("gate", index) for index in range(gate))
    source_descriptors.append(tuple(sources))
    gate_selectors = []
    for _source in sources:
      used, positive, negative = (
        variables.one(), variables.one(), variables.one()
      )
      gate_selectors.append((used, positive, negative))
      formula.append([-positive, used])
      formula.append([-negative, used])
      formula.append([-used, positive, negative])
      formula.append([-positive, -negative])
      formula.append([-used, active[gate]])
      # Complemented XOR inputs differ from positive-input XOR only by an
      # output phase, which every consumer edge can absorb for free.
      formula.append([-xor_operation[gate], -negative])
    selectors.append(tuple(gate_selectors))
    # An output phase is likewise redundant because all outgoing gate edges
    # and semantic output bindings are independently complemented.
    formula.append([-output_inverted[gate]])

    if gate:
      formula.append([-active[gate], active[gate - 1]])
    cardinality = CardEnc.atleast(
      [used for used, _positive, _negative in gate_selectors],
      bound=2,
      top_id=variables.next - 1,
      encoding=EncType.seqcounter,
    )
    variables.next = cardinality.nv + 1
    for clause in cardinality.clauses:
      formula.append([-active[gate], *clause])

    for source, (used, _positive, _negative) in zip(
      sources, gate_selectors
    ):
      if source[0] == "gate":
        formula.append([-used, active[source[1]]])

  def source_value(
    gate: int, source_index: int, row: int
  ) -> int | bool:
    kind, index = source_descriptors[gate][source_index]
    if kind == "input":
      return bool(row & (1 << index))
    return gate_values[index][row]

  for gate in range(max_gates):
    gate_selectors = selectors[gate]
    for row in range(rows):
      violations: list[int] = []
      parity_terms: list[int] = []
      for source_index, (used, positive, negative) in enumerate(
        gate_selectors
      ):
        value = source_value(gate, source_index, row)
        if isinstance(value, bool):
          violations.append(negative if value else positive)
          if value:
            parity_terms.append(used)
          parity_terms.append(negative)
          continue

        violation = variables.one()
        # violation == (positive & !value) | (negative & value)
        formula.append([-positive, value, violation])
        formula.append([-negative, -value, violation])
        formula.append([-violation, positive, negative])
        formula.append([-violation, -positive, -value])
        formula.append([-violation, -negative, value])
        violations.append(violation)

        selected_and_value = variables.one()
        # selected_and_value == used & value
        formula.append([-selected_and_value, used])
        formula.append([-selected_and_value, value])
        formula.append([-used, -value, selected_and_value])
        parity_terms.extend((selected_and_value, negative))

      and_value = variables.one()
      for violation in violations:
        formula.append([-and_value, -violation])
      formula.append([and_value, *violations])

      parity = parity_terms[0]
      for term in parity_terms[1:]:
        combined = variables.one()
        _add_xor(formula, combined, parity, term)
        parity = combined
      xor_value = variables.one()
      _add_equivalence(formula, xor_value, parity)

      stored = gate_values[gate][row]
      # AND branch: stored XOR and_value XOR output_inverted == 0.
      _add_guarded_even_parity3(
        formula,
        stored,
        and_value,
        output_inverted[gate],
        (-active[gate], xor_operation[gate]),
      )
      # XOR branch.
      _add_guarded_even_parity3(
        formula,
        stored,
        xor_value,
        output_inverted[gate],
        (-active[gate], -xor_operation[gate]),
      )
      formula.append([active[gate], -stored])

  # Exact logarithmic local costs are threshold indicators on selected fanin.
  objective_variables = []
  for gate in range(max_gates):
    used = [item[0] for item in selectors[gate]]
    thresholds = (
      ((3, 5, 9, 17), False),
      ((2, 4, 8, 16), True),
    )
    for values, for_xor in thresholds:
      for threshold in values:
        if threshold > len(used):
          continue
        cost = variables.one()
        objective_variables.append(cost)
        cardinality = CardEnc.atmost(
          used,
          bound=threshold - 1,
          top_id=variables.next - 1,
          encoding=EncType.seqcounter,
        )
        variables.next = cardinality.nv + 1
        operation_disabled = (
          -xor_operation[gate] if for_xor else xor_operation[gate]
        )
        for clause in cardinality.clauses:
          formula.append([
            cost, -active[gate], operation_disabled, *clause
          ])
        formula.append([-cost], weight=1)

  # Semantic outputs select one constant/input/gate source and polarity.
  bindings = []
  bindings_by_gate = [[] for _gate in range(max_gates)]
  row_outputs = [
    [variables.one() for _row in range(rows)]
    for _output in range(output_count)
  ]
  output_sources = [("constant", 0)]
  output_sources.extend(("input", index) for index in range(input_count))
  output_sources.extend(("gate", index) for index in range(max_gates))
  for output in range(output_count):
    choices = []
    output_bindings = []
    for source in output_sources:
      for inverted in (False, True):
        binding = variables.one()
        choices.append(binding)
        output_bindings.append((source, inverted, binding))
        if source[0] == "gate":
          bindings_by_gate[source[1]].append(binding)
          formula.append([-binding, active[source[1]]])
        for row in range(rows):
          if source[0] == "constant":
            value: int | bool = inverted
          elif source[0] == "input":
            value = bool(row & (1 << source[1])) ^ inverted
          else:
            value = gate_values[source[1]][row]
          target = row_outputs[output][row]
          if isinstance(value, bool):
            formula.append([-binding, target if value else -target])
          elif inverted:
            formula.append([-binding, -target, -value])
            formula.append([-binding, target, value])
          else:
            formula.append([-binding, -target, value])
            formula.append([-binding, target, -value])
    cardinality = CardEnc.equals(
      choices,
      bound=1,
      top_id=variables.next - 1,
      encoding=EncType.seqcounter,
    )
    variables.next = cardinality.nv + 1
    formula.extend(cardinality.clauses)
    bindings.append(tuple(output_bindings))

  # A useful optimum has no dangling active gates. Any such gate can be
  # deleted without changing a semantic output and without increasing cost.
  for gate in range(max_gates):
    consumers = list(bindings_by_gate[gate])
    for later in range(gate + 1, max_gates):
      for source, (used, _positive, _negative) in zip(
        source_descriptors[later], selectors[later]
      ):
        if source == ("gate", gate):
          consumers.append(used)
    formula.append([-active[gate], *consumers])

  for row, patterns in enumerate(allowed):
    if not (mask & (1 << row)):
      continue
    for pattern in range(limit):
      if pattern in patterns:
        continue
      formula.append([
        (
          -row_outputs[output][row]
          if pattern & (1 << output)
          else row_outputs[output][row]
        )
        for output in range(output_count)
      ])

  # A selected gate output costs one physical wire unless a semantic output
  # aliases it.
  for gate in range(max_gates):
    cost = variables.one()
    objective_variables.append(cost)
    formula.append([cost, -active[gate], *bindings_by_gate[gate]])
    formula.append([-cost], weight=1)

  if max_auxiliary_cost is not None:
    cardinality = CardEnc.atmost(
      objective_variables,
      bound=max_auxiliary_cost,
      top_id=variables.next - 1,
      encoding=EncType.seqcounter,
    )
    variables.next = cardinality.nv + 1
    formula.extend(cardinality.clauses)
    with Solver(
      name="cadical195", bootstrap_with=formula.hard
    ) as solver:
      satisfiable = solver.solve()
      model = solver.get_model() if satisfiable else None
    optimum = None
  else:
    with RC2(formula, adapt=True, exhaust=True, incr=False) as solver:
      model = solver.compute()
      optimum = solver.cost
  if model is None:
    return GeneralizedGateSynthesisResult(
      "unsat", None, variables.next - 1, len(formula.hard),
      perf_counter() - started,
      (
        f"direct chain proved UNSAT within budget {max_auxiliary_cost}"
        if max_auxiliary_cost is not None
        else "direct chain MaxSAT instance is infeasible"
      ),
    )

  selected = {literal for literal in model if literal > 0}
  gates = []
  gate_names = {}
  for gate in range(max_gates):
    if active[gate] not in selected:
      continue
    inputs = []
    for source, (_used, positive, negative) in zip(
      source_descriptors[gate], selectors[gate]
    ):
      if positive in selected:
        inverted = False
      elif negative in selected:
        inverted = True
      else:
        continue
      if source[0] == "constant":
        wire = "0"
      elif source[0] == "input":
        wire = f"x{source[1]}"
      else:
        wire = gate_names[source[1]]
      inputs.append(GateInput(wire, inverted))
    name = f"g{len(gates)}"
    gate_names[gate] = name
    gates.append(GeneralizedGate(
      name,
      "xor" if xor_operation[gate] in selected else "and",
      tuple(inputs),
      output_inverted[gate] in selected,
    ))

  output_bindings = []
  for choices in bindings:
    chosen = [
      (source, inverted)
      for source, inverted, variable in choices
      if variable in selected
    ]
    if len(chosen) != 1:
      raise AssertionError("semantic output binding is not one-hot")
    source, inverted = chosen[0]
    if source[0] == "constant":
      wire = "0"
    elif source[0] == "input":
      wire = f"x{source[1]}"
    else:
      wire = gate_names[source[1]]
    output_bindings.append(GateInput(wire, inverted))
  circuit = GeneralizedGateCircuit(
    tuple(f"x{index}" for index in range(input_count)),
    tuple(f"y{index}" for index in range(output_count)),
    tuple(gates),
    tuple(output_bindings),
  )
  if (
    max_auxiliary_cost is None
    and circuit.cost.total_auxiliaries != optimum
  ):
    raise AssertionError("chain MaxSAT objective and circuit cost disagree")
  if (
    max_auxiliary_cost is not None
    and circuit.cost.total_auxiliaries > max_auxiliary_cost
  ):
    raise AssertionError("chain SAT circuit exceeds its hard cost budget")
  for row, patterns in enumerate(allowed):
    if not (mask & (1 << row)):
      continue
    inputs = tuple((row >> bit) & 1 for bit in range(input_count))
    actual = sum(
      bit << output
      for output, bit in enumerate(circuit.evaluate(inputs))
    )
    if actual not in patterns:
      raise AssertionError("reconstructed chain violates the relation")
  return GeneralizedGateSynthesisResult(
    "sat", circuit, variables.next - 1, len(formula.hard),
    perf_counter() - started,
    "direct weighted MaxSAT jointly synthesized topology and codewords",
  )
