"""QUBO-aware two-level logic baselines for modular relations.

The direct modular QUBO search treats every auxiliary as an unrestricted
witness column.  This module provides a complementary constructive upper
bound: view a unit modular product as an inverse permutation, or modular
squaring as a function, minimize its output bits with Espresso, share product
cubes across outputs, and price the resulting multi-input AND/OR circuit by
the exact logarithmic positive-monomial quadratization.

The reported count is a certified *construction-class* upper bound.  It is
not a claim that the two-level circuit, or its QUBO, is globally minimum.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import gcd, isqrt
from typing import Iterable, Sequence


__all__ = [
  "LogicCube",
  "ExactModularXAGSynthesis",
  "DisjointDNFQubo",
  "TwoLevelLogicCost",
  "TwoLevelModularSynthesis",
  "canonical_modular_function",
  "canonical_modular_domain_auxiliaries",
  "partial_function_domain_auxiliaries",
  "compile_disjoint_relation_dnf",
  "radix_witness_function",
  "evaluate_two_level_outputs",
  "positive_monomial_auxiliaries",
  "synthesize_modular_two_level",
  "synthesize_radix_witness_two_level",
  "synthesize_modular_xag_exact",
]


@dataclass(frozen=True, order=True)
class LogicCube:
  """A conjunction of signed zero-based input literals."""

  literals: tuple[int, ...]

  def __post_init__(self) -> None:
    if any(literal == 0 for literal in self.literals):
      raise ValueError("cube literals use +/- (input_index + 1)")
    if tuple(sorted(self.literals, key=lambda value: (abs(value), value))) != (
      self.literals
    ):
      raise ValueError("cube literals must be sorted canonically")
    if len({abs(literal) for literal in self.literals}) != len(self.literals):
      raise ValueError("a cube cannot contain an input twice")

  @property
  def degree(self) -> int:
    return len(self.literals)

  def evaluate(self, input_value: int) -> bool:
    return all(
      bool(input_value & (1 << (abs(literal) - 1))) == (literal > 0)
      for literal in self.literals
    )


@dataclass(frozen=True)
class TwoLevelLogicCost:
  """Lexicographic structural cost of one shared two-level implementation."""

  auxiliary_variables: int
  internal_cube_variables: int
  gate_quadratization_auxiliaries: int
  domain_auxiliaries: int
  distinct_nonlinear_cubes: int
  product_literals: int
  wide_gate_count: int
  estimated_cnf_clauses: int

  @property
  def lexicographic_key(self) -> tuple[int, ...]:
    return (
      self.auxiliary_variables,
      self.product_literals,
      self.estimated_cnf_clauses,
      self.distinct_nonlinear_cubes,
    )


@dataclass(frozen=True)
class TwoLevelModularSynthesis:
  relation: str
  modulus: int
  target: int | None
  input_bits: int
  output_bits: int
  output_inverted: tuple[bool, ...]
  output_cubes: tuple[tuple[LogicCube, ...], ...]
  valid_inputs: tuple[int, ...]
  output_values: tuple[int | None, ...]
  cost: TwoLevelLogicCost
  espresso_runs: int


@dataclass(frozen=True)
class ExactModularXAGSynthesis:
  """An exact minimum-AND XAG and its solver-free ideal-QUBO metrics."""

  relation: str
  modulus: int
  target: int | None
  input_bits: int
  output_bits: int
  gate_supports: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]
  output_supports: tuple[tuple[int, ...], ...]
  and_gates: int
  linear_input_count: int
  circuit_auxiliary_variables: int
  domain_auxiliaries: int
  total_auxiliary_upper_bound: int
  maximum_absolute_circuit_coefficient: int
  circuit_quadratic_terms: int


@dataclass(frozen=True)
class DisjointDNFQubo:
  """Sparse exact QUBO for an OR of disjoint full semantic minterms."""

  semantic_variables: int
  satisfying_rows: tuple[int, ...]
  constant: int
  terms: tuple[tuple[int, int, int], ...]

  @property
  def auxiliary_variables(self) -> int:
    return len(self.satisfying_rows)

  @property
  def variable_count(self) -> int:
    return self.semantic_variables + self.auxiliary_variables

  @property
  def maximum_absolute_coefficient(self) -> int:
    return max(
      (abs(coefficient) for _, _, coefficient in self.terms),
      default=abs(self.constant),
    )

  def energy(self, semantic_row: int, auxiliary_label: int) -> int:
    bits = tuple(
      (semantic_row >> index) & 1
      for index in range(self.semantic_variables)
    ) + tuple(
      (auxiliary_label >> index) & 1
      for index in range(self.auxiliary_variables)
    )
    return self.constant + sum(
      coefficient * bits[first] * bits[second]
      for first, second, coefficient in self.terms
    )


def compile_disjoint_relation_dnf(
  satisfying_rows: Sequence[int],
  semantic_variables: int,
) -> DisjointDNFQubo:
  """Compile ``OR(row == satisfying_row)`` with one low-cost aux per row.

  For the match literals ``z_1,...,z_d`` of a full minterm,

  ``-prod(z_i) = min_a a * (d - 1 - sum(z_i))``.

  Distinct full minterms are disjoint, so adding these reductions to the
  constant one yields an exact nonnegative ideal QUBO for their union.
  """

  if semantic_variables < 1:
    raise ValueError("semantic_variables must be positive")
  limit = 1 << semantic_variables
  rows = tuple(sorted(set(int(row) for row in satisfying_rows)))
  if not rows or any(not 0 <= row < limit for row in rows):
    raise ValueError("satisfying rows must be a nonempty subset of the cube")
  terms = []
  for auxiliary, row in enumerate(rows):
    auxiliary_index = semantic_variables + auxiliary
    ones = row.bit_count()
    linear = ones - 1
    if linear:
      terms.append((auxiliary_index, auxiliary_index, linear))
    for index in range(semantic_variables):
      terms.append((
        index,
        auxiliary_index,
        -1 if row & (1 << index) else 1,
      ))
  return DisjointDNFQubo(
    semantic_variables,
    rows,
    1,
    tuple(terms),
  )


def positive_monomial_auxiliaries(width: int) -> int:
  """Return the exact auxiliary count for one positive width-``width`` monomial."""

  if width < 0:
    raise ValueError("monomial width must be nonnegative")
  if width <= 2:
    return 0
  return (width - 1).bit_length() - 1


def canonical_modular_function(
  modulus: int,
  *,
  relation: str,
  target: int | None = None,
) -> tuple[int, tuple[int | None, ...]]:
  """Return a canonical binary modular function with invalid inputs as ``None``.

  ``relation="square"`` represents ``y = x**2 mod modulus`` on
  ``0 <= x < modulus``.  ``relation="fixed_product"`` represents the unit
  relation ``x*y = target mod modulus`` as the partial function
  ``y = target/x``.  The latter is valid precisely on unit residues and is
  therefore useful for prime moduli and, more generally, coprime targets.
  """

  if modulus < 2:
    raise ValueError("modulus must be at least two")
  input_bits = (modulus - 1).bit_length()
  size = 1 << input_bits
  if relation == "square":
    if target is not None:
      raise ValueError("variable-output square synthesis has no fixed target")
    values = tuple(
      x * x % modulus if x < modulus else None for x in range(size)
    )
  elif relation == "fixed_product":
    if target is None:
      raise ValueError("fixed_product synthesis requires a target")
    target %= modulus
    if gcd(target, modulus) != 1:
      raise ValueError(
        "the functional baseline currently requires a unit target"
      )
    values = tuple(
      target * pow(x, -1, modulus) % modulus
      if x < modulus and gcd(x, modulus) == 1
      else None
      for x in range(size)
    )
  else:
    raise ValueError("relation must be 'square' or 'fixed_product'")
  return input_bits, values


def _ast_cubes(node) -> tuple[LogicCube, ...]:
  kind = node[0]
  if kind == "const":
    return (LogicCube(()),) if node[1] else ()
  if kind == "lit":
    return (LogicCube((int(node[1]),)),)
  if kind == "and":
    literals = tuple(sorted(
      (int(child[1]) for child in node[1:]),
      key=lambda value: (abs(value), value),
    ))
    if any(child[0] != "lit" for child in node[1:]):
      raise ValueError("Espresso returned a non-two-level product")
    return (LogicCube(literals),)
  if kind == "or":
    cubes = []
    for child in node[1:]:
      cubes.extend(_ast_cubes(child))
    return tuple(sorted(set(cubes)))
  raise ValueError(f"unsupported Espresso AST node {kind!r}")


def _truth_tables(
  input_bits: int,
  output_bits: int,
  output_values: Sequence[int | None],
  inverted: Sequence[bool],
):
  from pyeda.inter import exprvars, truthtable

  variables = exprvars("x", input_bits)
  tables = []
  for output in range(output_bits):
    flip = int(bool(inverted[output]))
    characters = []
    for value in output_values:
      if value is None:
        characters.append("-")
      else:
        characters.append(str(((value >> output) & 1) ^ flip))
    tables.append(truthtable(variables, "".join(characters)))
  return tuple(tables)


def _espresso_outputs(
  input_bits: int,
  output_bits: int,
  output_values: Sequence[int | None],
  inverted: Sequence[bool],
) -> tuple[tuple[LogicCube, ...], ...]:
  from pyeda.inter import espresso_tts

  expressions = espresso_tts(*_truth_tables(
    input_bits, output_bits, output_values, inverted
  ))
  return tuple(_ast_cubes(expression.to_ast()) for expression in expressions)


def _range_dnf_auxiliaries(modulus: int, input_bits: int) -> int:
  """Price the disjoint prefix DNF for ``0 <= x < modulus``."""

  if modulus == 1 << input_bits:
    return 0
  return sum(
    1
    for bit in range(input_bits - 1, -1, -1)
    if modulus & (1 << bit) and input_bits - bit > 2
  )


def _domain_auxiliaries(
  modulus: int,
  input_bits: int,
  relation: str,
) -> int:
  result = _range_dnf_auxiliaries(modulus, input_bits)
  if relation == "fixed_product":
    # For prime moduli this and the range predicate describe all unit inputs.
    # Composite unit domains need additional factor-specific predicates.
    if any(modulus % divisor == 0 for divisor in range(2, isqrt(modulus) + 1)):
      units = sum(gcd(value, modulus) == 1 for value in range(modulus))
      # A conservative disjoint-minterm domain baseline.
      return units
    result += positive_monomial_auxiliaries(input_bits)
  return result


def canonical_modular_domain_auxiliaries(
  modulus: int,
  *,
  relation: str,
) -> int:
  """Return the constructive canonical-input domain penalty width."""

  if modulus < 2:
    raise ValueError("modulus must be at least two")
  return _domain_auxiliaries(
    modulus, (modulus - 1).bit_length(), relation
  )


def _score_outputs(
  modulus: int,
  relation: str,
  input_bits: int,
  output_cubes: Sequence[Sequence[LogicCube]],
  domain_auxiliary_override: int | None = None,
) -> TwoLevelLogicCost:
  usage: dict[LogicCube, int] = {}
  terminal_cubes = set()
  for cubes in output_cubes:
    for cube in set(cubes):
      if cube.degree >= 2:
        usage[cube] = usage.get(cube, 0) + 1
    if len(cubes) == 1 and cubes[0].degree >= 2:
      terminal_cubes.add(cubes[0])

  nonlinear = tuple(sorted(usage))
  internal_cubes = sum(cube not in terminal_cubes for cube in nonlinear)
  cube_gate_aux = sum(
    positive_monomial_auxiliaries(cube.degree + 1)
    for cube in nonlinear
  )
  output_gate_aux = sum(
    positive_monomial_auxiliaries(len(cubes) + 1)
    for cubes in output_cubes
    if len(cubes) >= 2
  )
  domain_aux = (
    _domain_auxiliaries(modulus, input_bits, relation)
    if domain_auxiliary_override is None
    else domain_auxiliary_override
  )
  gate_aux = cube_gate_aux + output_gate_aux

  cube_clauses = sum(cube.degree + 1 for cube in nonlinear)
  output_clauses = sum(
    len(cubes) + 1 if len(cubes) >= 2 else 1
    for cubes in output_cubes
  )
  return TwoLevelLogicCost(
    internal_cubes + gate_aux + domain_aux,
    internal_cubes,
    gate_aux,
    domain_aux,
    len(nonlinear),
    sum(cube.degree for cube in nonlinear),
    sum(cube.degree >= 2 for cube in nonlinear)
    + sum(len(cubes) >= 2 for cubes in output_cubes),
    cube_clauses + output_clauses,
  )


def evaluate_two_level_outputs(
  synthesis: TwoLevelModularSynthesis,
  input_value: int,
) -> int:
  result = 0
  for output, (inverted, cubes) in enumerate(zip(
      synthesis.output_inverted, synthesis.output_cubes
  )):
    value = any(cube.evaluate(input_value) for cube in cubes) ^ inverted
    result |= int(value) << output
  return result


def _orientation_candidates(output_bits: int, seed: int) -> Iterable[int]:
  yielded = set()
  for candidate in (
    seed,
    0,
    (1 << output_bits) - 1,
    *(seed ^ (1 << bit) for bit in range(output_bits)),
  ):
    if candidate not in yielded:
      yielded.add(candidate)
      yield candidate


def synthesize_modular_two_level(
  modulus: int,
  *,
  relation: str,
  target: int | None = None,
) -> TwoLevelModularSynthesis:
  """Minimize and price a shared two-level canonical modular circuit."""

  input_bits, output_values = canonical_modular_function(
    modulus, relation=relation, target=target
  )
  output_bits = input_bits
  individual = []
  espresso_runs = 0
  for output in range(output_bits):
    pair = []
    for inverted in (False, True):
      cubes = _espresso_outputs(
        input_bits,
        1,
        tuple(
          None if value is None else (value >> output) & 1
          for value in output_values
        ),
        (inverted,),
      )[0]
      espresso_runs += 1
      pair.append(cubes)
    individual.append(tuple(pair))

  # Search all output polarities cheaply using the independently minimized
  # covers.  Twelve outputs require only 4096 structural evaluations.
  best_seed = None
  best_seed_cost = None
  for orientation in range(1 << output_bits):
    covers = tuple(
      individual[output][(orientation >> output) & 1]
      for output in range(output_bits)
    )
    cost = _score_outputs(modulus, relation, input_bits, covers)
    key = cost.lexicographic_key
    if best_seed_cost is None or key < best_seed_cost:
      best_seed = orientation
      best_seed_cost = key
  if best_seed is None:
    raise AssertionError("orientation search produced no candidate")

  best = None
  for orientation in _orientation_candidates(output_bits, best_seed):
    inverted = tuple(
      bool(orientation & (1 << output)) for output in range(output_bits)
    )
    covers = _espresso_outputs(
      input_bits, output_bits, output_values, inverted
    )
    espresso_runs += 1
    cost = _score_outputs(modulus, relation, input_bits, covers)
    candidate = (cost.lexicographic_key, orientation, inverted, covers, cost)
    if best is None or candidate[:2] < best[:2]:
      best = candidate
  if best is None:
    raise AssertionError("joint Espresso search produced no candidate")
  _, _, inverted, covers, cost = best

  valid_inputs = tuple(
    index for index, value in enumerate(output_values) if value is not None
  )
  result = TwoLevelModularSynthesis(
    relation,
    modulus,
    None if target is None else target % modulus,
    input_bits,
    output_bits,
    inverted,
    covers,
    valid_inputs,
    tuple(output_values),
    cost,
    espresso_runs,
  )
  for input_value in valid_inputs:
    if evaluate_two_level_outputs(result, input_value) != output_values[input_value]:
      raise AssertionError("Espresso circuit failed exact modular verification")
  return result


def radix_witness_function(
  modulus: int,
  left_basis: Sequence[int],
  right_basis: Sequence[int],
  *,
  relation: str,
  target: int | None = None,
) -> tuple[int, int, tuple[int | None, ...]]:
  """Select one right-radix witness for every representable left assignment.

  This is appropriate when the radix coordinates are existential witnesses in
  a larger construction. It is not equivalent to preserving every satisfying
  assignment when the radix coordinates themselves are semantic outputs.
  """

  if modulus < 2:
    raise ValueError("modulus must be at least two")
  left = tuple(int(weight) % modulus for weight in left_basis)
  right = tuple(int(weight) % modulus for weight in right_basis)
  if not left or not right:
    raise ValueError("both radix bases must be nonempty")

  def residues(basis):
    return tuple(
      sum(
        weight for index, weight in enumerate(basis)
        if pattern & (1 << index)
      ) % modulus
      for pattern in range(1 << len(basis))
    )

  left_residues = residues(left)
  right_residues = residues(right)
  patterns_for_residue: dict[int, list[int]] = {}
  for pattern, residue in enumerate(right_residues):
    patterns_for_residue.setdefault(residue, []).append(pattern)

  values = []
  if relation == "square":
    if target is not None:
      raise ValueError("variable-output square synthesis has no fixed target")
    for residue in left_residues:
      candidates = patterns_for_residue.get(residue * residue % modulus, ())
      values.append(min(candidates) if candidates else None)
  elif relation == "fixed_product":
    if target is None:
      raise ValueError("fixed_product synthesis requires a target")
    target %= modulus
    for residue in left_residues:
      candidates = [
        pattern
        for right_residue, patterns in patterns_for_residue.items()
        if residue * right_residue % modulus == target
        for pattern in patterns
      ]
      values.append(min(candidates) if candidates else None)
  else:
    raise ValueError("relation must be 'square' or 'fixed_product'")
  return len(left), len(right), tuple(values)


def _partial_domain_auxiliaries(
  values: Sequence[int | None],
  input_bits: int,
) -> int:
  valid = sum(value is not None for value in values)
  invalid = len(values) - valid
  if not valid:
    raise ValueError("the partial modular function has an empty domain")
  if invalid == 0:
    return 0
  # Either use the disjoint valid-row DNF (one negative monomial auxiliary
  # per row), or exclude each invalid row with a positive monomial clause.
  dnf = valid if input_bits > 2 else 0
  cnf = invalid * positive_monomial_auxiliaries(input_bits)
  return min(dnf, cnf)


def partial_function_domain_auxiliaries(
  values: Sequence[int | None],
  input_bits: int,
) -> int:
  """Return the constructive domain width for a partial truth-table map."""

  return _partial_domain_auxiliaries(values, input_bits)


def synthesize_radix_witness_two_level(
  modulus: int,
  left_basis: Sequence[int],
  right_basis: Sequence[int],
  *,
  relation: str,
  target: int | None = None,
) -> TwoLevelModularSynthesis:
  """Minimize a two-level circuit for one existential radix codebook."""

  input_bits, output_bits, output_values = radix_witness_function(
    modulus,
    left_basis,
    right_basis,
    relation=relation,
    target=target,
  )
  individual = []
  espresso_runs = 0
  for output in range(output_bits):
    pair = []
    bit_values = tuple(
      None if value is None else (value >> output) & 1
      for value in output_values
    )
    for inverted in (False, True):
      pair.append(_espresso_outputs(
        input_bits, 1, bit_values, (inverted,)
      )[0])
      espresso_runs += 1
    individual.append(tuple(pair))

  domain_aux = _partial_domain_auxiliaries(output_values, input_bits)
  best_seed = None
  best_seed_cost = None
  for orientation in range(1 << output_bits):
    covers = tuple(
      individual[output][(orientation >> output) & 1]
      for output in range(output_bits)
    )
    cost = _score_outputs(
      modulus,
      relation,
      input_bits,
      covers,
      domain_auxiliary_override=domain_aux,
    )
    if best_seed_cost is None or cost.lexicographic_key < best_seed_cost:
      best_seed = orientation
      best_seed_cost = cost.lexicographic_key
  if best_seed is None:
    raise AssertionError("radix orientation search produced no candidate")

  best = None
  for orientation in _orientation_candidates(output_bits, best_seed):
    inverted = tuple(
      bool(orientation & (1 << output)) for output in range(output_bits)
    )
    covers = _espresso_outputs(
      input_bits, output_bits, output_values, inverted
    )
    espresso_runs += 1
    cost = _score_outputs(
      modulus,
      relation,
      input_bits,
      covers,
      domain_auxiliary_override=domain_aux,
    )
    candidate = (cost.lexicographic_key, orientation, inverted, covers, cost)
    if best is None or candidate[:2] < best[:2]:
      best = candidate
  if best is None:
    raise AssertionError("radix joint Espresso search produced no candidate")
  _, _, inverted, covers, cost = best

  result = TwoLevelModularSynthesis(
    relation,
    modulus,
    None if target is None else target % modulus,
    input_bits,
    output_bits,
    inverted,
    covers,
    tuple(
      index for index, value in enumerate(output_values)
      if value is not None
    ),
    output_values,
    cost,
    espresso_runs,
  )
  for input_value in result.valid_inputs:
    if evaluate_two_level_outputs(result, input_value) != output_values[input_value]:
      raise AssertionError("radix Espresso circuit failed exact verification")
  return result


def synthesize_modular_xag_exact(
  modulus: int,
  *,
  relation: str,
  target: int | None = None,
  start_gate_count: int = 0,
  guided: bool = False,
) -> ExactModularXAGSynthesis:
  """Exactly minimize AND count, then compile and score the resulting XAG.

  This exact SAT route is intended for small functions.  AND count is only
  the primary circuit-search objective; the returned QUBO metrics expose the
  gap between ordinary multiplicative complexity and physical QUBO cost.
  """

  from compiler.xag_qubo import compile_xag_qubo, evaluate_xag
  from sat_qubo.xag_lut2 import xag_min

  input_bits, partial_values = canonical_modular_function(
    modulus, relation=relation, target=target
  )
  # XAG synthesis needs total functions.  Invalid domain points are assigned
  # zero and excluded separately by the domain penalty.
  values = tuple(0 if value is None else value for value in partial_values)
  functions = tuple(
    lambda *bits, output=output: (
      values[sum(int(bit) << index for index, bit in enumerate(bits))]
      >> output
    ) & 1
    for output in range(input_bits)
  )
  result = xag_min(
    functions,
    input_bits,
    rs=start_gate_count,
    guided=guided,
    use_multixor=True,
    verbose=False,
    care=lambda *bits: partial_values[
      sum(int(bit) << index for index, bit in enumerate(bits))
    ] is not None,
  )
  if result is None:
    raise RuntimeError("exact XAG synthesis exhausted its gate bound")
  gates = tuple(result["gate_supports"])
  outputs = tuple(result["output_supports"])
  for input_value, expected in enumerate(partial_values):
    if expected is None:
      continue
    bits = tuple(
      (input_value >> position) & 1 for position in range(input_bits)
    )
    actual_bits = evaluate_xag(bits, gates, outputs)
    actual = sum(int(bit) << index for index, bit in enumerate(actual_bits))
    if actual != expected:
      raise AssertionError("exact XAG result failed Boolean verification")

  encoding = compile_xag_qubo(
    input_bits,
    gates,
    outputs,
    optimize_output_basis=True,
  )
  domain_aux = _domain_auxiliaries(modulus, input_bits, relation)
  return ExactModularXAGSynthesis(
    relation,
    modulus,
    None if target is None else target % modulus,
    input_bits,
    input_bits,
    gates,
    outputs,
    len(gates),
    int(result["linear_input_count"]),
    encoding.auxiliary_count,
    domain_aux,
    encoding.auxiliary_count + domain_aux,
    encoding.maximum_absolute_coefficient,
    len(encoding.terms),
  )
