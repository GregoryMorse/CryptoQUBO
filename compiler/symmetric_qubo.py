"""Solver-free ideal QUBOs for symmetric popcount constraints.

This module treats a symmetric Boolean constraint as a set of accepted
Hamming weights.  It deliberately distinguishes a *constraint*
``popcount(x) in K`` from the output relation ``z == [popcount(x) in K]``.
The latter needs the substitution formulas used by the gate compiler.

Three exact constructions are provided.

``popcount_interval_qubo``
    Uses the consecutive-root penalty ``D(D-1)/2``.  Bounded selector
    weights expose a continuous variable/coefficient tradeoff; in particular
    every nonsingleton interval has a max-|Q| one construction with one
    selector bit per uncovered interior weight.

``popcount_arithmetic_progression_qubo``
    Uses ``D**2`` with an affine quotient.  This includes parity and all
    modular-popcount constraints.  With unary quotient digits its coefficient
    bound is ``2*step**2`` and its auxiliary count is linear in the number of
    accepted weights.

``popcount_accept_set_qubo``
    A complete fallback for an arbitrary accepted set.  One accepted weight
    is the default and every other accepted weight gets a selector.  A
    pairwise at-most-one penalty makes this an exact solver-free construction
    with ``|K|-1`` auxiliaries.

The reported input complements are a port gauge, not additional variables.
For a complemented port the physical bit ``p`` represents the semantic bit
``1-p``.  This is the ordinary free-NOT convention used by the circuit
compiler and is essential for centering the affine penalties without large
linear fields.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import gcd
from typing import Iterable, Sequence

from compiler.atom_qubo import (
  AtomQuboEncoding,
  evaluate_qubo,
  qubo_coefficient_count,
)


__all__ = [
  "SymmetricGateQubo",
  "SymmetricPopcountQubo",
  "bounded_complete_weights",
  "bounded_two_complete_weights",
  "popcount_accept_set_qubo",
  "popcount_accept_set_coefficient_two_qubo",
  "popcount_arithmetic_progression_qubo",
  "popcount_interval_qubo",
  "popcount_modular_qubo",
  "symmetric_gate_qubo",
  "symmetric_gate_coefficient_two_qubo",
  "symmetric_parity_gate_qubo",
  "symmetric_gate_thermometer_qubo",
]


_MAX_STORED_TRUTH_INPUTS = 12
# Above twelve hidden bits the constructors' algebraic proof and stored zero
# witnesses are preferable to a 2**auxiliary brute-force audit on every call.
_MAX_REDUCED_EXHAUSTIVE_AUXILIARIES = 8


def _pair_position(variable_count: int, first: int, second: int) -> int:
  if first > second:
    first, second = second, first
  if first == second:
    return 1 + first
  before = first * (2 * variable_count - first - 1) // 2
  return 1 + variable_count + before + second - first - 1


def _primitive(values: Sequence[int]) -> tuple[int, ...]:
  divisor = 0
  for value in values:
    divisor = gcd(divisor, abs(int(value)))
  if divisor == 0:
    return tuple(map(int, values))
  return tuple(int(value) // divisor for value in values)


def _affine_product(
  weights: Sequence[int], *, consecutive_roots: bool,
) -> tuple[int, ...]:
  """Expand ``D**2`` or the integer-valued ``D(D-1)/2``.

  The affine form has zero constant.  Every coefficient of ``D(D-1)`` is
  even on Boolean variables, so primitive normalization implements division
  by two exactly in the consecutive-root case.
  """

  weights = tuple(map(int, weights))
  count = len(weights)
  coefficients = [0] * qubo_coefficient_count(count)
  for index, weight in enumerate(weights):
    coefficients[1 + index] = weight * weight
    if consecutive_roots:
      coefficients[1 + index] -= weight
  for first in range(count):
    for second in range(first + 1, count):
      coefficients[_pair_position(count, first, second)] = (
        2 * weights[first] * weights[second]
      )
  return _primitive(coefficients)


def _add_pair(
  coefficients: list[int], variable_count: int,
  first: int, second: int, value: int,
) -> None:
  coefficients[_pair_position(variable_count, first, second)] += int(value)


def bounded_complete_weights(
  total: int, maximum_weight: int,
) -> tuple[int, ...]:
  """Return a minimum-cardinality complete subset-sum radix.

  The weights sum to ``total``, are at most ``maximum_weight``, and represent
  every integer from zero through ``total``.  Greedily taking the largest
  legal next weight maximizes the reachable prefix after every digit and
  therefore minimizes the number of digits under this weight cap.
  """

  if total < 0:
    raise ValueError("total must be nonnegative")
  if maximum_weight < 1 and total:
    raise ValueError("maximum_weight must be positive")
  weights: list[int] = []
  reachable = 0
  while reachable < total:
    weight = min(maximum_weight, reachable + 1, total - reachable)
    weights.append(weight)
    reachable += weight
  weights.sort()
  reachable = 0
  for weight in weights:
    if not 1 <= weight <= reachable + 1:
      raise AssertionError("complete-radix construction left a gap")
    reachable += weight
  return tuple(weights)


def bounded_two_complete_weights(
  total: int, maximum_weight: int,
) -> tuple[int, ...]:
  """Return a minimum-cardinality radix with subset-sum gaps at most two."""

  if total < 0:
    raise ValueError("total must be nonnegative")
  if maximum_weight < 1 and total:
    raise ValueError("maximum_weight must be positive")
  weights: list[int] = []
  reachable = 0
  while reachable < total:
    weight = min(maximum_weight, reachable + 2, total - reachable)
    weights.append(weight)
    reachable += weight
  weights.sort()
  reachable = 0
  for weight in weights:
    if not 1 <= weight <= reachable + 2:
      raise AssertionError("two-complete radix construction left a gap")
    reachable += weight
  return tuple(weights)


def _subset_labels(weights: Sequence[int]) -> dict[int, tuple[int, ...]]:
  labels: dict[int, tuple[int, ...]] = {}
  for bits in product((0, 1), repeat=len(weights)):
    labels.setdefault(
      sum(weight * bit for weight, bit in zip(weights, bits)), bits
    )
  return labels


def _metrics(coefficients: Sequence[int], variable_count: int) -> dict:
  linear = tuple(map(abs, coefficients[1:1 + variable_count]))
  quadratic = tuple(map(abs, coefficients[1 + variable_count:]))
  return {
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    "max_abs_field": max(linear, default=0),
    "max_abs_coupler": max(quadratic, default=0),
    "nnz": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
  }


@dataclass(frozen=True)
class SymmetricPopcountQubo:
  """An exact popcount constraint together with its free port gauge."""

  encoding: AtomQuboEncoding
  accepted_weights: tuple[int, ...]
  input_complements: tuple[int, ...]
  selector_weights: tuple[int, ...]
  selector_values: tuple[int, ...]
  construction: str

  @property
  def input_count(self) -> int:
    return self.encoding.input_count

  def semantic_inputs(self, physical: Sequence[int | bool]) -> tuple[int, ...]:
    if len(physical) != self.input_count:
      raise ValueError(f"expected {self.input_count} physical input bits")
    complements = set(self.input_complements)
    return tuple(
      1 - int(bit) if index in complements else int(bit)
      for index, bit in enumerate(physical)
    )

  def predicate(self, physical: Sequence[int | bool]) -> bool:
    return sum(self.semantic_inputs(physical)) in self.accepted_weights

  def audit(self) -> dict:
    if self.encoding.coefficients is None:
      raise AssertionError("SAT construction has no coefficients")
    width = self.input_count + self.encoding.auxiliary_count
    verification = "construction proof"
    # The emitted QUBO depends on the semantic inputs only through popcount.
    # One representative of each weight therefore replaces all 2**n input
    # rows.  Enumerating labels remains practical for compact constructions.
    if self.encoding.auxiliary_count <= _MAX_REDUCED_EXHAUSTIVE_AUXILIARIES:
      complements = set(self.input_complements)
      accepted = set(self.accepted_weights)
      for semantic_weight in range(self.input_count + 1):
        semantic = (
          (1,) * semantic_weight
          + (0,) * (self.input_count - semantic_weight)
        )
        physical = tuple(
          1 - bit if index in complements else bit
          for index, bit in enumerate(semantic)
        )
        energies = tuple(
          evaluate_qubo(self.encoding.coefficients, physical + auxiliary)
          for auxiliary in product(
            (0, 1), repeat=self.encoding.auxiliary_count
          )
        )
        if min(energies) < 0:
          raise AssertionError(
            f"negative energy at semantic popcount {semantic_weight}"
          )
        if (0 in energies) != (semantic_weight in accepted):
          raise AssertionError(
            f"zero-set mismatch at semantic popcount {semantic_weight}"
          )
      verification = "exact reduced exhaustive audit"

    columns = self.encoding.auxiliary_truth_columns
    if columns and len(columns) != self.encoding.auxiliary_count:
      raise AssertionError("stored auxiliary-column count is inconsistent")
    if columns and columns[0]:
      for row_index, row in enumerate(product(
        (0, 1), repeat=self.input_count
      )):
        if not self.predicate(row):
          continue
        witness = tuple(column[row_index] for column in columns)
        if evaluate_qubo(self.encoding.coefficients, row + witness) != 0:
          raise AssertionError("stored auxiliary column is not a zero witness")
    return {
      "verified": True,
      "verification": verification,
      "input_count": self.input_count,
      "auxiliary_count": self.encoding.auxiliary_count,
      "physical_variables": width,
      "accepted_weights": list(self.accepted_weights),
      "input_complements": list(self.input_complements),
      "selector_weights": list(self.selector_weights),
      "selector_values": list(self.selector_values),
      "construction": self.construction,
      **_metrics(self.encoding.coefficients, width),
    }


@dataclass(frozen=True)
class SymmetricGateQubo:
  """An exact relation ``output == f(popcount(inputs))``."""

  encoding: AtomQuboEncoding
  logical_input_count: int
  accepted_weights: tuple[int, ...]
  input_complements: tuple[int, ...]
  output_complement: bool
  selector_values: tuple[int, ...]
  construction: str

  def predicate(self, physical: Sequence[int | bool]) -> bool:
    if len(physical) != self.logical_input_count + 1:
      raise ValueError("physical row has the wrong gate-interface width")
    complements = set(self.input_complements)
    semantic_weight = sum(
      1 - int(bit) if index in complements else int(bit)
      for index, bit in enumerate(physical[:-1])
    )
    output = 1 - int(physical[-1]) \
      if self.output_complement else int(physical[-1])
    return output == int(semantic_weight in self.accepted_weights)

  def audit(self) -> dict:
    if self.encoding.coefficients is None:
      raise AssertionError("SAT construction has no coefficients")
    n = self.logical_input_count
    auxiliary_count = self.encoding.auxiliary_count
    if auxiliary_count <= _MAX_REDUCED_EXHAUSTIVE_AUXILIARIES:
      complements = set(self.input_complements)
      accepted = set(self.accepted_weights)
      for semantic_weight in range(n + 1):
        semantic = (1,) * semantic_weight + (0,) * (n - semantic_weight)
        physical_inputs = tuple(
          1 - bit if index in complements else bit
          for index, bit in enumerate(semantic)
        )
        for semantic_output in (0, 1):
          physical_output = (
            1 - semantic_output if self.output_complement
            else semantic_output
          )
          energies = tuple(
            evaluate_qubo(
              self.encoding.coefficients,
              physical_inputs + (physical_output,) + auxiliary,
            )
            for auxiliary in product((0, 1), repeat=auxiliary_count)
          )
          if min(energies) < 0:
            raise AssertionError("symmetric gate has negative energy")
          valid = semantic_output == int(semantic_weight in accepted)
          if (0 in energies) != valid:
            raise AssertionError(
              "symmetric gate zero set disagrees with its relation"
            )
    width = n + 1 + auxiliary_count
    return {
      "verified": True,
      "verification": (
        "exact reduced exhaustive audit"
        if auxiliary_count <= _MAX_REDUCED_EXHAUSTIVE_AUXILIARIES
        else "solver-free construction proof"
      ),
      "logical_input_count": n,
      "interface_variables": n + 1,
      "auxiliary_count": auxiliary_count,
      "physical_variables": width,
      "accepted_weights": list(self.accepted_weights),
      "input_complements": list(self.input_complements),
      "output_complement": self.output_complement,
      "selector_values": list(self.selector_values),
      "construction": self.construction,
      **_metrics(self.encoding.coefficients, width),
    }


def _constant_constraint(
  input_count: int, accepted: bool, construction: str,
) -> SymmetricPopcountQubo:
  coefficients = [0] * qubo_coefficient_count(input_count)
  if not accepted:
    coefficients[0] = 1
  result = SymmetricPopcountQubo(
    AtomQuboEncoding(
      "sat", input_count, 0, tuple(coefficients), (), (), 0, False,
      0, 0, construction,
    ),
    tuple(range(input_count + 1)) if accepted else (),
    (), (), (), construction,
  )
  result.audit()
  return result


def _encoding_from_affine(
  input_count: int,
  accepted_weights: Sequence[int],
  input_complements: Sequence[int],
  selector_weights: Sequence[int],
  affine_weights: Sequence[int],
  witness_sum,
  construction: str,
  *,
  consecutive_roots: bool,
) -> SymmetricPopcountQubo:
  coefficients = _affine_product(
    affine_weights, consecutive_roots=consecutive_roots
  )
  auxiliary_count = len(selector_weights)
  physical_rows = (
    tuple(product((0, 1), repeat=input_count))
    if input_count <= _MAX_STORED_TRUTH_INPUTS else ()
  )
  accepted = set(map(int, accepted_weights))
  complement_set = set(map(int, input_complements))
  labels = _subset_labels(selector_weights)
  columns = [[0] * len(physical_rows) for _ in range(auxiliary_count)]
  if physical_rows:
    for row_index, row in enumerate(physical_rows):
      semantic_weight = sum(
        1 - bit if index in complement_set else bit
        for index, bit in enumerate(row)
      )
      if semantic_weight not in accepted:
        continue
      target = witness_sum(semantic_weight)
      witness = labels.get(target)
      if witness is None and consecutive_roots:
        witness = labels.get(target - 1)
      if witness is None:
        raise AssertionError("selector radix failed to cover an accepted weight")
      for index, bit in enumerate(witness):
        columns[index][row_index] = bit
  result = SymmetricPopcountQubo(
    AtomQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients,
      tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
      construction,
    ),
    tuple(map(int, accepted_weights)), tuple(map(int, input_complements)),
    tuple(map(int, selector_weights)), (), construction,
  )
  return result


def _best_capped(candidates: Iterable[SymmetricPopcountQubo], cap: int):
  feasible = []
  for candidate in candidates:
    if candidate.encoding.coefficients is None:
      raise AssertionError("constructor returned no coefficients")
    width = candidate.input_count + candidate.encoding.auxiliary_count
    metrics = _metrics(candidate.encoding.coefficients, width)
    if metrics["max_abs_coefficient"] <= cap:
      feasible.append((
        candidate.encoding.auxiliary_count, metrics["max_abs_coefficient"],
        metrics["nnz"], metrics["l1"], candidate,
      ))
  if not feasible:
    raise ValueError(f"no construction in this family meets coefficient cap {cap}")
  return min(feasible)[-1]


def popcount_interval_qubo(
  input_count: int, lower: int, upper: int, *,
  coefficient_cap: int | None = None,
) -> SymmetricPopcountQubo:
  """Encode ``lower <= popcount(x) <= upper`` without a solver.

  ``coefficient_cap`` is exact for the emitted physical QUBO, including
  fields and couplers.  Port complementation is free and is reported in the
  result.  The cap-one construction is available for every interval of at
  least two weights; singleton exact-count constraints need cap two.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  if not 0 <= lower <= upper <= input_count:
    raise ValueError("interval must lie in 0..input_count")
  if lower == 0 and upper == input_count:
    return _constant_constraint(input_count, True, "universal popcount range")
  accepted = tuple(range(lower, upper + 1))
  complements = tuple(range(lower))
  if lower == upper:
    affine = tuple([-1] * lower + [1] * (input_count - lower))
    result = _encoding_from_affine(
      input_count, accepted, complements, (), affine,
      lambda _weight: 0, "gauge-centered exact-count square",
      consecutive_roots=False,
    )
    if coefficient_cap is not None \
        and result.audit()["max_abs_coefficient"] > coefficient_cap:
      raise ValueError("exact-count square requires a larger coefficient cap")
    return result

  selector_total = upper - lower - 1

  def candidate(maximum_weight: int) -> SymmetricPopcountQubo:
    selector = bounded_two_complete_weights(selector_total, maximum_weight)
    affine = (
      tuple([-1] * lower + [1] * (input_count - lower))
      + tuple(-weight for weight in selector)
    )
    return _encoding_from_affine(
      input_count, accepted, complements, selector, affine,
      lambda weight: weight - lower,
      "gauge-centered bounded consecutive-root popcount range",
      consecutive_roots=True,
    )

  if selector_total == 0:
    result = candidate(1)
  elif coefficient_cap is None:
    result = candidate(selector_total)
  else:
    result = _best_capped(
      (candidate(maximum) for maximum in range(1, selector_total + 1)),
      coefficient_cap,
    )
  if coefficient_cap is not None \
      and result.audit()["max_abs_coefficient"] > coefficient_cap:
    raise AssertionError("coefficient-cap selection failed")
  return result


def popcount_arithmetic_progression_qubo(
  input_count: int, start: int, stop: int, step: int, *,
  coefficient_cap: int | None = None,
) -> SymmetricPopcountQubo:
  """Encode a finite arithmetic progression of accepted popcounts."""

  if input_count < 1:
    raise ValueError("input_count must be positive")
  if step < 1:
    raise ValueError("step must be positive")
  if not 0 <= start <= stop <= input_count or (stop - start) % step:
    raise ValueError("invalid arithmetic progression")
  accepted = tuple(range(start, stop + 1, step))
  quotient_total = (stop - start) // step
  complements = tuple(range(start))

  def candidate(maximum_weight: int) -> SymmetricPopcountQubo:
    selector = bounded_complete_weights(quotient_total, maximum_weight)
    affine = (
      tuple([-1] * start + [1] * (input_count - start))
      + tuple(-step * weight for weight in selector)
    )
    return _encoding_from_affine(
      input_count, accepted, complements, selector, affine,
      lambda weight: (weight - start) // step,
      "gauge-centered bounded arithmetic-progression square",
      consecutive_roots=False,
    )

  if quotient_total == 0:
    result = candidate(1)
  elif coefficient_cap is None:
    result = candidate(quotient_total)
  else:
    result = _best_capped(
      (candidate(maximum) for maximum in range(1, quotient_total + 1)),
      coefficient_cap,
    )
  if coefficient_cap is not None \
      and result.audit()["max_abs_coefficient"] > coefficient_cap:
    raise AssertionError("coefficient-cap selection failed")
  return result


def popcount_modular_qubo(
  input_count: int, modulus: int, residue: int, *,
  coefficient_cap: int | None = None,
) -> SymmetricPopcountQubo:
  """Encode ``popcount(x) == residue (mod modulus)`` exactly."""

  if modulus < 1:
    raise ValueError("modulus must be positive")
  residue %= modulus
  if modulus == 1:
    return _constant_constraint(input_count, True, "universal modulus-one")
  if residue > input_count:
    return _constant_constraint(input_count, False, "empty modular popcount")
  stop = residue + modulus * ((input_count - residue) // modulus)
  return popcount_arithmetic_progression_qubo(
    input_count, residue, stop, modulus, coefficient_cap=coefficient_cap
  )


def popcount_accept_set_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricPopcountQubo:
  """Encode an arbitrary symmetric constraint with ``|K|-1`` auxiliaries."""

  if input_count < 1:
    raise ValueError("input_count must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  if not accepted:
    return _constant_constraint(input_count, False, "empty accept set")
  if accepted == tuple(range(input_count + 1)):
    return _constant_constraint(input_count, True, "universal accept set")

  candidates = []
  for anchor in accepted:
    selector_values = tuple(weight for weight in accepted if weight != anchor)
    deltas = tuple(weight - anchor for weight in selector_values)
    complements = tuple(range(anchor))
    affine = (
      tuple([-1] * anchor + [1] * (input_count - anchor))
      + tuple(-delta for delta in deltas)
    )
    coefficients = list(_affine_product(
      affine, consecutive_roots=False
    ))
    variable_count = input_count + len(deltas)
    # No selector means the anchor.  One selector chooses another accepted
    # weight.  Pair penalties reject every multi-selector label.
    for first in range(len(deltas)):
      for second in range(first + 1, len(deltas)):
        _add_pair(
          coefficients, variable_count,
          input_count + first, input_count + second, 1,
        )
    physical_rows = (
      tuple(product((0, 1), repeat=input_count))
      if input_count <= _MAX_STORED_TRUTH_INPUTS else ()
    )
    columns = [[0] * len(physical_rows) for _ in deltas]
    complement_set = set(complements)
    if physical_rows:
      for row_index, row in enumerate(physical_rows):
        semantic_weight = sum(
          1 - bit if index in complement_set else bit
          for index, bit in enumerate(row)
        )
        if semantic_weight == anchor or semantic_weight not in accepted:
          continue
        columns[selector_values.index(semantic_weight)][row_index] = 1
    construction = "gauge-centered arbitrary accept-set selector"
    result = SymmetricPopcountQubo(
      AtomQuboEncoding(
        "sat", input_count, len(deltas), tuple(coefficients),
        tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
        construction,
      ),
      accepted, complements, (), selector_values, construction,
    )
    metrics = _metrics(tuple(coefficients), variable_count)
    candidates.append((
      metrics["max_abs_coefficient"], metrics["nnz"], metrics["l1"],
      anchor, result,
    ))
  result = min(candidates)[-1]
  result.audit()
  return result


def _symmetric_gate_default_row_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricGateQubo:
  """Construct any symmetric output gate with exactly ``input_count`` labels.

  For each popcount ``k`` the valid interface row is
  ``(k, int(k in K))``.  One row is the default and each of the other ``n``
  rows has one selector.  Two affine squares select the popcount and output;
  positive selector-pair penalties reject labels with more than one selected
  row.  No LP, MILP, SAT, or truth-table synthesis is used.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  accepted_set = set(accepted)
  candidate_rows = tuple(
    (weight, int(weight in accepted_set))
    for weight in range(input_count + 1)
  )
  candidates = []
  for anchor_weight, anchor_output in candidate_rows:
    selector_rows = tuple(
      row for row in candidate_rows if row[0] != anchor_weight
    )
    selector_values = tuple(weight for weight, _output in selector_rows)
    input_complements = tuple(range(anchor_weight))
    output_complement = bool(anchor_output)
    interface_count = input_count + 1
    auxiliary_count = input_count
    variable_count = interface_count + auxiliary_count

    input_signs = tuple(
      [-1] * anchor_weight + [1] * (input_count - anchor_weight)
    )
    count_weights = (
      input_signs
      + (0,)
      + tuple(-(weight - anchor_weight) for weight, _ in selector_rows)
    )
    output_sign = -1 if anchor_output else 1
    output_weights = (
      (0,) * input_count
      + (output_sign,)
      + tuple(-(output - anchor_output) for _weight, output in selector_rows)
    )
    first = _affine_product(count_weights, consecutive_roots=False)
    second = _affine_product(output_weights, consecutive_roots=False)
    coefficients = [left + right for left, right in zip(first, second)]
    for left in range(auxiliary_count):
      for right in range(left + 1, auxiliary_count):
        _add_pair(
          coefficients, variable_count,
          interface_count + left, interface_count + right, 1,
        )

    physical_rows = (
      tuple(product((0, 1), repeat=interface_count))
      if interface_count <= _MAX_STORED_TRUTH_INPUTS else ()
    )
    columns = [[0] * len(physical_rows) for _ in range(auxiliary_count)]
    if physical_rows:
      complement_set = set(input_complements)
      for row_index, row in enumerate(physical_rows):
        semantic_weight = sum(
          1 - bit if index in complement_set else bit
          for index, bit in enumerate(row[:-1])
        )
        semantic_output = 1 - row[-1] if output_complement else row[-1]
        if semantic_output != int(semantic_weight in accepted_set):
          continue
        if semantic_weight == anchor_weight:
          continue
        columns[selector_values.index(semantic_weight)][row_index] = 1

    construction = "default-row symmetric gate selector"
    result = SymmetricGateQubo(
      AtomQuboEncoding(
        "sat", interface_count, auxiliary_count, tuple(coefficients),
        tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
        construction,
      ),
      input_count, accepted, input_complements, output_complement,
      selector_values, construction,
    )
    metrics = _metrics(tuple(coefficients), variable_count)
    candidates.append((
      metrics["max_abs_coefficient"], metrics["nnz"], metrics["l1"],
      anchor_weight, anchor_output, result,
    ))
  result = min(candidates)[-1]
  result.audit()
  return result


def symmetric_gate_thermometer_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricGateQubo:
  """Compile any symmetric gate with ``n`` auxiliaries and max-|Q| <= 4.

  The auxiliary word is the unique thermometer representation of the input
  popcount.  Every Boolean function of a thermometer prefix is affine in its
  adjacent finite differences, so the output relation needs only one further
  squared balance.  This is a uniform bounded-coefficient construction, not
  a truth-table or coefficient search.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  accepted_set = set(accepted)
  values = tuple(int(weight in accepted_set) for weight in range(input_count + 1))
  output_complement = bool(values[0])
  gauged = tuple(value ^ int(output_complement) for value in values)
  differences = tuple(
    gauged[index] - gauged[index - 1]
    for index in range(1, input_count + 1)
  )

  interface_count = input_count + 1
  auxiliary_count = input_count
  variable_count = interface_count + auxiliary_count
  # Count balance: sum(inputs) - sum(thermometer) = 0.
  count_weights = (
    (1,) * input_count + (0,) + (-1,) * auxiliary_count
  )
  coefficients = list(_affine_product(
    count_weights, consecutive_roots=False
  ))
  # Monotonicity: u_(j+1) <= u_j.
  for index in range(auxiliary_count - 1):
    lower = interface_count + index
    upper = interface_count + index + 1
    coefficients[1 + upper] += 1
    _add_pair(coefficients, variable_count, lower, upper, -1)

  # Output balance in the free output gauge:
  # p - sum((g(j)-g(j-1))*u_j) = 0.
  output_weights = (
    (0,) * input_count
    + (1,)
    + tuple(-difference for difference in differences)
  )
  output_square = _affine_product(
    output_weights, consecutive_roots=False
  )
  coefficients = [
    left + right for left, right in zip(coefficients, output_square)
  ]

  physical_rows = (
    tuple(product((0, 1), repeat=interface_count))
    if interface_count <= _MAX_STORED_TRUTH_INPUTS else ()
  )
  columns = [[0] * len(physical_rows) for _ in range(auxiliary_count)]
  if physical_rows:
    for row_index, row in enumerate(physical_rows):
      semantic_weight = sum(row[:-1])
      semantic_output = 1 - row[-1] if output_complement else row[-1]
      if semantic_output != int(semantic_weight in accepted_set):
        continue
      for index in range(auxiliary_count):
        columns[index][row_index] = int(semantic_weight >= index + 1)

  construction = "bounded thermometer symmetric-gate compiler"
  result = SymmetricGateQubo(
    AtomQuboEncoding(
      "sat", interface_count, auxiliary_count, tuple(coefficients),
      tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
      construction,
    ),
    input_count, accepted, (), output_complement,
    tuple(range(1, input_count + 1)), construction,
  )
  audit = result.audit()
  if audit["max_abs_coefficient"] > 4:
    raise AssertionError("thermometer symmetric gate exceeded max-|Q| four")
  return result


def symmetric_gate_coefficient_two_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricGateQubo:
  """Compile any symmetric gate with ``3*n`` auxiliaries and max-|Q| <= 2.

  Three copies of the thermometer word isolate the count, monotonicity, and
  output-balance penalties.  For every position the nonnegative cell

  ``a + b + c - a*b - a*c - b*c``

  is zero exactly on ``000`` and ``111`` and otherwise one.  It therefore
  synchronizes the three copies with coefficients of magnitude one.  Each
  state bit receives at most one unit field from its main penalty and one
  from the synchronization cell; all square couplers have magnitude two.
  This proves the advertised coefficient bound uniformly, without a solver.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  accepted_set = set(accepted)
  values = tuple(int(weight in accepted_set) for weight in range(input_count + 1))
  output_complement = bool(values[0])
  gauged = tuple(value ^ int(output_complement) for value in values)
  differences = tuple(
    gauged[index] - gauged[index - 1]
    for index in range(1, input_count + 1)
  )

  interface_count = input_count + 1
  auxiliary_count = 3 * input_count
  variable_count = interface_count + auxiliary_count
  count_state = tuple(
    interface_count + index for index in range(input_count)
  )
  order_state = tuple(
    interface_count + input_count + index for index in range(input_count)
  )
  output_state = tuple(
    interface_count + 2 * input_count + index
    for index in range(input_count)
  )

  # sum(inputs) == sum(count_state).
  count_weights = (
    (1,) * input_count + (0,) + (-1,) * input_count
    + (0,) * (2 * input_count)
  )
  coefficients = list(_affine_product(
    count_weights, consecutive_roots=False
  ))

  # The second copy alone carries the monotonicity penalties.
  for index in range(input_count - 1):
    lower = order_state[index]
    upper = order_state[index + 1]
    coefficients[1 + upper] += 1
    _add_pair(coefficients, variable_count, lower, upper, -1)

  # The third copy alone carries the output balance.
  output_weights = [0] * variable_count
  output_weights[input_count] = 1
  for index, difference in enumerate(differences):
    output_weights[output_state[index]] = -difference
  output_square = _affine_product(
    output_weights, consecutive_roots=False
  )
  coefficients = [
    left + right for left, right in zip(coefficients, output_square)
  ]

  # A max-one repetition cell synchronizes the three state coordinates.
  for first, second, third in zip(count_state, order_state, output_state):
    coefficients[1 + first] += 1
    coefficients[1 + second] += 1
    coefficients[1 + third] += 1
    _add_pair(coefficients, variable_count, first, second, -1)
    _add_pair(coefficients, variable_count, first, third, -1)
    _add_pair(coefficients, variable_count, second, third, -1)

  physical_rows = (
    tuple(product((0, 1), repeat=interface_count))
    if interface_count <= _MAX_STORED_TRUTH_INPUTS else ()
  )
  columns = [[0] * len(physical_rows) for _ in range(auxiliary_count)]
  if physical_rows:
    for row_index, row in enumerate(physical_rows):
      semantic_weight = sum(row[:-1])
      semantic_output = 1 - row[-1] if output_complement else row[-1]
      if semantic_output != int(semantic_weight in accepted_set):
        continue
      thermometer = tuple(
        int(semantic_weight >= index + 1) for index in range(input_count)
      )
      witness = thermometer * 3
      for index, bit in enumerate(witness):
        columns[index][row_index] = bit

  construction = "coefficient-two triplicated-thermometer symmetric gate"
  result = SymmetricGateQubo(
    AtomQuboEncoding(
      "sat", interface_count, auxiliary_count, tuple(coefficients),
      tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
      construction,
    ),
    input_count, accepted, (), output_complement,
    tuple(range(1, input_count + 1)) * 3, construction,
  )
  audit = result.audit()
  if audit["max_abs_coefficient"] > 2:
    raise AssertionError("triplicated thermometer exceeded max-|Q| two")
  return result


def symmetric_parity_gate_qubo(
    input_count: int, *,
    even: bool = False,
    coefficient_cap: int | None = None,
) -> SymmetricGateQubo:
  """Compile routed multi-XOR/XNOR with a complete quotient radix.

  For odd parity output ``z``, the exact integer relation is

  ``sum(x_i) - z = 2 * sum(w_j y_j)``.

  Squaring it is an ideal QUBO: the wrong output makes the left side odd.
  Unary quotient weights give ``floor(n/2)`` auxiliaries and max-|Q| eight;
  larger permitted coefficients allow wider complete-radix digits.  XNOR is
  the same physical construction with a complemented output port.
  """

  if input_count < 1:
    raise ValueError("input_count must be positive")
  quotient_total = input_count // 2
  interface_count = input_count + 1

  def candidate(maximum_weight: int) -> SymmetricGateQubo:
    selector = bounded_complete_weights(quotient_total, maximum_weight)
    affine = (
      (1,) * input_count + (-1,)
      + tuple(-2 * weight for weight in selector)
    )
    coefficients = _affine_product(affine, consecutive_roots=False)
    labels = _subset_labels(selector)
    physical_rows = (
      tuple(product((0, 1), repeat=interface_count))
      if interface_count <= _MAX_STORED_TRUTH_INPUTS else ()
    )
    columns = [[0] * len(physical_rows) for _ in selector]
    if physical_rows:
      for row_index, row in enumerate(physical_rows):
        odd_output = 1 - row[-1] if even else row[-1]
        weight = sum(row[:-1])
        if odd_output != (weight & 1):
          continue
        witness = labels[(weight - odd_output) // 2]
        for index, bit in enumerate(witness):
          columns[index][row_index] = bit
    construction = "complete-radix parity-quotient square"
    result = SymmetricGateQubo(
      AtomQuboEncoding(
        "sat", interface_count, len(selector), coefficients,
        tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
        construction,
      ),
      input_count,
      tuple(
        weight for weight in range(input_count + 1)
        if bool(not (weight & 1)) == bool(even)
      ),
      (), even, tuple(selector), construction,
    )
    result.audit()
    return result

  if quotient_total == 0:
    return candidate(1)
  choices = []
  for maximum in range(1, quotient_total + 1):
    result = candidate(maximum)
    audit = result.audit()
    if coefficient_cap is not None \
        and audit["max_abs_coefficient"] > coefficient_cap:
      continue
    choices.append((
      audit["auxiliary_count"], audit["max_abs_coefficient"],
      audit["nnz"], audit["l1"], result,
    ))
  if not choices:
    raise ValueError(
      f"parity quotient square cannot meet coefficient cap {coefficient_cap}"
    )
  return min(choices)[-1]


def popcount_accept_set_coefficient_two_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricPopcountQubo:
  """Compile any symmetric constraint with ``3*n+1`` auxiliaries at max-Q2.

  Construct the coefficient-two output gate, reinterpret its output port as
  a hidden variable, and pin the semantic output to one.  If the physical
  output is uncomplemented, ``1-z`` cancels its unit square field; if it is
  complemented, the pin ``z`` raises that field only from one to two.
  """

  gate = symmetric_gate_coefficient_two_qubo(
    input_count, accepted_weights
  )
  if gate.encoding.coefficients is None:
    raise AssertionError("solver-free gate has no coefficients")
  accepted = gate.accepted_weights
  coefficients = list(gate.encoding.coefficients)
  output = input_count
  physical_one = 0 if gate.output_complement else 1
  if physical_one:
    coefficients[0] += 1
    coefficients[1 + output] -= 1
  else:
    coefficients[1 + output] += 1

  auxiliary_count = 1 + gate.encoding.auxiliary_count
  physical_rows = (
    tuple(product((0, 1), repeat=input_count))
    if input_count <= _MAX_STORED_TRUTH_INPUTS else ()
  )
  accepted_set = set(accepted)
  columns = [[0] * len(physical_rows) for _ in range(auxiliary_count)]
  if physical_rows:
    for row_index, row in enumerate(physical_rows):
      semantic_weight = sum(row)
      if semantic_weight not in accepted_set:
        continue
      columns[0][row_index] = physical_one
      thermometer = tuple(
        int(semantic_weight >= index + 1) for index in range(input_count)
      )
      witness = thermometer * 3
      for index, bit in enumerate(witness, start=1):
        columns[index][row_index] = bit

  construction = "coefficient-two triplicated-thermometer popcount constraint"
  result = SymmetricPopcountQubo(
    AtomQuboEncoding(
      "sat", input_count, auxiliary_count, tuple(coefficients),
      tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
      construction,
    ),
    accepted, (), (), (), construction,
  )
  audit = result.audit()
  if audit["max_abs_coefficient"] > 2:
    raise AssertionError("pinned coefficient-two gate exceeded max-|Q| two")
  return result


def symmetric_gate_qubo(
  input_count: int, accepted_weights: Iterable[int],
) -> SymmetricGateQubo:
  """Return the best uniform solver-free symmetric-gate construction."""

  accepted = tuple(sorted(set(map(int, accepted_weights))))
  thermometer = symmetric_gate_thermometer_qubo(input_count, accepted)
  default_row = _symmetric_gate_default_row_qubo(input_count, accepted)
  candidates = []
  for result in (thermometer, default_row):
    audit = result.audit()
    candidates.append((
      audit["auxiliary_count"], audit["max_abs_coefficient"],
      audit["nnz"], audit["l1"], result.construction, result,
    ))
  return min(candidates)[-1]
