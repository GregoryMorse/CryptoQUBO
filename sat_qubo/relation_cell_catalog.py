"""Compiler-facing access to exact deterministic multi-output QUBO cells."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import itertools
import json
from pathlib import Path


DATA_DIRECTORY = Path(__file__).resolve().parent / "data"


def _output_word(code: int, input_word: int) -> int:
  return (code >> (2 * input_word)) & 3


def _transform_code(
    code: int, permutation: tuple[int, int, int], swap_outputs: bool,
) -> int:
  transformed = 0
  for target_word in range(8):
    source_word = sum(
      ((target_word >> permutation[index]) & 1) << index
      for index in range(3)
    )
    word = _output_word(code, source_word)
    if swap_outputs:
      word = ((word & 1) << 1) | ((word >> 1) & 1)
    transformed |= word << (2 * target_word)
  return transformed


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1, *bits,
    *(bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))),
  )


def _transport_coefficients(
    coefficients: tuple[int, ...],
    permutation: tuple[int, int, int],
    swap_outputs: bool,
) -> tuple[int, ...]:
  if len(coefficients) != 16:
    raise ValueError("a 3-input/2-output quadratic has 16 coefficients")
  # Canonical/source variable -> labeled/target variable.
  mapping = [*permutation, 4 if swap_outputs else 3, 3 if swap_outputs else 4]
  constant = coefficients[0]
  linear = [0] * 5
  for source in range(5):
    linear[mapping[source]] += coefficients[1 + source]
  quadratic = [[0] * 5 for _ in range(5)]
  cursor = 6
  for first in range(5):
    for second in range(first + 1, 5):
      target_first, target_second = sorted((mapping[first], mapping[second]))
      quadratic[target_first][target_second] += coefficients[cursor]
      cursor += 1
  return (
    constant, *linear,
    *(quadratic[first][second]
      for first in range(5) for second in range(first + 1, 5)),
  )


@dataclass(frozen=True)
class VectorRelationCell:
  code: int
  canonical_code: int
  input_permutation: tuple[int, int, int]
  swap_outputs: bool
  coefficients: tuple[int, ...]
  nnz: int
  l1_norm: int
  coefficient_bound: int

  @property
  def output_words(self) -> tuple[int, ...]:
    return tuple(_output_word(self.code, word) for word in range(8))

  def energy(self, inputs: tuple[int, int, int], outputs: tuple[int, int]) -> int:
    return sum(
      coefficient * feature
      for coefficient, feature in zip(
        self.coefficients, _features((*inputs, *outputs)),
      )
    )

  def audit(self) -> None:
    if max(map(abs, self.coefficients), default=0) > self.coefficient_bound:
      raise AssertionError("transported cell exceeds its coefficient bound")
    for inputs in itertools.product((0, 1), repeat=3):
      word = sum(bit << index for index, bit in enumerate(inputs))
      expected = _output_word(self.code, word)
      for outputs in itertools.product((0, 1), repeat=2):
        encoded = outputs[0] | (outputs[1] << 1)
        energy = self.energy(inputs, outputs)
        if energy < 0 or ((energy == 0) != (encoded == expected)):
          raise AssertionError(
            f"invalid transported cell code={self.code} row={inputs + outputs}"
          )

  def identified_qubo(
      self, ports: tuple[int, int, int, int, int],
      phases: tuple[int, int, int, int, int] = (0, 0, 0, 0, 0),
  ) -> dict:
    """Substitute shared and optionally complemented physical variables."""
    if len(ports) != 5:
      raise ValueError("expected physical bindings for three inputs and two outputs")
    if len(phases) != 5 or any(phase not in (0, 1) for phase in phases):
      raise ValueError("expected five Boolean port phases")
    variables = tuple(sorted(set(ports)))
    local = {variable: index for index, variable in enumerate(variables)}
    linear = [0] * len(variables)
    quadratic = {}
    constant = self.coefficients[0]
    for source, coefficient in enumerate(self.coefficients[1:6]):
      target = local[ports[source]]
      if phases[source]:
        constant += coefficient
        linear[target] -= coefficient
      else:
        linear[target] += coefficient
    cursor = 6
    for first in range(5):
      for second in range(first + 1, 5):
        coefficient = self.coefficients[cursor]
        cursor += 1
        target_first = local[ports[first]]
        target_second = local[ports[second]]
        # (phase + (1-2*phase)*x) is x for phase=0 and 1-x for 1.
        first_constant, first_scale = phases[first], 1 - 2 * phases[first]
        second_constant, second_scale = phases[second], 1 - 2 * phases[second]
        constant += coefficient * first_constant * second_constant
        linear[target_first] += coefficient * first_scale * second_constant
        linear[target_second] += coefficient * first_constant * second_scale
        product = coefficient * first_scale * second_scale
        if target_first == target_second:
          linear[target_first] += product  # x^2=x on the Boolean cube.
        else:
          edge = tuple(sorted((target_first, target_second)))
          quadratic[edge] = quadratic.get(edge, 0) + product
    values = [constant, *linear, *quadratic.values()]
    for assignment in itertools.product((0, 1), repeat=len(variables)):
      port_bits = tuple(
        assignment[local[port]] ^ phase
        for port, phase in zip(ports, phases)
      )
      original = self.energy(port_bits[:3], port_bits[3:])
      folded = (
        constant
        + sum(value * bit for value, bit in zip(linear, assignment))
        + sum(value * assignment[first] * assignment[second]
              for (first, second), value in quadratic.items())
      )
      if folded != original or folded < 0:
        raise AssertionError("identified relation-cell QUBO is invalid")
    return {
      "physical_ports": list(ports),
      "port_phases": list(phases),
      "distinct_variables": list(variables),
      "constant": constant,
      "linear": linear,
      "quadratic": [
        [first, second, value]
        for (first, second), value in sorted(quadratic.items()) if value
      ],
      "maximum_absolute_coefficient": max(map(abs, values), default=0),
      "nnz": sum(value != 0 for value in values),
      "l1_norm": sum(abs(value) for value in values),
    }

  def record(self) -> dict:
    return {
      "code": self.code,
      "canonical_code": self.canonical_code,
      "input_permutation": list(self.input_permutation),
      "swap_outputs": self.swap_outputs,
      "output_words_lsb_first": list(self.output_words),
      "coefficient_vector": list(self.coefficients),
      "maximum_absolute_coefficient": max(map(abs, self.coefficients)),
      "nnz": self.nnz,
      "l1_norm": self.l1_norm,
      "coefficient_bound": self.coefficient_bound,
      "verified": True,
    }


@lru_cache(maxsize=None)
def bounded_vector_relation_cells(
    coefficient_bound: int,
) -> tuple[VectorRelationCell, ...]:
  available_layers = tuple(
    bound for bound in (2, 4, 8, 16)
    if bound <= coefficient_bound and (
      DATA_DIRECTORY / f"qubo_zero_aux_vector_cells_q{bound}.json"
    ).exists()
  )
  if not available_layers or available_layers[-1] != coefficient_bound:
    raise FileNotFoundError(
      f"no exact relation-cell census at coefficient bound {coefficient_bound}"
    )
  best_by_code = {}
  for layer_bound in available_layers:
    path = DATA_DIRECTORY / f"qubo_zero_aux_vector_cells_q{layer_bound}.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("format") not in {
        "cryptoqubo.vector-output-q2-cell-census.v1",
        "cryptoqubo.vector-output-bounded-cell-census.v1",
    }:
      raise ValueError("unexpected relation-cell catalog format")
    if int(payload["coefficient_bound"]) != layer_bound:
      raise ValueError("relation-cell filename and coefficient bound disagree")
    for record in payload["records"]:
      if record["status"] != "sat":
        continue
      canonical = int(record["canonical_code"])
      source_coefficients = tuple(map(int, record["coefficient_vector"]))
      for member in record["orbit_members"]:
        member = int(member)
        transform = next(
          (permutation, swap)
          for permutation in itertools.permutations(range(3))
          for swap in (False, True)
          if _transform_code(canonical, permutation, swap) == member
        )
        coefficients = _transport_coefficients(
          source_coefficients, *transform,
        )
        actual_bound = max(map(abs, coefficients), default=0)
        cell = VectorRelationCell(
          member, canonical, transform[0], transform[1], coefficients,
          sum(value != 0 for value in coefficients),
          sum(abs(value) for value in coefficients),
          actual_bound,
        )
        cell.audit()
        score = (actual_bound, cell.nnz, cell.l1_norm, coefficients)
        incumbent = best_by_code.get(member)
        if incumbent is None or score < incumbent[0]:
          best_by_code[member] = score, cell
  cells = sorted(
    (entry[1] for entry in best_by_code.values()),
    key=lambda cell: cell.code,
  )
  if len(cells) != len({cell.code for cell in cells}):
    raise AssertionError("labeled relation-cell catalog is incomplete")
  if coefficient_bound == 2 and len(cells) != 1628:
    raise AssertionError("maxQ2 labeled relation-cell count changed")
  return tuple(cells)


def maxq2_vector_relation_cells() -> tuple[VectorRelationCell, ...]:
  return bounded_vector_relation_cells(2)


@lru_cache(maxsize=1)
def unbounded_vector_relation_cells() -> tuple[VectorRelationCell, ...]:
  """Return every labeled 3x2 relation having a verified quadratic graph."""
  path = DATA_DIRECTORY / "qubo_zero_aux_vector_cells_unbounded.json"
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload.get("format") != "cryptoqubo.vector-output-unbounded-cell-census.v1":
    raise ValueError("unexpected unbounded relation-cell catalog format")
  best_by_code = {}
  for record in payload["records"]:
    if record["status"] != "sat":
      continue
    if not record.get("verified"):
      raise AssertionError("unverified SAT relation cell in catalog")
    canonical = int(record["canonical_code"])
    source_coefficients = tuple(map(int, record["coefficient_vector"]))
    for member in record["orbit_members"]:
      member = int(member)
      transform = next(
        (permutation, swap)
        for permutation in itertools.permutations(range(3))
        for swap in (False, True)
        if _transform_code(canonical, permutation, swap) == member
      )
      coefficients = _transport_coefficients(source_coefficients, *transform)
      actual_bound = max(map(abs, coefficients), default=0)
      cell = VectorRelationCell(
        member, canonical, transform[0], transform[1], coefficients,
        sum(value != 0 for value in coefficients),
        sum(abs(value) for value in coefficients), actual_bound,
      )
      cell.audit()
      score = (actual_bound, cell.nnz, cell.l1_norm, coefficients)
      incumbent = best_by_code.get(member)
      if incumbent is None or score < incumbent[0]:
        best_by_code[member] = score, cell
  return tuple(
    sorted((entry[1] for entry in best_by_code.values()), key=lambda cell: cell.code)
  )
