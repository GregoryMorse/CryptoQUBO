"""Exact catalog of small reusable QUBO arithmetic gadgets.

The catalog deliberately stores physical-variable relations, not merely a
name and a coefficient vector.  Every entry can therefore be exhaustively
reverified without a solver before it is used by a larger compiler.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import itertools
from typing import Callable, Iterable, Sequence

from .multiplication_qubo import (
  coefficient_two_full_adder_qubo,
  coefficient_two_product_full_adder_qubo,
  product_full_adder_qubo,
)


Predicate = Callable[[tuple[int, ...]], bool]


@dataclass(frozen=True)
class QuboGadget:
  identifier: str
  variables: tuple[str, ...]
  interface_variables: tuple[str, ...]
  witness_variables: tuple[str, ...]
  linear: tuple[int, ...]
  quadratic: tuple[tuple[int, int, int], ...]
  constant: int
  relation: str
  predicate: Predicate = field(repr=False, compare=False)
  source: str = ""
  composition: str = ""

  def energy(self, assignment: Sequence[int | bool]) -> int:
    if len(assignment) != len(self.variables):
      raise ValueError(f"expected {len(self.variables)} bits")
    bits = tuple(map(int, assignment))
    return (
      self.constant
      + sum(value * bit for value, bit in zip(self.linear, bits))
      + sum(value * bits[first] * bits[second]
            for first, second, value in self.quadratic)
    )

  def audit(self) -> dict:
    zero_rows = []
    positive = []
    for assignment in itertools.product((0, 1), repeat=len(self.variables)):
      energy = self.energy(assignment)
      if energy < 0:
        raise AssertionError(f"{self.identifier} has negative energy")
      valid = bool(self.predicate(assignment))
      if (energy == 0) != valid:
        raise AssertionError(
          f"{self.identifier} zero set disagrees at {assignment}: {energy}"
        )
      if energy == 0:
        zero_rows.append(assignment)
      else:
        positive.append(energy)
    encoded = ";".join("".join(map(str, row)) for row in zero_rows)
    degrees = [0] * len(self.variables)
    for first, second, value in self.quadratic:
      if value:
        degrees[first] += 1
        degrees[second] += 1
    values = [self.constant, *self.linear]
    values.extend(value for _first, _second, value in self.quadratic)
    return {
      "physical_variables": len(self.variables),
      "interface_variables": len(self.interface_variables),
      "witness_variables": len(self.witness_variables),
      "max_abs_coefficient": max(map(abs, values), default=0),
      "max_abs_field": max(map(abs, self.linear), default=0),
      "max_abs_coupler": max(
        (abs(value) for _first, _second, value in self.quadratic),
        default=0,
      ),
      "nonzero_coefficients": sum(value != 0 for value in values),
      "quadratic_couplers": sum(
        value != 0 for _first, _second, value in self.quadratic
      ),
      "maximum_degree": max(degrees, default=0),
      "zero_rows": len(zero_rows),
      "positive_gap": min(positive, default=0),
      "maximum_energy": max(positive, default=0),
      "zero_set_sha256": hashlib.sha256(encoded.encode("ascii")).hexdigest(),
    }

  def formula(self) -> str:
    terms = []
    if self.constant:
      terms.append(str(self.constant))
    for name, value in zip(self.variables, self.linear):
      if value:
        terms.append(f"{value:+d}*{name}")
    for first, second, value in self.quadratic:
      if value:
        terms.append(
          f"{value:+d}*{self.variables[first]}*{self.variables[second]}"
        )
    rendered = " ".join(terms) if terms else "0"
    return rendered.lstrip("+")

  def record(self) -> dict:
    return {
      "id": self.identifier,
      "variables": list(self.variables),
      "interface_variables": list(self.interface_variables),
      "witness_variables": list(self.witness_variables),
      "relation": self.relation,
      "linear": {
        name: value for name, value in zip(self.variables, self.linear) if value
      },
      "quadratic": [
        [self.variables[first], self.variables[second], value]
        for first, second, value in self.quadratic if value
      ],
      "constant": self.constant,
      "formula": self.formula(),
      "source": self.source,
      "composition": self.composition,
      **self.audit(),
    }


def _gadget(
    identifier: str,
    variables: Sequence[str],
    interface: Sequence[str],
    witnesses: Sequence[str],
    linear: Sequence[int],
    quadratic: Iterable[tuple[int, int, int]],
    constant: int,
    relation: str,
    predicate: Predicate,
    source: str,
    composition: str,
) -> QuboGadget:
  variables = tuple(variables)
  linear = tuple(map(int, linear))
  quadratic = tuple(
    (int(first), int(second), int(value))
    for first, second, value in quadratic if value
  )
  if len(linear) != len(variables):
    raise ValueError("linear vector and variables disagree")
  return QuboGadget(
    identifier, variables, tuple(interface), tuple(witnesses), linear,
    quadratic, int(constant), relation, predicate, source, composition,
  )


def _unpack_encoding(
    identifier: str,
    original_names: Sequence[str],
    auxiliary_names: Sequence[str],
    coefficients: Sequence[int],
    relation: str,
    predicate: Predicate,
    source: str,
    composition: str,
) -> QuboGadget:
  original_names = tuple(original_names)
  auxiliary_names = tuple(auxiliary_names)
  names = (*original_names, *auxiliary_names)
  n, nsubs = len(original_names), len(auxiliary_names)
  cursor = 0
  linear = [int(value) for value in coefficients[cursor:cursor + n]]
  cursor += n
  quadratic = []
  for first in range(n):
    for second in range(first + 1, n):
      value = int(coefficients[cursor])
      cursor += 1
      if value:
        quadratic.append((first, second, value))
  for auxiliary in range(nsubs):
    for original in range(n):
      value = int(coefficients[cursor])
      cursor += 1
      if value:
        quadratic.append((original, n + auxiliary, value))
  linear.extend(int(value) for value in coefficients[cursor:cursor + nsubs])
  cursor += nsubs
  for first in range(nsubs):
    for second in range(first + 1, nsubs):
      value = int(coefficients[cursor])
      cursor += 1
      if value:
        quadratic.append((n + first, n + second, value))
  constant = int(coefficients[cursor])
  cursor += 1
  if cursor != len(coefficients):
    raise ValueError("unrecognized QUBO coefficient layout")
  return _gadget(
    identifier, names, original_names, auxiliary_names, linear, quadratic,
    constant, relation, predicate, source, composition,
  )


def build_gadget_catalog() -> tuple[QuboGadget, ...]:
  result = [
    _gadget(
      "pin_zero", ("x",), ("x",), (), (1,), (), 0, "x=0",
      lambda row: row[0] == 0,
      "standard Boolean pin", "Nonnegative fixed-zero boundary atom.",
    ),
    _gadget(
      "pin_one", ("x",), ("x",), (), (-1,), (), 1, "x=1",
      lambda row: row[0] == 1,
      "standard Boolean pin", "Nonnegative fixed-one boundary atom.",
    ),
    _gadget(
      "equality", ("x", "y"), ("x", "y"), (), (1, 1),
      ((0, 1, -2),), 0, "x=y", lambda row: row[0] == row[1],
      "(x-y)^2", "Use in paths to bound fanout without changing semantics.",
    ),
    _gadget(
      "not", ("x", "y"), ("x", "y"), (), (-1, -1),
      ((0, 1, 2),), 1, "y=1-x", lambda row: row[1] == 1 - row[0],
      "(x+y-1)^2", "Free logical polarity change with one physical edge.",
    ),
    _gadget(
      "and_direct", ("x", "y", "z"), ("x", "y", "z"), (),
      (0, 0, 3), ((0, 1, 1), (0, 2, -2), (1, 2, -2)), 0,
      "z=x*y", lambda row: row[2] == row[0] * row[1],
      "Rosenberg AND penalty", "Minimum-wire AND; coefficient three.",
    ),
    _gadget(
      "and_one_input_complement_q2", ("a", "b", "z"),
      ("a", "b", "z"), (), (0, 1, 1),
      ((0, 1, -1), (0, 2, 2), (1, 2, -2)), 0,
      "z=(1-a)*b",
      lambda row: row[2] == (1 - row[0]) * row[1],
      "exact global zero-private-state synthesis",
      "Minimum-wire coefficient-two AND in a complemented-input gauge.",
    ),
    _gadget(
      "and_duplicate_q2", ("x", "y", "z", "w"),
      ("x", "y", "z"), ("w",), (0, 0, 2, 2),
      ((0, 1, 1), (0, 2, -1), (0, 3, -1), (1, 2, -1),
       (1, 3, -1), (2, 3, -1)), 0,
      "z=w=x*y", lambda row: row[2] == row[3] == row[0] * row[1],
      "mobius.tex duplicated-output AND tile",
      "One output copy trades one variable for strict max-Q2.",
    ),
    _gadget(
      "and_complemented_dual_q1", ("a", "b", "z", "w"),
      ("a", "b", "z"), ("w",), (0, 0, -1, 0),
      ((0, 1, 1), (0, 2, 1), (0, 3, -1), (1, 2, 1),
       (1, 3, -1), (2, 3, 1)), 1,
      "z=(1-a)*(1-b), w=1-z",
      lambda row: row[2] == (1 - row[0]) * (1 - row[1])
      and row[3] == 1 - row[2],
      "annealer_friendly_factor_port_qubo.tex, H_AND2",
      "Coefficient-one tile in the complemented factor gauge.",
    ),
    _gadget(
      "majority_direct", ("a", "b", "c", "m"),
      ("a", "b", "c", "m"), (), (0, 0, 0, 3),
      ((0, 1, 1), (0, 2, 1), (1, 2, 1),
       (0, 3, -2), (1, 3, -2), (2, 3, -2)), 0,
      "m=majority(a,b,c)",
      lambda row: row[3] == int(sum(row[:3]) >= 2),
      "standard majority penalty",
      "Minimum-wire majority; coefficient three.",
    ),
    _gadget(
      "majority_one_input_complement_q2", ("a", "b", "c", "m"),
      ("a", "b", "c", "m"), (), (0, 1, 1, 1),
      ((0, 1, -1), (0, 2, -1), (0, 3, 2),
       (1, 2, 1), (1, 3, -2), (2, 3, -2)), 0,
      "m=majority(1-a,b,c)",
      lambda row: row[3] == int((1 - row[0]) + row[1] + row[2] >= 2),
      "exact global zero-private-state synthesis",
      "Minimum-wire coefficient-two majority in a complemented-input gauge.",
    ),
    _gadget(
      "majority_duplicate_q2", ("a", "b", "c", "m", "w"),
      ("a", "b", "c", "m"), ("w",), (0, 0, 0, 2, 2),
      ((0, 1, 1), (0, 2, 1), (1, 2, 1),
       (0, 3, -1), (0, 4, -1), (1, 3, -1), (1, 4, -1),
       (2, 3, -1), (2, 4, -1), (3, 4, -1)), 0,
      "m=w=majority(a,b,c)",
      lambda row: row[3] == row[4] == int(sum(row[:3]) >= 2),
      "mobius.tex duplicated-output majority tile",
      "Zero input fields make equality-chain fanout coefficient-safe.",
    ),
  ]

  full_adder_direct = _gadget(
    "full_adder_direct", ("a", "b", "c", "s", "t"),
    ("a", "b", "c", "s", "t"), (), (1, 1, 1, 1, 4),
    tuple(
      (first, second, 2 * coefficient[first] * coefficient[second])
      for coefficient in ((1, 1, 1, -1, -2),)
      for first in range(5) for second in range(first + 1, 5)
    ), 0, "a+b+c=s+2*t",
    lambda row: row[0] + row[1] + row[2] == row[3] + 2 * row[4],
    "square of the full-adder balance equation",
    "Zero-extra-variable 3:2 counter; max coefficient four.",
  )
  result.append(full_adder_direct)

  full_adder_q2 = coefficient_two_full_adder_qubo()
  result.append(_unpack_encoding(
    "full_adder_duplicate_carry_q2", ("a", "b", "c", "s", "t", "u"),
    (), full_adder_q2.coefficients, "a+b+c=s+2*t, u=t",
    lambda row: row[0] + row[1] + row[2] == row[3] + 2 * row[4]
    and row[5] == row[4],
    "multiplication_qubo.coefficient_two_full_adder_qubo",
    "One routed carry copy gives a strict max-Q2 3:2 counter.",
  ))

  product_direct = product_full_adder_qubo()
  result.append(_unpack_encoding(
    "product_full_adder_direct", ("p", "q", "a", "b", "s", "c"), (),
    product_direct.coefficients, "p+q+a*b=s+2*c",
    lambda row: row[0] + row[1] + row[2] * row[3]
    == row[4] + 2 * row[5],
    "multiplication_qubo.product_full_adder_qubo",
    "Minimum-wire fused partial-product/full-adder relation.",
  ))

  product_q2 = coefficient_two_product_full_adder_qubo()
  result.append(_unpack_encoding(
    "product_full_adder_q2", ("p", "q", "a", "b", "s", "c"),
    ("z", "w", "u"), product_q2.coefficients,
    "p+q+a*b=s+2*c, z=w=a*b, u=c",
    lambda row: row[0] + row[1] + row[2] * row[3]
    == row[4] + 2 * row[5]
    and row[6] == row[7] == row[2] * row[3]
    and row[8] == row[5],
    "multiplication_qubo.coefficient_two_product_full_adder_qubo",
    "Fuses product formation and carry transition with zero factor fields.",
  ))

  # Construction-time audits make the checked-in catalog executable rather
  # than documentary.  Identifiers are stable external keys.
  identifiers = [gadget.identifier for gadget in result]
  if len(identifiers) != len(set(identifiers)):
    raise AssertionError("duplicate gadget identifier")
  for gadget in result:
    gadget.audit()
  return tuple(result)


GADGET_CATALOG = build_gadget_catalog()
