"""Reusable zero- and low-auxiliary arithmetic relation tiles.

The central observation is that an integer equality between Boolean weighted
sums has the exact nonnegative QUBO ``L**2``.  Its input and output bits are
ordinary circuit wires, but it needs no *additional* quadratization witness.
This includes half/full adders, population counters, generalized parallel
counters, and multi-column compressors.

The second atom absorbs one Boolean product into an integer balance:

``L + c*d == 0``

has the exact zero-auxiliary penalty

``2*L**2 + (2*c+2*d-1)*L + c*d``.

A complementary atom conditionally selects an entire nonnegative integer
form.  For nonnegative integer forms ``R`` and ``S`` and a Boolean ``c``,

``R*S + R - c*R + c*S``

is nonnegative and vanishes exactly when ``R = c*(R+S)``.  Thus a bank of
products sharing ``c`` can sometimes be absorbed without one witness per
product, provided the surrounding arithmetic already supplies the two
nonnegative residual forms.

Both constructions are solver-free and valid for every integer value of
``L``.  They are intended as technology-mapping atoms: outputs used by later
tiles still count as physical circuit variables, but no anonymous local
auxiliaries are added.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Mapping, Sequence

from .generalized_gate_qubo import CompiledGeneralizedGateQubo


__all__ = [
  "ArithmeticRelationTile",
  "bounded_seven_term_product_counter_tile",
  "clipped_deficit_counter5_tile",
  "combine_arithmetic_tiles",
  "compile_weighted_equalities",
  "coefficient_four_seven_product_counter_tile",
  "coefficient_four_seven_term_product_counter_tile",
  "coefficient_four_signed_seven_term_product_counter_tile",
  "coefficient_six_signed_seven_product_counter_tile",
  "global_unsigned_multiplication_tile",
  "global_unsigned_square_tile",
  "modular_addition_tile",
  "modular_constant_multiplication_tile",
  "multi_product_counter_tile",
  "nonnegative_product_selector_tile",
  "modular_population_counter_tile",
  "modular_subtraction_tile",
  "modular_variable_multiplication_tile",
  "population_counter_tile",
  "product_population_counter_tile",
  "rename_arithmetic_tile",
  "unit_product_balance_tile",
  "weighted_column_compressor_tile",
  "weighted_product_balance_tile",
  "windowed_unsigned_multiplication_tile",
  "windowed_unsigned_square_tile",
]


@dataclass(frozen=True)
class ArithmeticRelationTile:
  """An exact QUBO atom together with its arithmetic zero-set predicate."""

  name: str
  input_names: tuple[str, ...]
  output_names: tuple[str, ...]
  equations: tuple[str, ...]
  qubo: CompiledGeneralizedGateQubo
  _predicate: Callable[[Mapping[str, int]], bool]
  message: str = ""

  @property
  def local_auxiliaries(self) -> int:
    return self.qubo.auxiliary_variables

  @property
  def internal_output_cost(self) -> int:
    """Physical cost when every output is internal to a larger construction."""

    return len(self.output_names)

  @property
  def maximum_absolute_coefficient(self) -> int:
    coefficients = (
      (self.qubo.offset,)
      + self.qubo.linear
      + tuple(value for _first, _second, value in self.qubo.quadratic)
    )
    return max(map(abs, coefficients), default=0)

  @property
  def quadratic_terms(self) -> int:
    return len(self.qubo.quadratic)

  def is_valid(
    self, assignment: Mapping[str, int | bool] | Sequence[int | bool]
  ) -> bool:
    if isinstance(assignment, Mapping):
      values = {
        name: int(bool(assignment[name])) for name in self.qubo.variables
      }
    else:
      if len(assignment) != len(self.qubo.variables):
        raise ValueError("relation assignment has the wrong width")
      values = dict(zip(
        self.qubo.variables, map(lambda value: int(bool(value)), assignment)
      ))
    return self._predicate(values)

  def energy(
    self, assignment: Mapping[str, int | bool] | Sequence[int | bool]
  ) -> int:
    return self.qubo.energy(assignment)


def _compiled_from_terms(
  variables: tuple[str, ...],
  offset: int,
  linear: Mapping[str, int],
  quadratic: Mapping[tuple[str, str], int],
  *,
  semantic_variables: int | None = None,
) -> CompiledGeneralizedGateQubo:
  position = {name: index for index, name in enumerate(variables)}
  semantic = len(variables) if semantic_variables is None else semantic_variables
  if not 0 <= semantic <= len(variables):
    raise ValueError("semantic variable count is out of range")
  return CompiledGeneralizedGateQubo(
    variables,
    semantic,
    len(variables) - semantic,
    offset,
    tuple(linear.get(name, 0) for name in variables),
    tuple(
      (
        min(position[first], position[second]),
        max(position[first], position[second]),
        coefficient,
      )
      for (first, second), coefficient in sorted(
        quadratic.items(),
        key=lambda item: tuple(sorted(map(position.get, item[0]))),
      )
      if coefficient
    ),
  )


def _compiled_from_dense_coefficients(
  variables: tuple[str, ...],
  coefficients: Sequence[int],
  *,
  semantic_variables: int,
) -> CompiledGeneralizedGateQubo:
  """Compile offset/linear/lexicographic-pair coefficients."""

  expected = 1 + len(variables) + len(variables) * (len(variables) - 1) // 2
  if len(coefficients) != expected:
    raise ValueError("dense QUBO coefficient vector has the wrong width")
  position = 1 + len(variables)
  quadratic: dict[tuple[str, str], int] = {}
  for first in range(len(variables)):
    for second in range(first + 1, len(variables)):
      coefficient = int(coefficients[position])
      if coefficient:
        quadratic[(variables[first], variables[second])] = coefficient
      position += 1
  return _compiled_from_terms(
    variables,
    int(coefficients[0]),
    dict(zip(variables, map(int, coefficients[1:1 + len(variables)]))),
    quadratic,
    semantic_variables=semantic_variables,
  )


def _add_square(
  *,
  scale: int,
  weights: Mapping[str, int],
  constant: int,
  linear: dict[str, int],
  quadratic: dict[tuple[str, str], int],
) -> int:
  """Accumulate ``scale * (constant + sum(weights*x))**2``."""

  for name, weight in weights.items():
    linear[name] = linear.get(name, 0) + scale * (
      weight * weight + 2 * constant * weight
    )
  items = tuple(weights.items())
  for first_position, (first, first_weight) in enumerate(items):
    for second, second_weight in items[first_position + 1:]:
      pair = tuple(sorted((first, second)))
      quadratic[pair] = (
        quadratic.get(pair, 0)
        + 2 * scale * first_weight * second_weight
      )
  return scale * constant * constant


def compile_weighted_equalities(
  name: str,
  input_names: Sequence[str],
  output_names: Sequence[str],
  equalities: Sequence[tuple[Mapping[str, int], int, str]],
  *,
  message: str = "",
) -> ArithmeticRelationTile:
  """Compile a conjunction of integer linear equalities as a sum of squares.

  Each equality is ``constant + sum(weight[name] * name) == 0``.  Every
  equality contributes one exact nonnegative quadratic atom and introduces
  no local auxiliary variables.
  """

  inputs = tuple(input_names)
  outputs = tuple(output_names)
  variables = inputs + outputs
  if len(set(variables)) != len(variables):
    raise ValueError("arithmetic relation variable names must be unique")
  known = set(variables)
  normalized = []
  offset = 0
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  for weights, constant, equation in equalities:
    unknown = set(weights) - known
    if unknown:
      raise ValueError(f"equality uses unknown variables {sorted(unknown)!r}")
    merged = {
      variable: int(weight)
      for variable, weight in weights.items()
      if int(weight)
    }
    offset += _add_square(
      scale=1,
      weights=merged,
      constant=int(constant),
      linear=linear,
      quadratic=quadratic,
    )
    normalized.append((merged, int(constant), equation))

  def predicate(values: Mapping[str, int]) -> bool:
    return all(
      constant + sum(
        weight * values[variable]
        for variable, weight in weights.items()
      ) == 0
      for weights, constant, _equation in normalized
    )

  return ArithmeticRelationTile(
    name,
    inputs,
    outputs,
    tuple(equation for _weights, _constant, equation in normalized),
    _compiled_from_terms(variables, offset, linear, quadratic),
    predicate,
    message or "sum of exact integer-equality squares; local auxiliaries=0",
  )


def combine_arithmetic_tiles(
  name: str,
  input_names: Sequence[str],
  output_names: Sequence[str],
  tiles: Sequence[ArithmeticRelationTile],
  predicate: Callable[[Mapping[str, int]], bool],
  *,
  equations: Sequence[str] = (),
  internal_names: Sequence[str] = (),
  message: str = "",
) -> ArithmeticRelationTile:
  """Compose exact nonnegative tiles by summing their QUBOs."""

  inputs = tuple(input_names)
  outputs = tuple(output_names)
  semantic = inputs + outputs
  if len(set(semantic)) != len(semantic):
    raise ValueError("combined semantic variable names must be unique")
  internals = tuple(internal_names)
  if len(set(internals)) != len(internals) or set(internals) & set(semantic):
    raise ValueError("combined internal variable names collide")
  available = set(semantic) | set(internals)
  auxiliaries = list(internals)
  offset = 0
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  for tile in tiles:
    unknown_semantic = (
      set(tile.qubo.variables[:tile.qubo.semantic_variables]) - available
    )
    if unknown_semantic:
      raise ValueError(
        f"component tile uses unknown semantic variables "
        f"{sorted(unknown_semantic)!r}"
      )
    local_auxiliaries = tile.qubo.variables[tile.qubo.semantic_variables:]
    if set(local_auxiliaries) & (available | set(auxiliaries)):
      raise ValueError("component auxiliary variable names collide")
    auxiliaries.extend(local_auxiliaries)
    offset += tile.qubo.offset
    for variable, coefficient in zip(
      tile.qubo.variables, tile.qubo.linear
    ):
      linear[variable] = linear.get(variable, 0) + coefficient
    for first, second, coefficient in tile.qubo.quadratic:
      pair = tuple(sorted((
        tile.qubo.variables[first], tile.qubo.variables[second]
      )))
      quadratic[pair] = quadratic.get(pair, 0) + coefficient
  variables = semantic + tuple(auxiliaries)
  return ArithmeticRelationTile(
    name,
    inputs,
    outputs,
    tuple(equations) or tuple(
      equation for tile in tiles for equation in tile.equations
    ),
    _compiled_from_terms(
      variables,
      offset,
      linear,
      quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    message or "sum of exact nonnegative arithmetic relation tiles",
  )


def rename_arithmetic_tile(
  tile: ArithmeticRelationTile,
  names: Mapping[str, str],
  *,
  auxiliary_prefix: str = "",
) -> ArithmeticRelationTile:
  """Instantiate a tile with circuit-global wire and witness names."""

  semantic_count = tile.qubo.semantic_variables
  renamed = {
    name: names.get(name, name)
    for name in tile.qubo.variables[:semantic_count]
  }
  renamed.update({
    name: f"{auxiliary_prefix}{name}"
    for name in tile.qubo.variables[semantic_count:]
  })
  if len(set(renamed.values())) != len(renamed):
    raise ValueError("renamed arithmetic-tile variables collide")
  variables = tuple(renamed[name] for name in tile.qubo.variables)

  def predicate(values: Mapping[str, int]) -> bool:
    return tile._predicate({
      old: values[new] for old, new in renamed.items()
    })

  return ArithmeticRelationTile(
    tile.name,
    tuple(renamed[name] for name in tile.input_names),
    tuple(renamed[name] for name in tile.output_names),
    tile.equations,
    CompiledGeneralizedGateQubo(
      variables,
      semantic_count,
      tile.qubo.auxiliary_variables,
      tile.qubo.offset,
      tile.qubo.linear,
      tile.qubo.quadratic,
    ),
    predicate,
    tile.message,
  )


def population_counter_tile(fanin: int) -> ArithmeticRelationTile:
  """Return the fused ``fanin``-input binary population counter."""

  if fanin < 1:
    raise ValueError("population-counter fan-in must be positive")
  inputs = tuple(f"x{index}" for index in range(fanin))
  outputs = tuple(f"s{bit}" for bit in range(fanin.bit_length()))
  weights = {name: 1 for name in inputs}
  weights.update({
    name: -(1 << bit) for bit, name in enumerate(outputs)
  })
  return compile_weighted_equalities(
    f"counter-{fanin}:{len(outputs)}",
    inputs,
    outputs,
    ((weights, 0, (
      " + ".join(inputs)
      + " = "
      + " + ".join(
        f"{1 << bit}*{name}" for bit, name in enumerate(outputs)
      )
    )),),
    message=(
      f"fused {fanin}:{len(outputs)} population counter; "
      "all binary count outputs share one zero-auxiliary square"
    ),
  )


def clipped_deficit_counter5_tile() -> ArithmeticRelationTile:
  """Return the exact 5:2 saturated-deficit counter discovered in the census.

  For ``s=sum(x_i)``, the exposed two-bit word ``u + 2*v`` equals
  ``clip(4-s, 0, 3)``.  This is a zero-hidden-state relation and is distinct
  from an ordinary 5:3 population counter.
  """
  inputs = tuple(f"x{index}" for index in range(5))
  outputs = ("u", "v")
  variables = inputs + outputs
  linear = {name: -8 for name in inputs}
  linear.update({"u": -11, "v": -16})
  quadratic = {
    tuple(sorted((inputs[first], inputs[second]))): 2
    for first in range(5) for second in range(first + 1, 5)
  }
  quadratic.update({(name, "u"): 3 for name in inputs})
  quadratic.update({(name, "v"): 5 for name in inputs})
  quadratic[("u", "v")] = 7

  def predicate(values: Mapping[str, int]) -> bool:
    count = sum(values[name] for name in inputs)
    return values["u"] + 2 * values["v"] == max(0, min(3, 4 - count))

  return ArithmeticRelationTile(
    "clipped-deficit-counter-5:2",
    inputs,
    outputs,
    ("u + 2*v = clip(4 - sum(x), 0, 3)",),
    _compiled_from_terms(variables, 20, linear, quadratic),
    predicate,
    "exact zero-hidden-state five-input clipped counter",
  )


def weighted_column_compressor_tile(
  input_counts: Sequence[int],
) -> ArithmeticRelationTile:
  """Fuse bits from adjacent binary columns into one binary output word."""

  counts = tuple(map(int, input_counts))
  if not counts or any(count < 0 for count in counts) or not any(counts):
    raise ValueError("column counts must be nonnegative and not all zero")
  inputs = tuple(
    f"x{column}_{index}"
    for column, count in enumerate(counts)
    for index in range(count)
  )
  maximum = sum(count << column for column, count in enumerate(counts))
  outputs = tuple(f"s{bit}" for bit in range(maximum.bit_length()))
  weights = {
    f"x{column}_{index}": 1 << column
    for column, count in enumerate(counts)
    for index in range(count)
  }
  weights.update({
    name: -(1 << bit) for bit, name in enumerate(outputs)
  })
  return compile_weighted_equalities(
    "weighted-compressor-" + "-".join(map(str, counts)),
    inputs,
    outputs,
    ((weights, 0, "weighted input sum = binary output"),),
    message=(
      "multi-column generalized parallel counter; one equality square; "
      "local auxiliaries=0"
    ),
  )


def modular_population_counter_tile(
  fanin: int,
  modulus: int,
) -> ArithmeticRelationTile:
  """Count inputs as a canonical one-hot residue plus binary quotient."""

  if fanin < 1:
    raise ValueError("modular-counter fan-in must be positive")
  if modulus < 2:
    raise ValueError("modular-counter modulus must be at least two")
  inputs = tuple(f"x{index}" for index in range(fanin))
  residues = tuple(f"r{residue}" for residue in range(modulus))
  quotient_width = (fanin // modulus).bit_length()
  quotients = tuple(f"q{bit}" for bit in range(quotient_width))
  outputs = residues + quotients
  balance = {name: 1 for name in inputs}
  balance.update({
    name: -residue for residue, name in enumerate(residues)
  })
  balance.update({
    name: -modulus * (1 << bit)
    for bit, name in enumerate(quotients)
  })
  one_hot = {name: 1 for name in residues}
  return compile_weighted_equalities(
    f"modular-counter-{fanin}-mod-{modulus}",
    inputs,
    outputs,
    (
      (balance, 0, "sum(inputs) = residue + modulus*quotient"),
      (one_hot, -1, "sum(one_hot_residue) = 1"),
    ),
    message=(
      "canonical modular population counter; two equality squares; "
      "local auxiliaries=0"
    ),
  )


def _bounded_unsigned_weights(maximum: int) -> tuple[int, ...]:
  """Minimal-width positive weights whose Boolean sums stay in [0, maximum]."""

  maximum = int(maximum)
  if maximum < 0:
    raise ValueError("bounded unsigned maximum must be nonnegative")
  if maximum == 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def modular_constant_multiplication_tile(
  modulus: int,
  multiplier: int,
) -> ArithmeticRelationTile:
  """Exact ``y = multiplier*x (mod modulus)`` using one equality square."""

  p, c = int(modulus), int(multiplier)
  if p < 2 or not 0 <= c < p:
    raise ValueError("need modulus>=2 and 0<=multiplier<modulus")
  residue_weights = _bounded_unsigned_weights(p - 1)
  quotient_weights = _bounded_unsigned_weights(max(0, c - 1))
  inputs = tuple(f"x{bit}" for bit in range(len(residue_weights)))
  residues = tuple(f"y{bit}" for bit in range(len(residue_weights)))
  quotients = tuple(f"q{bit}" for bit in range(len(quotient_weights)))
  weights = {
    name: c * weight for name, weight in zip(inputs, residue_weights)
  }
  weights.update({
    name: -weight for name, weight in zip(residues, residue_weights)
  })
  weights.update({
    name: -p * weight for name, weight in zip(quotients, quotient_weights)
  })
  return compile_weighted_equalities(
    f"multiply-mod-{p}-by-{c}",
    inputs,
    residues + quotients,
    ((weights, 0, f"{c}*x = y + {p}*q"),),
    message="fixed modular product; one equality square; local auxiliaries=0",
  )


def modular_addition_tile(modulus: int) -> ArithmeticRelationTile:
  """Exact bounded-residue ``z = x+y (mod modulus)``."""

  p = int(modulus)
  if p < 2:
    raise ValueError("modulus must be at least two")
  word_weights = _bounded_unsigned_weights(p - 1)
  x = tuple(f"x{bit}" for bit in range(len(word_weights)))
  y = tuple(f"y{bit}" for bit in range(len(word_weights)))
  z = tuple(f"z{bit}" for bit in range(len(word_weights)))
  weights = {
    **{name: weight for name, weight in zip(x, word_weights)},
    **{name: weight for name, weight in zip(y, word_weights)},
    **{name: -weight for name, weight in zip(z, word_weights)},
    "q": -p,
  }
  return compile_weighted_equalities(
    f"add-mod-{p}", x + y, z + ("q",),
    ((weights, 0, f"x + y = z + {p}*q"),),
    message="modular addition; one equality square; local auxiliaries=0",
  )


def modular_subtraction_tile(modulus: int) -> ArithmeticRelationTile:
  """Exact bounded-residue ``z = x-y (mod modulus)``."""

  p = int(modulus)
  if p < 2:
    raise ValueError("modulus must be at least two")
  word_weights = _bounded_unsigned_weights(p - 1)
  x = tuple(f"x{bit}" for bit in range(len(word_weights)))
  y = tuple(f"y{bit}" for bit in range(len(word_weights)))
  z = tuple(f"z{bit}" for bit in range(len(word_weights)))
  weights = {
    **{name: weight for name, weight in zip(x, word_weights)},
    **{name: -weight for name, weight in zip(y, word_weights)},
    **{name: -weight for name, weight in zip(z, word_weights)},
    "q": p,
  }
  return compile_weighted_equalities(
    f"subtract-mod-{p}", x + y, z + ("q",),
    ((weights, 0, f"x - y = z - {p}*q"),),
    message="modular subtraction; one equality square; local auxiliaries=0",
  )


def modular_variable_multiplication_tile(modulus: int) -> ArithmeticRelationTile:
  """Exact ``z = x*y (mod modulus)`` with schoolbook witnesses."""

  p = int(modulus)
  if p < 2:
    raise ValueError("modulus must be at least two")
  residue_weights = _bounded_unsigned_weights(p - 1)
  quotient_weights = _bounded_unsigned_weights(max(0, p - 2))
  x = tuple(f"x{bit}" for bit in range(len(residue_weights)))
  y = tuple(f"y{bit}" for bit in range(len(residue_weights)))
  z = tuple(f"z{bit}" for bit in range(len(residue_weights)))
  q = tuple(f"q{bit}" for bit in range(len(quotient_weights)))
  affine = {
    **{name: -weight for name, weight in zip(z, residue_weights)},
    **{name: -p * weight for name, weight in zip(q, quotient_weights)},
  }
  products = tuple(
    (x_name, y_name, x_weight * y_weight)
    for x_name, x_weight in zip(x, residue_weights)
    for y_name, y_weight in zip(y, residue_weights)
  )
  return weighted_product_balance_tile(
    affine,
    products,
    name=f"multiply-mod-{p}",
    output_names=z + q,
    auxiliary_prefix="__partial_product",
  )


def unit_product_balance_tile(
  linear_weights: Mapping[str, int],
  product_inputs: tuple[str, str] = ("c", "d"),
  *,
  constant: int = 0,
  name: str = "unit-product-balance",
  output_names: Sequence[str] = (),
) -> ArithmeticRelationTile:
  """Compile ``L + c*d == 0`` without a product witness.

  ``L`` is any integer affine form over Boolean variables.  The penalty

  ``2L**2 + (2c+2d-1)L + c*d``

  is nonnegative for every integer ``L`` and is zero exactly on the
  requested relation.  For ``c+d`` equal to zero, one, or two it factors as
  ``L(2L-1)``, ``L(2L+1)``, or ``(L+1)(2L+1)``, respectively.
  """

  weights = {
    variable: int(weight)
    for variable, weight in linear_weights.items()
    if int(weight)
  }
  c, d = product_inputs
  if c == d or c in weights or d in weights:
    raise ValueError("product inputs must be distinct from the linear form")
  outputs = tuple(output_names)
  if len(set(outputs)) != len(outputs) or set(outputs) - set(weights):
    raise ValueError("product-balance outputs must be unique linear variables")
  inputs = (
    tuple(variable for variable in weights if variable not in outputs)
    + (c, d)
  )
  variables = inputs + outputs
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  offset = _add_square(
    scale=2,
    weights=weights,
    constant=int(constant),
    linear=linear,
    quadratic=quadratic,
  )
  # The ``-L`` term in ``2L^2 + (2c+2d-1)L + cd``.
  offset -= int(constant)
  for variable, weight in weights.items():
    linear[variable] = linear.get(variable, 0) - weight
  for product_input in (c, d):
    linear[product_input] = (
      linear.get(product_input, 0) + 2 * int(constant)
    )
    for variable, weight in weights.items():
      pair = tuple(sorted((variable, product_input)))
      quadratic[pair] = quadratic.get(pair, 0) + 2 * weight
  pair = tuple(sorted((c, d)))
  quadratic[pair] = quadratic.get(pair, 0) + 1

  def predicate(values: Mapping[str, int]) -> bool:
    linear_value = int(constant) + sum(
      weight * values[variable] for variable, weight in weights.items()
    )
    return linear_value + values[c] * values[d] == 0

  return ArithmeticRelationTile(
    name,
    inputs,
    outputs,
    ("L + c*d = 0",),
    _compiled_from_terms(variables, offset, linear, quadratic),
    predicate,
    "unit product absorbed into an integer balance; local auxiliaries=0",
  )


def nonnegative_product_selector_tile(
  selected_weights: Mapping[str, int],
  rejected_weights: Mapping[str, int],
  selector: str = "c",
  *,
  selected_constant: int = 0,
  rejected_constant: int = 0,
  name: str = "nonnegative-product-selector",
  output_names: Sequence[str] = (),
) -> ArithmeticRelationTile:
  """Compile ``R = c*(R+S)`` with no product witnesses.

  ``R`` and ``S`` are nonnegative integer affine forms.  The exact penalty

  ``R*S + R - c*R + c*S``

  equals ``R*(S+1)`` when ``c=0`` and ``S*(R+1)`` when ``c=1``.  It is
  therefore globally nonnegative and zero exactly when ``R=0`` for ``c=0``
  or ``S=0`` for ``c=1``.  Equivalently, it enforces
  ``R = c*(R+S)`` while replacing a whole common-factor product bank by one
  quadratic atom.

  Nonnegative weights and constants are required: they are the promise that
  makes the penalty exact on *every* Boolean assignment, rather than only on
  a restricted care set.
  """

  selected = {
    variable: int(weight)
    for variable, weight in selected_weights.items()
    if int(weight)
  }
  rejected = {
    variable: int(weight)
    for variable, weight in rejected_weights.items()
    if int(weight)
  }
  if any(weight < 0 for weight in (*selected.values(), *rejected.values())):
    raise ValueError("selector residual weights must be nonnegative")
  r_constant = int(selected_constant)
  s_constant = int(rejected_constant)
  if r_constant < 0 or s_constant < 0:
    raise ValueError("selector residual constants must be nonnegative")
  if selector in selected or selector in rejected:
    raise ValueError("selector must be distinct from both residual forms")

  residual_variables = tuple(dict.fromkeys((*selected, *rejected)))
  outputs = tuple(output_names)
  if len(set(outputs)) != len(outputs) or set(outputs) - set(residual_variables):
    raise ValueError("outputs must be unique residual-form variables")
  inputs = tuple(
    variable for variable in residual_variables if variable not in outputs
  ) + (selector,)
  variables = inputs + outputs
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}

  # R*S, including x*x=x for Boolean variables shared by the forms.
  offset = r_constant * s_constant
  for variable, weight in selected.items():
    linear[variable] = linear.get(variable, 0) + weight * s_constant
  for variable, weight in rejected.items():
    linear[variable] = linear.get(variable, 0) + weight * r_constant
  for r_variable, r_weight in selected.items():
    for s_variable, s_weight in rejected.items():
      coefficient = r_weight * s_weight
      if r_variable == s_variable:
        linear[r_variable] = linear.get(r_variable, 0) + coefficient
      else:
        pair = tuple(sorted((r_variable, s_variable)))
        quadratic[pair] = quadratic.get(pair, 0) + coefficient

  # +R - c*R + c*S.
  offset += r_constant
  for variable, weight in selected.items():
    linear[variable] = linear.get(variable, 0) + weight
  linear[selector] = (
    linear.get(selector, 0) - r_constant + s_constant
  )
  for variable, weight in selected.items():
    pair = tuple(sorted((selector, variable)))
    quadratic[pair] = quadratic.get(pair, 0) - weight
  for variable, weight in rejected.items():
    pair = tuple(sorted((selector, variable)))
    quadratic[pair] = quadratic.get(pair, 0) + weight

  def predicate(values: Mapping[str, int]) -> bool:
    r_value = r_constant + sum(
      weight * values[variable] for variable, weight in selected.items()
    )
    s_value = s_constant + sum(
      weight * values[variable] for variable, weight in rejected.items()
    )
    return r_value == values[selector] * (r_value + s_value)

  return ArithmeticRelationTile(
    name,
    inputs,
    outputs,
    ("R = c*(R+S), R>=0, S>=0",),
    _compiled_from_terms(variables, offset, linear, quadratic),
    predicate,
    (
      "common-factor nonnegative integer selector; "
      "local auxiliaries=0"
    ),
  )


def weighted_product_balance_tile(
  linear_weights: Mapping[str, int],
  products: Sequence[tuple[str, str, int]],
  *,
  constant: int = 0,
  name: str = "weighted-product-balance",
  output_names: Sequence[str] = (),
  auxiliary_prefix: str = "__product",
) -> ArithmeticRelationTile:
  """Compile an affine balance plus weighted products with ``t-1`` witnesses.

  One product with coefficient ``+1`` is absorbed by the unit-product atom.
  Every other product receives an ordinary AND witness whose weight is folded
  into the affine balance.
  """

  terms = tuple((a, b, int(weight)) for a, b, weight in products)
  if not terms:
    raise ValueError("weighted product balance needs at least one product")
  if any(a == b or not weight for a, b, weight in terms):
    raise ValueError("products need distinct inputs and nonzero weights")
  absorbed = next(
    (index for index, (_a, _b, weight) in enumerate(terms) if weight == 1),
    None,
  )
  if absorbed is None:
    raise ValueError("one product must have coefficient +1")
  ordered = tuple(
    term for index, term in enumerate(terms) if index != absorbed
  ) + (terms[absorbed],)
  witnessed, final = ordered[:-1], ordered[-1]
  outputs = tuple(output_names)
  weights = {
    variable: int(weight)
    for variable, weight in linear_weights.items()
    if int(weight)
  }
  if len(set(outputs)) != len(outputs) or set(outputs) - set(weights):
    raise ValueError("outputs must be unique variables in the affine form")
  auxiliary_names = tuple(
    f"{auxiliary_prefix}_{index}" for index in range(len(witnessed))
  )
  for auxiliary, (_a, _b, weight) in zip(auxiliary_names, witnessed):
    weights[auxiliary] = weight

  product_variables = tuple(dict.fromkeys(
    variable for a, b, _weight in ordered for variable in (a, b)
  ))
  if set(product_variables) & set(auxiliary_names):
    raise ValueError("product inputs collide with generated witnesses")
  semantic_inputs = (
    tuple(variable for variable in linear_weights if variable not in outputs)
    + tuple(
      variable for variable in product_variables
      if variable not in linear_weights
    )
  )
  if len(set(semantic_inputs + outputs)) != len(semantic_inputs + outputs):
    raise ValueError("weighted product semantic names collide")
  semantic = semantic_inputs + outputs
  variables = semantic + auxiliary_names
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  offset = _add_square(
    scale=2,
    weights=weights,
    constant=int(constant),
    linear=linear,
    quadratic=quadratic,
  )
  offset -= int(constant)
  for variable, weight in weights.items():
    linear[variable] = linear.get(variable, 0) - weight
  final_c, final_d, _weight = final
  for product_input in (final_c, final_d):
    linear[product_input] = (
      linear.get(product_input, 0) + 2 * int(constant)
    )
    for variable, weight in weights.items():
      pair = tuple(sorted((variable, product_input)))
      quadratic[pair] = quadratic.get(pair, 0) + 2 * weight
  pair = tuple(sorted((final_c, final_d)))
  quadratic[pair] = quadratic.get(pair, 0) + 1

  for auxiliary, (a, b, _weight) in zip(auxiliary_names, witnessed):
    pair = tuple(sorted((a, b)))
    quadratic[pair] = quadratic.get(pair, 0) + 1
    for operand in (a, b):
      pair = tuple(sorted((operand, auxiliary)))
      quadratic[pair] = quadratic.get(pair, 0) - 2
    linear[auxiliary] = linear.get(auxiliary, 0) + 3

  def predicate(values: Mapping[str, int]) -> bool:
    affine = int(constant) + sum(
      weight * values[variable]
      for variable, weight in linear_weights.items()
    )
    return affine + sum(
      weight * values[a] * values[b] for a, b, weight in terms
    ) == 0

  return ArithmeticRelationTile(
    name,
    semantic_inputs,
    outputs,
    ("affine weighted sum + weighted Boolean products = 0",),
    _compiled_from_terms(
      variables,
      offset,
      linear,
      quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    (
      "one unit-weight product absorbed; every other product witnessed; "
      f"local auxiliaries={len(witnessed)}"
    ),
  )


def product_population_counter_tile(
  addend_count: int,
) -> ArithmeticRelationTile:
  """Fuse one Boolean product and a population counter into one QUBO atom.

  The relation is

  ``a*b + sum(x_i) = sum(2**j * s_j)``.

  It simultaneously eliminates the explicit partial-product witness and every
  anonymous carry/quadratization witness.  Only the binary result wires remain
  when the tile is embedded in a larger multiplier.
  """

  if addend_count < 0:
    raise ValueError("product-counter addend count must be nonnegative")
  addends = tuple(f"x{index}" for index in range(addend_count))
  maximum = addend_count + 1
  outputs = tuple(f"s{bit}" for bit in range(maximum.bit_length()))
  weights = {name: 1 for name in addends}
  weights.update({
    name: -(1 << bit) for bit, name in enumerate(outputs)
  })
  tile = unit_product_balance_tile(
    weights,
    ("a", "b"),
    name=f"product-counter-{addend_count + 1}:{len(outputs)}",
    output_names=outputs,
  )
  return ArithmeticRelationTile(
    tile.name,
    tile.input_names,
    tile.output_names,
    (
      "a*b"
      + (" + " + " + ".join(addends) if addends else "")
      + " = "
      + " + ".join(
        f"{1 << bit}*{name}" for bit, name in enumerate(outputs)
      ),
    ),
    tile.qubo,
    tile._predicate,
    (
      "one product plus a population counter fused by the unit-product "
      "selector; local auxiliaries=0"
    ),
  )


def multi_product_counter_tile(
  product_count: int,
  addend_count: int = 0,
) -> ArithmeticRelationTile:
  """Count Boolean products and bits with exactly ``product_count-1`` auxiliaries.

  For products ``a_i*b_i`` and ordinary Boolean addends ``x_j``, this tile
  enforces

  ``sum(a_i*b_i) + sum(x_j) = binary(s)``.

  The first ``product_count-1`` products use ordinary AND witnesses.  The last
  product is absorbed by the unit-product balance atom, so no separate witness
  is needed for it.  This generalizes both :func:`product_population_counter_tile`
  and the solver-free product-sum construction.
  """

  if product_count < 1:
    raise ValueError("multi-product counter needs at least one product")
  if addend_count < 0:
    raise ValueError("multi-product counter addend count must be nonnegative")
  products = tuple(
    (f"a{index}", f"b{index}") for index in range(product_count)
  )
  addends = tuple(f"x{index}" for index in range(addend_count))
  maximum = product_count + addend_count
  outputs = tuple(f"s{bit}" for bit in range(maximum.bit_length()))
  auxiliaries = tuple(f"__p{index}" for index in range(product_count - 1))
  inputs = tuple(
    variable for pair in products for variable in pair
  ) + addends
  semantic = inputs + outputs
  variables = semantic + auxiliaries

  # L = sum(addends) + sum(witnessed products) - binary output.
  weights = {name: 1 for name in addends + auxiliaries}
  weights.update({
    name: -(1 << bit) for bit, name in enumerate(outputs)
  })
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  offset = _add_square(
    scale=2,
    weights=weights,
    constant=0,
    linear=linear,
    quadratic=quadratic,
  )
  for variable, weight in weights.items():
    linear[variable] = linear.get(variable, 0) - weight

  final_c, final_d = products[-1]
  for product_input in (final_c, final_d):
    for variable, weight in weights.items():
      pair = tuple(sorted((variable, product_input)))
      quadratic[pair] = quadratic.get(pair, 0) + 2 * weight
  final_pair = tuple(sorted((final_c, final_d)))
  quadratic[final_pair] = quadratic.get(final_pair, 0) + 1

  # Exact AND penalties for all witnessed products.
  for (a, b), witness in zip(products[:-1], auxiliaries):
    pair = tuple(sorted((a, b)))
    quadratic[pair] = quadratic.get(pair, 0) + 1
    for operand in (a, b):
      pair = tuple(sorted((operand, witness)))
      quadratic[pair] = quadratic.get(pair, 0) - 2
    linear[witness] = linear.get(witness, 0) + 3

  def predicate(values: Mapping[str, int]) -> bool:
    total = sum(values[a] * values[b] for a, b in products)
    total += sum(values[name] for name in addends)
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return total == output

  return ArithmeticRelationTile(
    f"multi-product-counter-{product_count}-{addend_count}",
    inputs,
    outputs,
    (
      f"sum({product_count} products) + sum({addend_count} bits) "
      "= binary output",
    ),
    _compiled_from_terms(
      variables,
      offset,
      linear,
      quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    (
      "multi-product population counter; one product absorbed; "
      f"local auxiliaries={product_count - 1}"
    ),
  )


def coefficient_four_seven_term_product_counter_tile(
) -> ArithmeticRelationTile:
  """Fuse one product and six bits into a three-bit count with max-Q four.

  The exact relation is

  ``a*b + x0 + ... + x5 = s0 + 2*s1 + 4*s2``.

  Four fixed state coordinates expose ``a*b``, its complement, and copies of
  the two high output bits.  The integer certificate was obtained by exact
  minimax synthesis and then sparsity-polished; exhaustive enumeration of all
  2**15 lifted rows is inexpensive and is part of the test suite.
  """

  addends = tuple(f"x{index}" for index in range(6))
  outputs = ("s0", "s1", "s2")
  state = ("__zab", "__wnab", "__s1copy", "__s2copy")
  inputs = ("a", "b") + addends
  semantic = inputs + outputs
  variables = semantic + state
  linear = {
    **{name: 3 for name in addends},
    "s0": -1,
    "s2": 4,
    "__wnab": -4,
    "__s2copy": 4,
  }
  quadratic: dict[tuple[str, str], int] = {}

  def add_pair(first: str, second: str, coefficient: int) -> None:
    pair = tuple(sorted((first, second)))
    quadratic[pair] = quadratic.get(pair, 0) + coefficient

  add_pair("a", "b", 1)
  add_pair("a", "__zab", -2)
  add_pair("b", "__zab", -2)
  for position, first in enumerate(addends):
    for second in addends[position + 1:]:
      add_pair(first, second, 2)
    for second, coefficient in (
      ("s0", -2), ("s1", -2), ("s2", -4),
      ("__wnab", -2), ("__s1copy", -2), ("__s2copy", -4),
    ):
      add_pair(first, second, coefficient)
  for first, second, coefficient in (
    ("s0", "s1", 2), ("s0", "s2", 4),
    ("s0", "__wnab", 2), ("s0", "__s1copy", 2),
    ("s0", "__s2copy", 4), ("s1", "s2", 4),
    ("s1", "__wnab", 2), ("s1", "__s2copy", 4),
    ("s2", "__wnab", 4), ("s2", "__s1copy", 4),
    ("__zab", "__wnab", 4),
    ("__wnab", "__s1copy", 2),
    ("__wnab", "__s2copy", 4),
    ("__s1copy", "__s2copy", 4),
  ):
    add_pair(first, second, coefficient)

  def predicate(values: Mapping[str, int]) -> bool:
    total = values["a"] * values["b"] + sum(
      values[name] for name in addends
    )
    return total == sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )

  return ArithmeticRelationTile(
    "coefficient-four-one-product-seven-term-counter",
    inputs,
    outputs,
    ("a*b + sum(6 bits) = s0 + 2*s1 + 4*s2",),
    _compiled_from_terms(
      variables, 4, linear, quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    "four-state seven-term product counter; exact max-Q four",
  )


def bounded_seven_term_product_counter_tile(
  product_count: int,
) -> ArithmeticRelationTile:
  """Count seven terms with ``product_count`` fresh Boolean products.

  One product is absorbed by the max-Q-four core.  The remaining products
  are ordinary AND witnesses and the other terms are existing carry/data
  bits.  Thus the state/output cost per fresh product is ``1 + 6/p``.
  """

  if not 1 <= product_count <= 7:
    raise ValueError("seven-term counter needs between one and seven products")
  base = coefficient_four_seven_term_product_counter_tile()
  products = tuple((f"a{i}", f"b{i}") for i in range(product_count))
  addends = tuple(f"c{i}" for i in range(7 - product_count))
  outputs = ("s0", "s1", "s2")
  witnesses = tuple(f"__p{i}" for i in range(product_count - 1))
  state = ("__zab", "__wnab", "__s1copy", "__s2copy")
  inputs = tuple(name for pair in products for name in pair) + addends
  semantic = inputs + outputs
  variables = semantic + witnesses + state
  rename = {
    "a": products[-1][0],
    "b": products[-1][1],
    **{
      f"x{i}": name for i, name in enumerate(witnesses + addends)
    },
    **{name: name for name in outputs + state},
  }
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  for name, coefficient in zip(base.qubo.variables, base.qubo.linear):
    if coefficient:
      mapped = rename[name]
      linear[mapped] = linear.get(mapped, 0) + coefficient
  for first, second, coefficient in base.qubo.quadratic:
    pair = tuple(sorted((
      rename[base.qubo.variables[first]],
      rename[base.qubo.variables[second]],
    )))
    quadratic[pair] = quadratic.get(pair, 0) + coefficient

  for (a, b), witness in zip(products[:-1], witnesses):
    pair = tuple(sorted((a, b)))
    quadratic[pair] = quadratic.get(pair, 0) + 1
    for operand in (a, b):
      pair = tuple(sorted((operand, witness)))
      quadratic[pair] = quadratic.get(pair, 0) - 2
    linear[witness] = linear.get(witness, 0) + 3

  def predicate(values: Mapping[str, int]) -> bool:
    total = sum(values[a] * values[b] for a, b in products)
    total += sum(values[name] for name in addends)
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return total == output

  return ArithmeticRelationTile(
    f"bounded-seven-term-{product_count}-product-counter",
    inputs,
    outputs,
    (
      f"sum({product_count} products) + sum({7 - product_count} bits) "
      "= s0 + 2*s1 + 4*s2",
    ),
    _compiled_from_terms(
      variables, base.qubo.offset, linear, quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    "product-heavy exact counter; max-Q four or six",
  )


def coefficient_four_seven_product_counter_tile(
) -> ArithmeticRelationTile:
  """Count seven Boolean products with max-Q six and ten auxiliaries."""

  return bounded_seven_term_product_counter_tile(7)


_SIGNED_SEVEN_TERM_COUNTER_COEFFICIENTS = (
  3, 0, 0, -1, 3, 3, 3, 3, 3, -1, 0, 4, 4, -2, 0, 4,
  1, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, -2, 0, 0, 0, -2, -2, -2, -2, -2, 2, 2, 4,
  -2, 0, 2, 4, 2, 2, 2, 2, -2, -2, -4, 2, 0, -2, -4, 2, 2,
  2, -2, -2, -4, 2, 0, -2, -4, 2, 2, -2, -2, -4, 2, 0, -2,
  -4, 2, -2, -2, -4, 2, 0, -2, -4, -2, -2, -4, 2, 0, -2, -4,
  2, 4, -2, 0, 2, 4, 4, -2, 0, 0, 4, -4, 0, 4, 0, 4, -2,
  -4, 0, 0, 4,
)


def coefficient_four_signed_seven_term_product_counter_tile(
) -> ArithmeticRelationTile:
  """Count one product, one complemented bit, and five ordinary bits.

  The output stores the biased signed count

  ``a*b + (1-x0) + x1 + ... + x5``.

  Subtracting one from that output recovers a sum containing ``-x0``.  The
  max-Q-four, sparsest certificate at that bound was proved by exact MILP.
  """

  addends = tuple(f"x{index}" for index in range(6))
  outputs = ("s0", "s1", "s2")
  state = ("__zab", "__wnab", "__s1copy", "__s2copy")
  inputs = ("a", "b") + addends
  semantic = inputs + outputs
  variables = semantic + state

  def predicate(values: Mapping[str, int]) -> bool:
    total = values["a"] * values["b"] + 1 - values["x0"]
    total += sum(values[name] for name in addends[1:])
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return total == output

  return ArithmeticRelationTile(
    "coefficient-four-one-negative-seven-term-counter",
    inputs,
    outputs,
    ("a*b + (1-x0) + x1 + ... + x5 = s0 + 2*s1 + 4*s2",),
    _compiled_from_dense_coefficients(
      variables,
      _SIGNED_SEVEN_TERM_COUNTER_COEFFICIENTS,
      semantic_variables=len(semantic),
    ),
    predicate,
    "exact max-Q-four signed counter; optimal 80 nonzero coefficients",
  )


def coefficient_six_signed_seven_product_counter_tile(
) -> ArithmeticRelationTile:
  """Compress a biased sum of one negative and six positive products.

  The three-bit output is ``1 - a0*b0 + sum(a_i*b_i, i=1..6)``.  Thus the
  represented signed sum is the output minus one.  Six products are ordinary
  AND witnesses and the seventh is absorbed by the signed counter atom.
  """

  base = coefficient_four_signed_seven_term_product_counter_tile()
  products = tuple((f"a{i}", f"b{i}") for i in range(7))
  outputs = ("s0", "s1", "s2")
  witnesses = tuple(f"__p{i}" for i in range(6))
  state = ("__zab", "__wnab", "__s1copy", "__s2copy")
  inputs = tuple(name for pair in products for name in pair)
  semantic = inputs + outputs
  variables = semantic + witnesses + state
  rename = {
    "a": products[-1][0],
    "b": products[-1][1],
    **{f"x{i}": witnesses[i] for i in range(6)},
    **{name: name for name in outputs + state},
  }
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  for name, coefficient in zip(base.qubo.variables, base.qubo.linear):
    if coefficient:
      mapped = rename[name]
      linear[mapped] = linear.get(mapped, 0) + coefficient
  for first, second, coefficient in base.qubo.quadratic:
    pair = tuple(sorted((
      rename[base.qubo.variables[first]],
      rename[base.qubo.variables[second]],
    )))
    quadratic[pair] = quadratic.get(pair, 0) + coefficient
  for (a, b), witness in zip(products[:-1], witnesses):
    quadratic[tuple(sorted((a, b)))] = 1
    for operand in (a, b):
      quadratic[tuple(sorted((operand, witness)))] = -2
    linear[witness] = linear.get(witness, 0) + 3

  def predicate(values: Mapping[str, int]) -> bool:
    product_values = tuple(values[a] * values[b] for a, b in products)
    total = 1 - product_values[0] + sum(product_values[1:])
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return total == output

  return ArithmeticRelationTile(
    "coefficient-six-one-negative-seven-product-counter",
    inputs,
    outputs,
    ("1-a0*b0 + sum(i=1..6, ai*bi) = s0 + 2*s1 + 4*s2",),
    _compiled_from_terms(
      variables,
      base.qubo.offset,
      linear,
      quadratic,
      semantic_variables=len(semantic),
    ),
    predicate,
    "signed product-heavy counter; exact local max-Q six",
  )


def global_unsigned_multiplication_tile(
  first_bits: int,
  second_bits: int,
) -> ArithmeticRelationTile:
  """Return a solver-free ``first_bits`` by ``second_bits`` multiplier tile.

  The low product is bound directly to ``y0``.  Dividing the remaining balance
  by two makes either ``a0*b1`` or ``a1*b0`` a unit-weight product, which is
  absorbed without a witness.  The construction therefore uses exactly
  ``first_bits*second_bits - 2`` auxiliaries for widths at least two.
  """

  if first_bits < 2 or second_bits < 2:
    raise ValueError("global fused multiplier currently needs both widths >= 2")
  first = tuple(f"a{bit}" for bit in range(first_bits))
  second = tuple(f"b{bit}" for bit in range(second_bits))
  outputs = tuple(f"y{bit}" for bit in range(first_bits + second_bits))
  low = unit_product_balance_tile(
    {"y0": -1},
    ("a0", "b0"),
    name="multiplication-low-product",
    output_names=("y0",),
  )
  affine = {
    outputs[bit]: -(1 << (bit - 1))
    for bit in range(1, len(outputs))
  }
  products = tuple(
    (first_coordinate, second_coordinate, 1 << (i + j - 1))
    for i, first_coordinate in enumerate(first)
    for j, second_coordinate in enumerate(second)
    if i + j >= 1
  )
  residual = weighted_product_balance_tile(
    affine,
    products,
    name="multiplication-divided-residual",
    output_names=outputs[1:],
  )

  def predicate(values: Mapping[str, int]) -> bool:
    left = sum((1 << bit) * values[name] for bit, name in enumerate(first))
    right = sum((1 << bit) * values[name] for bit, name in enumerate(second))
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return left * right == output

  return combine_arithmetic_tiles(
    f"global-multiplication-{first_bits}x{second_bits}",
    first + second,
    outputs,
    (low, residual),
    predicate,
    equations=(
      "a0*b0 = y0",
      "(a*b-y0)/2 = sum(2^(k-1)*y_k)",
    ),
    message=(
      "solver-free divided multiplication balance with two unwitnessed "
      f"products; auxiliaries={first_bits * second_bits - 2}"
    ),
  )


def global_unsigned_square_tile(width: int) -> ArithmeticRelationTile:
  """Return a solver-free full-width binary squaring tile."""

  if width < 2:
    raise ValueError("global fused square currently needs width >= 2")
  inputs = tuple(f"x{bit}" for bit in range(width))
  outputs = tuple(f"y{bit}" for bit in range(2 * width))
  low = compile_weighted_equalities(
    "square-low-bits",
    ("x0",),
    ("y0", "y1"),
    (
      ({"x0": 1, "y0": -1}, 0, "x0 = y0"),
      ({"y1": 1}, 0, "y1 = 0"),
    ),
  )
  affine = {
    inputs[bit]: 1 << (2 * bit - 2) for bit in range(1, width)
  }
  affine.update({
    outputs[bit]: -(1 << (bit - 2))
    for bit in range(2, 2 * width)
  })
  products = tuple(
    (inputs[first], inputs[second], 1 << (first + second - 1))
    for first in range(width)
    for second in range(first + 1, width)
  )
  residual = weighted_product_balance_tile(
    affine,
    products,
    name="square-divided-residual",
    output_names=outputs[2:],
  )

  def predicate(values: Mapping[str, int]) -> bool:
    value = sum(
      (1 << bit) * values[name] for bit, name in enumerate(inputs)
    )
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return value * value == output

  return combine_arithmetic_tiles(
    f"global-square-{width}",
    inputs,
    outputs,
    (low, residual),
    predicate,
    equations=("x0 = y0", "y1 = 0", "(x^2-y0)/4 = y>>2"),
    message=(
      "solver-free divided square balance with one unwitnessed cross product; "
      f"auxiliaries={width * (width - 1) // 2 - 1}"
    ),
  )


def _multiplication_carry_widths(
  first_bits: int,
  second_bits: int,
) -> dict[int, int]:
  """Return the sufficient carry width at every column boundary."""

  carry = 0
  widths: dict[int, int] = {}
  for column in range(first_bits + second_bits):
    products = sum(
      1
      for first in range(first_bits)
      for second in range(second_bits)
      if first + second == column
    )
    carry = (carry + products) >> 1
    widths[column + 1] = carry.bit_length()
  return widths


def _square_carry_widths(width: int) -> dict[int, int]:
  """Return carry widths for the usual diagonal/cross-product square."""

  carry = 0
  widths: dict[int, int] = {}
  for column in range(2 * width):
    diagonal = int(column % 2 == 0 and column // 2 < width)
    cross_products = sum(
      1
      for first in range(width)
      for second in range(first + 1, width)
      if first + second + 1 == column
    )
    carry = (carry + diagonal + cross_products) >> 1
    widths[column + 1] = carry.bit_length()
  return widths


def _validate_window_boundaries(
  boundaries: Sequence[int],
  *,
  first_column: int,
  last_product_column: int,
) -> tuple[int, ...]:
  normalized = tuple(map(int, boundaries))
  if normalized != tuple(sorted(set(normalized))):
    raise ValueError("window boundaries must be strictly increasing")
  if any(
    boundary <= first_column or boundary > last_product_column
    for boundary in normalized
  ):
    raise ValueError(
      "each boundary must start a nonempty product window"
    )
  return normalized


def windowed_unsigned_multiplication_tile(
  first_bits: int,
  second_bits: int,
  boundaries: Sequence[int] | None = None,
  *,
  use_mined_low_macro: bool = False,
) -> ArithmeticRelationTile:
  """Map multiplication into exact weighted column-window circuit tiles.

  ``boundaries`` are product-column indices at which a new window begins.
  Every window absorbs one unit-weight partial product.  Boundary carry bits
  are shared circuit wires, not duplicated per relation.  A boundary with
  ``w`` carry bits therefore costs ``w`` wires while the new window saves one
  product witness.
  """

  if first_bits < 2 or second_bits < 2:
    raise ValueError("windowed multiplier currently needs both widths >= 2")
  output_width = first_bits + second_bits
  if boundaries is None:
    boundaries = (2,)
  boundaries = _validate_window_boundaries(
    boundaries,
    first_column=1,
    last_product_column=output_width - 2,
  )
  first = tuple(f"a{bit}" for bit in range(first_bits))
  second = tuple(f"b{bit}" for bit in range(second_bits))
  outputs = tuple(f"y{bit}" for bit in range(output_width))
  carry_widths = _multiplication_carry_widths(first_bits, second_bits)
  carry_names = {
    boundary: tuple(
      f"carry{boundary}_{bit}"
      for bit in range(carry_widths[boundary])
    )
    for boundary in boundaries
  }
  use_low_macro = bool(
    use_mined_low_macro and boundaries and boundaries[0] == 2
  )
  if use_low_macro:
    # Imported lazily because the window-relation module also exposes this
    # module's common ArithmeticRelationTile type.
    from .multiplication_window_qubo import (
      low_two_column_multiplication_tile,
    )
    tiles = [low_two_column_multiplication_tile()]
    starts = boundaries
    stops = boundaries[1:] + (output_width,)
  else:
    low = unit_product_balance_tile(
      {"y0": -1},
      ("a0", "b0"),
      name="multiplication-low-product",
      output_names=("y0",),
    )
    tiles = [low]
    starts = (1,) + boundaries
    stops = boundaries + (output_width,)
  for start, stop in zip(starts, stops):
    affine = {
      outputs[column]: -(1 << (column - start))
      for column in range(start, stop)
    }
    if start in carry_names:
      affine.update({
        name: 1 << bit
        for bit, name in enumerate(carry_names[start])
      })
    if stop in carry_names:
      affine.update({
        name: -(1 << (stop - start + bit))
        for bit, name in enumerate(carry_names[stop])
      })
    products = tuple(
      (
        first[first_bit],
        second[second_bit],
        1 << (first_bit + second_bit - start),
      )
      for first_bit in range(first_bits)
      for second_bit in range(second_bits)
      if start <= first_bit + second_bit < stop
    )
    window_outputs = (
      outputs[start:stop]
      + carry_names.get(stop, ())
    )
    tiles.append(weighted_product_balance_tile(
      affine,
      products,
      name=f"multiplication-window-{start}-{stop}",
      output_names=window_outputs,
      auxiliary_prefix=f"__mul_w{start}_{stop}_p",
    ))

  def predicate(values: Mapping[str, int]) -> bool:
    left = sum((1 << bit) * values[name] for bit, name in enumerate(first))
    right = sum((1 << bit) * values[name] for bit, name in enumerate(second))
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return left * right == output

  internals = tuple(
    name for boundary in boundaries for name in carry_names[boundary]
  )
  local_products = sum(tile.local_auxiliaries for tile in tiles)
  return combine_arithmetic_tiles(
    f"windowed-multiplication-{first_bits}x{second_bits}",
    first + second,
    outputs,
    tiles,
    predicate,
    internal_names=internals,
    message=(
      "weighted arithmetic circuit windows; "
      f"carry wires={len(internals)}; product witnesses={local_products}; "
      f"auxiliaries={len(internals) + local_products}"
    ),
  )


def windowed_unsigned_square_tile(
  width: int,
  boundaries: Sequence[int] | None = None,
) -> ArithmeticRelationTile:
  """Map binary squaring into exact weighted column-window circuit tiles."""

  if width < 2:
    raise ValueError("windowed square currently needs width >= 2")
  output_width = 2 * width
  if boundaries is None:
    # These three cuts each expose a new unit-weight cross product while
    # requiring only one carry wire.  Thus they reduce coefficient span
    # without increasing the C(width, 2)-1 auxiliary count.
    boundaries = tuple(sorted({
      boundary
      for boundary in (3, 4, output_width - 2)
      if 2 < boundary <= output_width - 2
    }))
  boundaries = _validate_window_boundaries(
    boundaries,
    first_column=2,
    last_product_column=output_width - 2,
  )
  inputs = tuple(f"x{bit}" for bit in range(width))
  outputs = tuple(f"y{bit}" for bit in range(output_width))
  carry_widths = _square_carry_widths(width)
  carry_names = {
    boundary: tuple(
      f"carry{boundary}_{bit}"
      for bit in range(carry_widths[boundary])
    )
    for boundary in boundaries
  }
  low = compile_weighted_equalities(
    "square-low-bits",
    ("x0",),
    ("y0", "y1"),
    (
      ({"x0": 1, "y0": -1}, 0, "x0 = y0"),
      ({"y1": 1}, 0, "y1 = 0"),
    ),
  )
  tiles = [low]
  starts = (2,) + boundaries
  stops = boundaries + (output_width,)
  for start, stop in zip(starts, stops):
    affine = {
      outputs[column]: -(1 << (column - start))
      for column in range(start, stop)
    }
    affine.update({
      inputs[bit]: 1 << (2 * bit - start)
      for bit in range(width)
      if start <= 2 * bit < stop
    })
    if start in carry_names:
      affine.update({
        name: 1 << bit
        for bit, name in enumerate(carry_names[start])
      })
    if stop in carry_names:
      affine.update({
        name: -(1 << (stop - start + bit))
        for bit, name in enumerate(carry_names[stop])
      })
    products = tuple(
      (
        inputs[first],
        inputs[second],
        1 << (first + second + 1 - start),
      )
      for first in range(width)
      for second in range(first + 1, width)
      if start <= first + second + 1 < stop
    )
    window_outputs = (
      outputs[start:stop]
      + carry_names.get(stop, ())
    )
    tiles.append(weighted_product_balance_tile(
      affine,
      products,
      name=f"square-window-{start}-{stop}",
      output_names=window_outputs,
      auxiliary_prefix=f"__square_w{start}_{stop}_p",
    ))

  def predicate(values: Mapping[str, int]) -> bool:
    value = sum(
      (1 << bit) * values[name] for bit, name in enumerate(inputs)
    )
    output = sum(
      (1 << bit) * values[name] for bit, name in enumerate(outputs)
    )
    return value * value == output

  internals = tuple(
    name for boundary in boundaries for name in carry_names[boundary]
  )
  cross_products = width * (width - 1) // 2
  local_products = cross_products - len(starts)
  return combine_arithmetic_tiles(
    f"windowed-square-{width}",
    inputs,
    outputs,
    tiles,
    predicate,
    internal_names=internals,
    message=(
      "weighted arithmetic square windows; "
      f"carry wires={len(internals)}; product witnesses={local_products}; "
      f"auxiliaries={len(internals) + local_products}"
    ),
  )
