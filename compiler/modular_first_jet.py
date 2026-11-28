"""Expand a compact displacement-jet description into a full QUBO vector."""

from __future__ import annotations

from fractions import Fraction


def modular_jet_pair_dimension(
  width: int,
  channels: int,
  quotient_width: int | None = None,
) -> int:
  """Count independent quadratic-A parameters in a channel chart."""

  width = int(width)
  channels = int(channels)
  quotient_width = width if quotient_width is None else int(quotient_width)
  if width < 1 or quotient_width < 1 or channels < 1:
    raise ValueError("widths and channel count must be positive")
  sizes = (width, width, quotient_width)
  starts = (0, width, 2 * width)
  dimension = 0
  for first_group in range(3):
    for second_group in range(first_group, 3):
      by_column: dict[int, set[int]] = {}
      for first_offset in range(sizes[first_group]):
        for second_offset in range(sizes[second_group]):
          first = starts[first_group] + first_offset
          second = starts[second_group] + second_offset
          if first >= second:
            continue
          column = first_offset + second_offset
          displacement = second_offset - first_offset
          by_column.setdefault(column, set()).add(displacement)
      dimension += sum(
        min(channels, len(displacements))
        for displacements in by_column.values()
      )
  return dimension


def modular_jet_scalar_dimension(
  width: int,
  channels: int,
  quotient_width: int | None = None,
  *,
  boundary_template: str = "bit-affine",
) -> int:
  """Count scalar coefficients in the compact chart representation."""

  width = int(width)
  quotient_width = width if quotient_width is None else int(quotient_width)
  visible = 2 * width + quotient_width
  if boundary_template == "bit-affine":
    boundary = visible + 1
  elif boundary_template == "arithmetic":
    boundary = 4
  else:
    raise ValueError("unknown boundary template")
  return (
    1 + visible
    + modular_jet_pair_dimension(width, channels, quotient_width)
    + boundary
  )


def _fraction(value) -> Fraction:
  if isinstance(value, int):
    return Fraction(value)
  return Fraction(str(value))


def expand_modular_first_jet(payload: dict) -> tuple[int, ...]:
  """Expand exact column/displacement parameters in canonical QUBO order."""

  width = int(payload["residue_bits"])
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  quotient_width = len(quotient_weights)
  group_sizes = (width, width, quotient_width)
  starts = (0, width, 2 * width)
  variable_count = 2 * width + quotient_width + 1
  state = variable_count - 1
  coefficient_count = 1 + variable_count + variable_count * (variable_count - 1) // 2
  coefficients = [0] * coefficient_count
  coefficients[0] = int(payload["base_bias"])
  base_linear = tuple(map(int, payload["base_linear"]))
  if len(base_linear) != state:
    raise ValueError("base-linear dimension does not match the leaf")
  coefficients[1:1 + state] = base_linear
  boundary = payload["boundary"]
  coefficients[1 + state] = int(boundary["bias"])

  def pair_index(first: int, second: int) -> int:
    if not 0 <= first < second < variable_count:
      raise ValueError("invalid QUBO pair")
    return (
      1 + variable_count
      + first * (2 * variable_count - first - 1) // 2
      + second - first - 1
    )

  labels = ("x", "y", "q")
  classes = {
    (str(item["families"]), int(item["column"])): tuple(
      _fraction(value) for value in item["polynomial"]
    )
    for item in payload["classes"]
  }
  for first_group in range(3):
    for second_group in range(first_group, 3):
      family = labels[first_group] + labels[second_group]
      for first_offset in range(group_sizes[first_group]):
        for second_offset in range(group_sizes[second_group]):
          first = starts[first_group] + first_offset
          second = starts[second_group] + second_offset
          if first >= second:
            continue
          column = first_offset + second_offset
          displacement = second_offset - first_offset
          polynomial = classes[family, column]
          value = sum(
            coefficient * displacement ** degree
            for degree, coefficient in enumerate(polynomial)
          )
          if value.denominator != 1:
            raise ValueError("jet evaluates to a noninteger QUBO coefficient")
          coefficients[pair_index(first, second)] = value.numerator

  if boundary.get("template") == "bit-affine" or "linear" in boundary:
    state_linear = tuple(map(int, boundary["linear"]))
    if len(state_linear) != state:
      raise ValueError("bit-affine boundary dimension does not match the leaf")
  else:
    base_weights = (
      tuple(1 << bit for bit in range(width))
      + tuple(1 << bit for bit in range(width))
      + quotient_weights
    )
    families = (
      ("x",) * width + ("y",) * width + ("q",) * quotient_width
    )
    state_linear = tuple(
      int(boundary[family]) * weight
      for weight, family in zip(base_weights, families)
    )
  for variable, value in enumerate(state_linear):
    coefficients[pair_index(variable, state)] = value
  return tuple(coefficients)
