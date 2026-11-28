"""Enumerate affine-boundary state chambers through a low-dimensional zonotope."""

from __future__ import annotations

from fractions import Fraction
import itertools
from math import comb
from typing import Iterable

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull


def central_arrangement_region_bound(point_count: int, dimension: int) -> int:
  """Maximum number of regions cut by central hyperplanes in general position."""

  if point_count <= 0:
    return 1
  return 2 * sum(
    comb(point_count - 1, degree)
    for degree in range(min(dimension - 1, point_count - 1) + 1)
  )


def _strictly_realizable(points: np.ndarray, mask: int) -> bool:
  signs = np.asarray(tuple(
    1.0 if (mask >> index) & 1 else -1.0
    for index in range(points.shape[0])
  ))
  result = linprog(
    np.zeros(points.shape[1]),
    A_ub=-(signs[:, None] * points),
    b_ub=-np.ones(points.shape[0]),
    bounds=[(None, None)] * points.shape[1],
    method="highs",
  )
  if not result.success:
    return False
  rational = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in result.x
  )
  integer_points = points.astype(np.int64)
  return all(
    (1 if (mask >> row) & 1 else -1)
    * sum(Fraction(int(value)) * coefficient
          for value, coefficient in zip(integer_points[row], rational)) > 0
    for row in range(points.shape[0])
  )


def _rref(raw_rows: Iterable[Iterable[int | Fraction]]):
  rows = [list(map(Fraction, row)) for row in raw_rows]
  if not rows:
    return ()
  width = len(rows[0])
  pivot_row = 0
  for column in range(width):
    pivot = next(
      (row for row in range(pivot_row, len(rows)) if rows[row][column]),
      None,
    )
    if pivot is None:
      continue
    rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
    scale = rows[pivot_row][column]
    rows[pivot_row] = [value / scale for value in rows[pivot_row]]
    for row in range(len(rows)):
      if row == pivot_row or not rows[row][column]:
        continue
      scale = rows[row][column]
      rows[row] = [
        left - scale * right
        for left, right in zip(rows[row], rows[pivot_row])
      ]
    pivot_row += 1
    if pivot_row == len(rows):
      break
  return tuple(tuple(row) for row in rows[:pivot_row])


def exact_central_arrangement_region_count(
    raw_points: Iterable[Iterable[int]],
) -> int:
  """Compute the exact Zaslavsky region count from the rational flat lattice."""

  points = tuple(tuple(map(int, point)) for point in raw_points)
  if not points:
    return 1
  dimension = len(points[0])
  spans = {()}
  for size in range(1, min(dimension, len(points)) + 1):
    for subset in itertools.combinations(points, size):
      spans.add(_rref(subset))

  flats = {}
  for basis in spans:
    pivots = tuple(
      next(index for index, value in enumerate(row) if value)
      for row in basis
    )
    closure = 0
    for index, raw_point in enumerate(points):
      remainder = list(map(Fraction, raw_point))
      for pivot, row in zip(pivots, basis):
        scale = remainder[pivot]
        if scale:
          remainder = [
            left - scale * right for left, right in zip(remainder, row)
          ]
      if not any(remainder):
        closure |= 1 << index
    flats[closure] = len(basis)

  mobius = {}
  for closure, rank in sorted(flats.items(), key=lambda item: (item[1], item[0])):
    if rank == 0:
      mobius[closure] = 1
      continue
    mobius[closure] = -sum(
      value for lower, value in mobius.items()
      if lower != closure and lower & ~closure == 0
    )
  return sum(abs(value) for value in mobius.values())


def enumerate_central_chambers(
    raw_points: Iterable[Iterable[int]], *, verify: bool = True,
) -> tuple[int, ...]:
  """Return every strict sign pattern induced by a homogeneous boundary.

  The Minkowski sum of segments ``[-v_i,v_i]`` is a zonotope.  Its vertices
  are dual to the chambers of the central arrangement ``b*v_i=0``.  Working
  in the fixed four-dimensional boundary space replaces an exponential scan
  of arbitrary row labels by the arrangement's polynomial-size chamber set.
  """

  points = np.asarray(tuple(tuple(map(int, row)) for row in raw_points), dtype=float)
  if points.ndim != 2 or not len(points):
    raise ValueError("at least one boundary point is required")
  dimension = points.shape[1]
  # Map each exact integer zonotope point to every sign representation that
  # reaches it.  Dependencies can produce duplicate sums; the final strict
  # LP filter removes representations that exist only on a lower-dimensional
  # normal-cone face.
  vertices: dict[tuple[int, ...], set[int]] = {(0,) * dimension: {0}}
  for index, raw_point in enumerate(points.astype(np.int64)):
    expanded: dict[tuple[int, ...], set[int]] = {}
    for coordinate, masks in vertices.items():
      vector = np.asarray(coordinate, dtype=np.int64)
      for positive in (False, True):
        new_coordinate = tuple(map(int, vector + (raw_point if positive else -raw_point)))
        target = expanded.setdefault(new_coordinate, set())
        target.update(
          mask | ((1 << index) if positive else 0) for mask in masks
        )
    coordinates = tuple(expanded)
    matrix = np.asarray(coordinates, dtype=float)
    affine_rank = np.linalg.matrix_rank(matrix - matrix[0]) if len(matrix) > 1 else 0
    if affine_rank == dimension and len(matrix) > dimension + 1:
      hull = ConvexHull(matrix, qhull_options="Qx")
      keep = set(map(int, hull.vertices))
      vertices = {
        coordinate: expanded[coordinate]
        for position, coordinate in enumerate(coordinates)
        if position in keep
      }
    else:
      vertices = expanded
  masks = sorted({mask for alternatives in vertices.values() for mask in alternatives})
  if verify:
    masks = [mask for mask in masks if _strictly_realizable(points, mask)]
    exact_count = exact_central_arrangement_region_count(
      points.astype(np.int64)
    )
    if len(masks) != exact_count:
      raise AssertionError(
        f"zonotope produced {len(masks)} chambers, exact flat lattice "
        f"requires {exact_count}"
      )
  return tuple(masks)


def modular_inverse_boundary_points(modulus: int) -> tuple[tuple[int, ...], ...]:
  """Return ``(1,x,y,q)`` for every target-one residue pair."""

  return tuple(
    (1, left, pow(left, -1, modulus),
     (left * pow(left, -1, modulus) - 1) // modulus)
    for left in range(1, modulus)
  )
