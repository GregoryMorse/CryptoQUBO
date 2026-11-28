#!/usr/bin/env python3
"""Solver-free arithmetic-height reduction in a leaf's integer zero lattice."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
import sympy as sp
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_alternating_full_modular_qubo import (
  certificate_initial_codebook,
  flat_to_modular_coefficients,
  load_initial_certificate,
  truth_table,
)


def parse_scales(value: str):
  return tuple(float(part) for part in value.split(",") if part)


def integer_kernel_basis(equalities: np.ndarray) -> sp.Matrix:
  """Return a row basis for the full integer kernel using Smith form."""
  matrix = sp.Matrix(equalities.astype(int).tolist())
  domain = DomainMatrix.from_Matrix(matrix).convert_to(ZZ)
  smith, _left, right = smith_normal_decomp(domain)
  diagonal = smith.to_Matrix()
  rank = sum(
    diagonal[index, index] != 0
    for index in range(min(diagonal.rows, diagonal.cols))
  )
  transform = right.to_Matrix()
  kernel = transform[:, rank:].T
  if kernel.rows and matrix * kernel.T != sp.zeros(matrix.rows, kernel.rows):
    raise AssertionError("Smith kernel does not annihilate equalities")
  return kernel


def verify_embedding_integer_kernel(equalities, reduced, transform, scale):
  """Prove saturation from an exact unimodular extended-lattice basis.

  The initial rows are [I | scale*A.T]. A unimodular row transformation
  spans the entire same lattice. If exactly n-rank(A) reduced rows have a
  zero tail, the remaining tails are independent. Thus every integral
  relation uses only the zero-tail rows: they form the FULL integer kernel.
  Rational rank and annihilation alone would not prove saturation.
  """
  raw = np.asarray(equalities)
  if raw.ndim != 2 or any(int(value) != value for value in raw.flat):
    raise ValueError('exact integer zero equations required')
  a = sp.Matrix(raw.astype(np.int64).tolist())
  b,u = sp.Matrix(reduced),sp.Matrix(transform)
  n = a.cols
  if (not isinstance(scale,int) or scale <= 0 or u.shape != (n,n)
      or b.shape != (n,n+a.rows) or any(value.q != 1 for value in (*b,*u))):
    raise ValueError('invalid exact embedding dimensions or coefficients')
  if b[:,:n] != u or b[:,n:] != scale*u*a.T:
    raise ValueError('reduced rows do not match their claimed integer transformation')
  determinant = int(u.det(method='domain-ge'))
  if abs(determinant) != 1:
    raise ValueError('a nonsaturated transformation is not unimodular')
  rank = DomainMatrix.from_Matrix(a).convert_to(sp.QQ).rank()
  zero_rows = [i for i in range(n) if not any(b[i,n:])]
  if len(zero_rows) != n-rank:
    return None,dict(rank=rank,zero_rows=len(zero_rows),required_zero_rows=n-rank)
  kernel = u[zero_rows,:]
  if a*kernel.T != sp.zeros(a.rows,len(zero_rows)):
    raise AssertionError('embedding kernel failed exact annihilation')
  return kernel,dict(rank=rank,zero_rows=len(zero_rows),required_zero_rows=n-rank,
      transformation_determinant=determinant,exact_transformation_verified=True,
      full_integer_kernel_proved=True)


def embedding_integer_kernel_basis(equalities, powers=(32,128,256)):
  """Avoid Smith-transform coefficient swell using a checked LLL embedding.

  Large tails encourage zero relations, but no size heuristic is trusted:
  the exact transformation, determinant and zero-row count decide whether
  a particular finite embedding produced a complete integer kernel.
  Run under the bounded campaign runner's external wall/RAM safeguards.
  """
  from fpylll import IntegerMatrix,LLL
  raw = np.asarray(equalities)
  if raw.ndim != 2 or any(int(value) != value for value in raw.flat):
    raise ValueError('exact integer zero equations required')
  a = raw.astype(np.int64)
  if a.ndim != 2 or a.shape[1] > 211 or a.shape[0] > 128 or np.max(np.abs(a),initial=0) > 2:
    raise ValueError('bounded small-entry zero-equation embedding required')
  attempts=[]
  for power in powers:
    if not 1 <= power <= 512:
      raise ValueError('embedding scale exceeds its explicit finite bound')
    scale = 1 << power
    n,m = a.shape[1],a.shape[0]
    rows = IntegerMatrix(n,n+m)
    transform = IntegerMatrix.identity(n)
    for i in range(n):
      rows[i,i] = 1
      for j in range(m):
        rows[i,n+j] = scale*int(a[j,i])
    LLL.reduction(rows,transform,delta=.75,method='proved')
    reduced = sp.Matrix([[int(rows[i,j]) for j in range(n+m)] for i in range(n)])
    unimodular = sp.Matrix([[int(transform[i,j]) for j in range(n)] for i in range(n)])
    kernel,proof = verify_embedding_integer_kernel(a,reduced,unimodular,scale)
    attempts.append(dict(power=power,**proof))
    if kernel is not None:
      return kernel,dict(method='verified unimodular LLL integer-kernel embedding',attempts=attempts)
  raise ValueError('finite LLL embeddings did not produce a certified complete kernel')


def integral_sublattice_index(full_basis,sub_basis):
  """Exact lattice index, after independently proving integral containment.

  Equal rational spans and an integer-square covolume ratio alone do NOT
  prove containment when the supplied full basis is itself nonsaturated.
  Column Hermite normal forms check that adjoining the sublattice rows does
  not enlarge the full lattice before the covolume ratio is interpreted.
  """
  from sympy.matrices.normalforms import hermite_normal_form
  full,sub = sp.Matrix(full_basis),sp.Matrix(sub_basis)
  if full.shape != sub.shape or any(v.q != 1 for v in (*full,*sub)):
    raise ValueError('matching integral row-basis dimensions required')
  dimension=full.rows
  if DomainMatrix.from_Matrix(full.col_join(sub)).convert_to(sp.QQ).rank() != dimension:
    raise ValueError('lattice bases do not span the same rational space')
  if hermite_normal_form(full.T) != hermite_normal_form(full.T.row_join(sub.T)):
    raise ValueError('claimed sublattice is not integrally contained in the full lattice')
  volume_full=int((full*full.T).det(method='domain-ge'))
  volume_sub=int((sub*sub.T).det(method='domain-ge'))
  if volume_full <= 0 or volume_sub <= 0 or volume_sub % volume_full:
    raise ValueError('invalid integral sublattice covolume ratio')
  ratio=volume_sub//volume_full
  index=math.isqrt(ratio)
  if index*index != ratio:
    raise ValueError('covolume ratio is not an integer square')
  return index


def primitive_rational_kernel_basis(equalities: np.ndarray) -> sp.Matrix:
  """Return a usually smaller integral sublattice from rational nullspace."""
  matrix = sp.Matrix(equalities.astype(int).tolist())
  rows = []
  for vector in matrix.nullspace():
    denominator = math.lcm(*(int(value.q) for value in vector))
    integers = [int(value * denominator) for value in vector]
    divisor = math.gcd(*(abs(value) for value in integers))
    rows.append([value // divisor for value in integers])
  basis = sp.Matrix(rows)
  if basis.rows and matrix * basis.T != sp.zeros(matrix.rows, basis.rows):
    raise AssertionError("rational kernel basis does not annihilate equalities")
  return basis


def exact_lll_rows(basis: sp.Matrix, delta=sp.Rational(3, 4)) -> sp.Matrix:
  """LLL-reduce integer rows without SymPy's accidental float conversion.

  SymPy's dense-domain LLL currently rounds a rational ``x`` with
  ``math.floor(x + 1/2)``.  ``math.floor`` first converts PythonMPQ to a
  float, which overflows on the large Smith-kernel Gram--Schmidt fractions
  arising at p=59.  The LLL arithmetic itself is exact; only this rounding
  helper is inexact.  Patch that module-local helper for the duration of the
  call so floor(a/b) is computed with integer division.
  """
  if not basis.rows:
    return basis
  import sympy.polys.matrices.lll as lll_module

  original_floor = lll_module.mfloor

  def rational_floor(value):
    numerator = getattr(value, "numerator", None)
    denominator = getattr(value, "denominator", None)
    if numerator is not None and denominator is not None:
      return int(numerator) // int(denominator)
    return original_floor(value)

  lll_module.mfloor = rational_floor
  try:
    return basis.lll(delta=delta)
  finally:
    lll_module.mfloor = original_floor


def reduce_integer_rows(basis: sp.Matrix, method="proved"):
  """Prefer fplll's proved reducer; retain a dependency-free exact fallback."""
  if not basis.rows:
    return basis, "empty"
  try:
    from fpylll import IntegerMatrix, LLL
  except ImportError:
    return exact_lll_rows(basis), "sympy-exact-floor"
  matrix = IntegerMatrix(basis.rows, basis.cols)
  for row in range(basis.rows):
    for column in range(basis.cols):
      matrix[row, column] = int(basis[row, column])
  LLL.reduction(matrix, delta=0.75, method=method)
  return sp.Matrix([
    [int(matrix[row, column]) for column in range(basis.cols)]
    for row in range(basis.rows)
  ]), f"fpylll-{method}"


def babai_qr_rows(basis: sp.Matrix):
  """Precompute the floating QR geometry shared by every target scale."""
  floating = np.asarray(basis.tolist(), dtype=np.float64)
  return np.linalg.qr(floating.T, mode="reduced")


def babai_nearest_rows(
  basis: sp.Matrix, target: np.ndarray, decomposition=None,
):
  """Nearest-plane approximation for a lattice given by row basis vectors."""
  orthogonal, triangular = decomposition or babai_qr_rows(basis)
  projected = orthogonal.T @ np.asarray(target, dtype=np.float64)
  coordinates = np.zeros(basis.rows, dtype=np.int64)
  for index in range(basis.rows - 1, -1, -1):
    residual = projected[index] - float(
      triangular[index, index + 1:] @ coordinates[index + 1:]
    )
    diagonal = float(triangular[index, index])
    if abs(diagonal) < 1e-12:
      raise ValueError("lattice basis became numerically singular")
    coordinates[index] = int(round(residual / diagonal))
  candidate = (sp.Matrix(1, basis.rows, list(map(int, coordinates))) * basis)
  return tuple(map(int, candidate.tolist()[0])), tuple(map(int, coordinates))


def primitive(values):
  divisor = math.gcd(*(abs(int(value)) for value in values))
  return tuple(int(value) // divisor for value in values) if divisor > 1 else tuple(values)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument(
    "--scales", type=parse_scales,
    default=(1, 2, 4, 8, 16, 32, 64, 128, 256),
  )
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument(
    "--lll-method", choices=("proved", "heuristic", "fast", "wrapper"),
    default="proved",
  )
  parser.add_argument(
    "--reduced-basis-cache", type=Path,
    help="load/store the verified reduced row basis for inexpensive scale scans",
  )
  args = parser.parse_args()

  raw = json.loads(args.certificate.read_text(encoding="utf-8"))
  try:
    source = load_initial_certificate(args.certificate)
  except ValueError:
    # A cyclic projector can reach the complete real feasible region while
    # its generic active-face rationalizer fails.  That is a valid input to
    # this integer-lattice exactifier, not a failed construction.
    if not (
      str(raw.get("method", "")).startswith("solver-free-")
      and raw.get("continuous_coefficients")
      and float(raw.get("history", [{}])[-1].get(
        "worst_violation", float("inf")
      )) <= 1e-7
    ):
      raise
    source = raw
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]), int(source.get("target", 1)),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
    # Target-one composite leaves only need to expose the unit interface.
    # The exact verifier below checks every compatible semantic fiber.
    _coverage_proved=True,
  )
  bits, features, margins, _semantics, groups = truth_table(problem)
  selected = source.get("selected_rows")
  if selected:
    selected = tuple(map(int, selected))
  elif str(source.get("method", "")).startswith("solver-free-"):
    selected = certificate_initial_codebook(
      problem, bits, groups,
      load_initial_certificate(Path(source["source"])),
    )
  else:
    exact = np.asarray(source["coefficients"], dtype=np.float64)
    energies = features @ exact
    selected = tuple(int(group[np.argmin(energies[group])]) for group in groups)

  equalities = features[np.asarray(selected, dtype=np.int64)]
  point = np.asarray(
    source.get("continuous_coefficients") or source["coefficients"],
    dtype=np.float64,
  )
  started = time.monotonic()
  if args.reduced_basis_cache and args.reduced_basis_cache.exists():
    cache = json.loads(args.reduced_basis_cache.read_text(encoding="utf-8"))
    reduced = sp.Matrix(cache["reduced_basis"])
    if equalities.shape[1] != reduced.cols:
      raise ValueError("cached reduced basis has the wrong ambient dimension")
    if sp.Matrix(equalities.astype(int).tolist()) * reduced.T != sp.zeros(
      equalities.shape[0], reduced.rows
    ):
      raise ValueError("cached reduced basis does not annihilate equalities")
    kernel = reduced
    kernel_method = cache["kernel_method"]
    reduction_backend = cache["reduction_backend"] + "+cache"
  else:
    kernel = integer_kernel_basis(equalities)
    kernel_method = "smith-full-integer-kernel"
    try:
      reduced, reduction_backend = reduce_integer_rows(kernel, args.lll_method)
    except (OverflowError, AssertionError, ValueError):
      kernel = primitive_rational_kernel_basis(equalities)
      kernel_method = "primitive-rational-kernel-sublattice"
      reduced, reduction_backend = reduce_integer_rows(kernel, args.lll_method)
    if args.reduced_basis_cache:
      args.reduced_basis_cache.parent.mkdir(parents=True, exist_ok=True)
      args.reduced_basis_cache.write_text(json.dumps({
        "kernel_method": kernel_method,
        "reduction_backend": reduction_backend,
        "reduced_basis": [list(map(int, row)) for row in reduced.tolist()],
      }) + "\n", encoding="utf-8")
  attempts = []
  best = None
  witnesses = ()
  valid = margins == 0
  babai_decomposition = babai_qr_rows(reduced)
  for scale in args.scales:
    candidate, coordinates = babai_nearest_rows(
      reduced, scale * point, babai_decomposition,
    )
    candidate = primitive(candidate)
    maximum = max(map(abs, candidate), default=0)
    # Floating screening is safe only for rejecting obviously bad candidates;
    # every accepted candidate is checked by the exact repository verifier.
    energies = features @ np.asarray(candidate, dtype=np.float64)
    plausible = (
      float(np.min(energies[valid])) >= -1e-6
      and float(np.min(energies[~valid])) >= 1 - 1e-6
      and all(abs(float(energies[row])) <= 1e-6 for row in selected)
    )
    record = {
      "scale": scale, "max_abs_coefficient": maximum,
      "nnz": sum(value != 0 for value in candidate),
      "plausible": bool(plausible),
      "coordinate_max": max(map(abs, coordinates), default=0),
    }
    if plausible and (best is None or maximum < best[0]):
      modular = flat_to_modular_coefficients(candidate, problem.n, 0)
      verified, message, trial_witnesses = (
        verify_existential_modular_multiplication_qubo(problem, modular, 0)
      )
      record.update(verified=verified, message=message)
      if verified and (best is None or maximum < best[0]):
        best = maximum, modular
        witnesses = trial_witnesses
    elif plausible:
      record.update(verified=None, message="skipped: dominated max coefficient")
    attempts.append(record)

  payload = {
    "method": "solver-free-smith-lll-babai-integer-kernel",
    "status": "sat" if best is not None else "unknown",
    "modulus": problem.modulus, "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis), "auxiliary_bits": 0,
    "source": str(args.certificate), "selected_rows": list(selected),
    "kernel_method": kernel_method,
    "reduction_backend": reduction_backend,
    "kernel_rank": kernel.rows, "reduced_kernel_rank": reduced.rows,
    "attempts": attempts,
    "coefficients": list(best[1]) if best is not None else [],
    "max_abs_coefficient": best[0] if best is not None else None,
    "zero_witnesses": witnesses,
    "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": payload["status"], "maxQ": payload["max_abs_coefficient"],
    "kernel_rank": payload["kernel_rank"],
    "attempts": attempts, "seconds": payload["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
