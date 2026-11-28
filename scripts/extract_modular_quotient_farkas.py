#!/usr/bin/env python3
"""Extract an exact higher signed obstruction for a quotient modular leaf."""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import reduce
import hashlib
import json
from math import gcd
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import _lifted_bits
from compiler.refinement_cegar_qubo import (
  _basic_exact_farkas_support,
  _exact_farkas_support,
)
from scripts.analyze_modular_farkas_state_constraint import (
  derive_state_constraint,
)


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  result = tuple((remainder >> bit) & 1
                 for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(result, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return result


def _encodings(value: int, weights: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
  return tuple(
    tuple((mask >> bit) & 1 for bit in range(len(weights)))
    for mask in range(1 << len(weights))
    if sum(
      weight for bit, weight in enumerate(weights) if (mask >> bit) & 1
    ) == value
  )


def _parse_basis(value: str) -> tuple[int, ...]:
  try:
    basis = tuple(int(item.strip()) for item in value.split(","))
  except ValueError as error:
    raise argparse.ArgumentTypeError("basis weights must be integers") from error
  if not basis or any(weight <= 0 for weight in basis):
    raise argparse.ArgumentTypeError("basis weights must be positive")
  return basis


def _feature_matrix(bits: np.ndarray) -> np.ndarray:
  columns = [np.ones(bits.shape[0], dtype=np.int8)]
  columns.extend(bits[:, index] for index in range(bits.shape[1]))
  columns.extend(
    bits[:, first] * bits[:, second]
    for first in range(bits.shape[1])
    for second in range(first + 1, bits.shape[1])
  )
  return np.column_stack(columns)


def _exact_weights(active) -> tuple[int, ...]:
  import sympy as sp

  matrix = sp.Matrix([
    [int(item[2][column]) for item in active]
    for column in range(len(active[0][2]))
  ])
  nullspace = matrix.nullspace()
  if len(nullspace) != 1:
    raise RuntimeError(
      f"expected a one-dimensional exact ray, found {len(nullspace)}"
    )
  values = [Fraction(value) for value in nullspace[0]]

  def signs_hold(candidate) -> bool:
    return all(
      value <= 0 if item[0] == "lower" else value >= 0
      for value, item in zip(candidate, active)
    )

  if not signs_hold(values):
    values = [-value for value in values]
  if not signs_hold(values):
    raise RuntimeError("exact null vector does not have Farkas signs")
  rhs = sum(value * int(item[4]) for value, item in zip(values, active))
  if rhs >= 0:
    values = [-value for value in values]
    rhs = -rhs
  if rhs >= 0 or not signs_hold(values):
    raise RuntimeError("exact null vector does not contradict the RHS")
  denominator = 1
  for value in values:
    denominator = denominator * value.denominator // gcd(
      denominator, value.denominator
    )
  integers = [value.numerator * (denominator // value.denominator)
              for value in values]
  divisor = reduce(gcd, (abs(value) for value in integers if value), 0)
  return tuple(value // divisor for value in integers)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--quotient-basis", type=_parse_basis)
  parser.add_argument(
    "--quotient-offset", type=int, default=0,
    help="represent quotient q by subset sum q+offset",
  )
  parser.add_argument(
    "--representation-index", type=int, default=0,
    help=(
      "mixed-radix index selecting one representation for every valid row "
      "when --quotient-basis is contextual"
    ),
  )
  parser.add_argument("--state-bits", type=int, default=0)
  parser.add_argument(
    "--state-source", type=Path,
    help="fixed state/color witnesses, optionally inside a records array",
  )
  parser.add_argument(
    "--ray-trials", type=int, default=0,
    help="random/reweighted exact-ray searches for a smaller support",
  )
  parser.add_argument(
    "--circuit-dir", type=Path,
    help="retain every distinct sampled circuit small enough to project",
  )
  parser.add_argument(
    "--maximum-state-side", type=int, default=12,
    help="maximum rows on either side of a retained state circuit",
  )
  parser.add_argument(
    "--require-upper-pair", type=int, nargs=2, metavar=("X", "Y"),
    help="sample only dual rays containing this valid semantic pair",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB
  from scipy import sparse

  modulus = int(args.modulus)
  target = int(args.target) % modulus
  width = (modulus - 1).bit_length()
  quotient_weights = (
    _bounded_weights(max(0, modulus - 2))
    if args.quotient_basis is None else tuple(args.quotient_basis)
  )
  quotient_offset = int(args.quotient_offset)
  if quotient_offset and args.quotient_basis is None:
    parser.error("--quotient-offset requires --quotient-basis")
  if quotient_offset < 0:
    parser.error("--quotient-offset must be nonnegative after sign normalization")
  missing = tuple(
    value for value in range(max(0, modulus - 2) + 1)
    if not _encodings(value + quotient_offset, quotient_weights)
  )
  if missing:
    parser.error("quotient basis misses values " + ",".join(map(str, missing)))
  quotient_count = len(quotient_weights)
  state_bits = int(args.state_bits)
  if state_bits < 0:
    parser.error("--state-bits must be nonnegative")
  if bool(state_bits) != bool(args.state_source):
    parser.error("positive --state-bits and --state-source must be used together")
  state_by_pair = {}
  if args.state_source is not None:
    state_payload = json.loads(args.state_source.read_text(encoding="utf-8"))
    if "records" in state_payload:
      state_payload = next(
        record for record in state_payload["records"]
        if int(record["modulus"]) == modulus
      )
    state_witnesses = state_payload.get(
      "state_witnesses", state_payload.get("color_witnesses")
    )
    if state_witnesses is None:
      raise ValueError("state source contains no witnesses")
    for item in state_witnesses:
      if isinstance(item, dict):
        pair = int(item["x"]), int(item["y"])
        state = int(item["state"])
      else:
        pair = int(item[0]), int(item[1])
        state = int(item[2])
      if not 0 <= state < (1 << state_bits):
        raise ValueError("state source exceeds requested bit width")
      state_by_pair[pair] = state
  auxiliary_count = quotient_count + state_bits
  input_count = 2 * width
  variable_count = input_count + auxiliary_count
  bits = _lifted_bits(variable_count)
  features = _feature_matrix(bits)
  coefficient_count = features.shape[1]

  semantic_bits = bits[::1 << auxiliary_count, :input_count]
  powers = np.asarray(tuple(1 << bit for bit in range(width)), dtype=np.int64)
  left = semantic_bits[:, :width] @ powers
  right = semantic_bits[:, width:] @ powers
  care = (left < modulus) & (right < modulus)
  predicate = care & (left * right % modulus == target)
  false_lifted = np.repeat(care & ~predicate, 1 << auxiliary_count)
  lower_rhs = false_lifted.astype(np.float64)

  witness_rows = []
  witness_representations = []
  representation_code = int(args.representation_index)
  if representation_code < 0:
    parser.error("--representation-index must be nonnegative")
  representation_assignment_count = 1
  for semantic_row in np.flatnonzero(predicate):
    quotient = (int(left[semantic_row]) * int(right[semantic_row]) - target) // modulus
    domain = (
      _encodings(quotient + quotient_offset, quotient_weights)
      if args.quotient_basis is not None
      else (_encode(quotient, quotient_weights),)
    )
    selection = representation_code % len(domain)
    representation_code //= len(domain)
    representation_assignment_count *= len(domain)
    encoded = domain[selection]
    pair = int(left[semantic_row]), int(right[semantic_row])
    if state_bits and pair not in state_by_pair:
      raise ValueError(f"state source misses valid pair {pair}")
    state = state_by_pair.get(pair, 0)
    state_word = tuple(
      (state >> (state_bits - 1 - bit)) & 1
      for bit in range(state_bits)
    )
    witness_representations.append({
      "semantic_row": int(semantic_row),
      "x": int(left[semantic_row]),
      "y": int(right[semantic_row]),
      "quotient": quotient,
      "representation": encoded,
      "choice": selection,
      "domain_size": len(domain),
      "state": state,
    })
    auxiliary_word = encoded + state_word
    auxiliary = sum(bit << (auxiliary_count - 1 - index)
                    for index, bit in enumerate(auxiliary_word))
    witness_rows.append((int(semantic_row) << auxiliary_count) | auxiliary)
  if representation_code:
    parser.error(
      "--representation-index exceeds the contextual assignment count"
    )
  witness_rows = np.asarray(witness_rows, dtype=np.int64)
  required_upper_row = None
  required_upper_index = None
  if args.require_upper_pair is not None:
    required_pair = tuple(map(int, args.require_upper_pair))
    matching = [
      index for index, row in enumerate(witness_rows)
      if (
        int(left[int(row) >> auxiliary_count]),
        int(right[int(row) >> auxiliary_count]),
      ) == required_pair
    ]
    if len(matching) != 1:
      raise ValueError(
        f"required upper pair {required_pair} is not a unique valid row"
      )
    required_upper_index = matching[0]
    required_upper_row = int(witness_rows[required_upper_index])

  def certificate_payload(active_rows, selected_support) -> dict:
    selected_upper, selected_lower = selected_support
    reduced_rows = tuple(
      item for item in active_rows
      if (item[0] == "upper" and item[1] in selected_upper)
      or (item[0] == "lower" and item[1] in selected_lower)
    )
    weights = _exact_weights(reduced_rows)
    moments = [0] * coefficient_count
    contradiction = 0
    decoded = []
    for weight, (kind, row, row_features, _dual, rhs) in zip(
        weights, reduced_rows
    ):
      for index, feature in enumerate(row_features):
        moments[index] += weight * feature
      contradiction += weight * rhs
      row_bits = tuple(map(int, bits[row]))
      semantic_row = row >> auxiliary_count
      x = int(left[semantic_row])
      y = int(right[semantic_row])
      q_bits = row_bits[input_count:input_count + quotient_count]
      row_state_bits = row_bits[input_count + quotient_count:]
      subset_sum = sum(
        bit * value for bit, value in zip(q_bits, quotient_weights)
      )
      decoded.append({
        "kind": kind,
        "lifted_row": row,
        "weight": weight,
        "rhs": rhs,
        "x": x,
        "y": y,
        "q": subset_sum - quotient_offset,
        "quotient_subset_sum": subset_sum,
        "q_bits": q_bits,
        "state": sum(
          bit << (state_bits - 1 - index)
          for index, bit in enumerate(row_state_bits)
        ),
        "state_bits": row_state_bits,
        "in_range": bool(care[semantic_row]),
        "valid_relation": bool(predicate[semantic_row]),
      })
    if any(moments) or contradiction >= 0:
      raise AssertionError("reconstructed Farkas certificate is not exact")
    return {
      "format": "cryptoqubo.modular-quotient-farkas.v1",
      "modulus": modulus,
      "target": target,
      "residue_bits": width,
      "quotient_weights": quotient_weights,
      "state_width": state_bits,
      "state_source": (
        None if args.state_source is None else args.state_source.as_posix()
      ),
      "quotient_offset": quotient_offset,
      "quotient_affine_offset": -quotient_offset,
      "representation_index": int(args.representation_index),
      "representation_assignment_count": representation_assignment_count,
      "witness_representations": witness_representations,
      "variable_count": variable_count,
      "coefficient_count": coefficient_count,
      "support_rows": len(decoded),
      "upper_rows": len(selected_upper),
      "lower_rows": len(selected_lower),
      "contradiction_rhs": contradiction,
      "zero_moments_verified": not any(moments),
      "rows": decoded,
    }

  collected_signatures = set()

  def retain_state_circuit(active_rows, selected_support) -> bool:
    if args.circuit_dir is None:
      return False
    selected_upper, selected_lower = selected_support
    if (
        required_upper_row is not None
        and required_upper_row not in selected_upper
    ):
      return False
    if (
        len(selected_upper) > int(args.maximum_state_side)
        or len(selected_lower) > int(args.maximum_state_side)
    ):
      return False
    try:
      certificate = certificate_payload(active_rows, selected_support)
      constraint = derive_state_constraint(certificate)
    except (RuntimeError, ValueError):
      return False
    signature = tuple(
      (row["kind"], int(row["lifted_row"]), int(row["weight"]))
      for row in certificate["rows"]
    )
    if signature in collected_signatures:
      return False
    collected_signatures.add(signature)
    digest = hashlib.sha256(repr(signature).encode("ascii")).hexdigest()[:16]
    args.circuit_dir.mkdir(parents=True, exist_ok=True)
    certificate_path = args.circuit_dir / f"circuit_{digest}.json"
    constraint_path = args.circuit_dir / f"constraint_{digest}.json"
    constraint["source"] = certificate_path.as_posix()
    certificate_path.write_text(
      json.dumps(certificate, indent=2) + "\n", encoding="utf-8"
    )
    constraint_path.write_text(
      json.dumps(constraint, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
      "event": "state_circuit",
      "digest": digest,
      "upper_rows": len(selected_upper),
      "lower_rows": len(selected_lower),
      "forbidden_colorings": constraint["forbidden_count"],
      "allowed_colorings": constraint["allowed_count"],
    }), flush=True)
    return True

  model = gp.Model("modular-quotient-exact-farkas")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(args.threads)
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  coefficients = model.addMVar(coefficient_count, lb=-GRB.INFINITY, name="q")
  lower = model.addMConstr(
    sparse.csr_matrix(features.astype(np.float64)),
    coefficients, GRB.GREATER_EQUAL, lower_rhs, name="lower",
  )
  upper = model.addMConstr(
    sparse.csr_matrix(features[witness_rows].astype(np.float64)),
    coefficients, GRB.LESS_EQUAL,
    np.zeros(len(witness_rows), dtype=np.float64), name="upper",
  )
  model.setObjective(0.0)
  model.optimize()
  if model.Status != GRB.INFEASIBLE:
    raise RuntimeError(f"expected infeasible exposure LP, status={model.Status}")

  dual_active = []
  for row, dual in enumerate(np.asarray(lower.FarkasDual).reshape(-1)):
    if abs(float(dual)) > 1e-9:
      dual_active.append((
        "lower", row, tuple(map(int, features[row])), float(dual),
        int(lower_rhs[row]),
      ))
  for index, dual in enumerate(np.asarray(upper.FarkasDual).reshape(-1)):
    if abs(float(dual)) > 1e-9:
      row = int(witness_rows[index])
      dual_active.append((
        "upper", row, tuple(map(int, features[row])), float(dual), 0,
      ))
  model.computeIIS()
  active = []
  for row, selected in enumerate(np.asarray(lower.IISConstr).reshape(-1)):
    if int(selected):
      active.append((
        "lower", row, tuple(map(int, features[row])), 1.0,
        int(lower_rhs[row]),
      ))
  for index, selected in enumerate(np.asarray(upper.IISConstr).reshape(-1)):
    if int(selected):
      row = int(witness_rows[index])
      active.append((
        "upper", row, tuple(map(int, features[row])), 1.0, 0,
      ))
  support = _exact_farkas_support(active, coefficient_count)
  if support is None:
    support = _basic_exact_farkas_support(active, coefficient_count)
  if support is None:
    active = dual_active
    support = _exact_farkas_support(active, coefficient_count)
  if support is None:
    support = _basic_exact_farkas_support(active, coefficient_count)
  if support is None:
    raise RuntimeError("could not reconstruct an exact Farkas support")
  upper_rows, lower_rows = support
  retain_state_circuit(active, support)
  if args.ray_trials:
    ray_model = gp.Model("modular-quotient-sparse-farkas-ray")
    ray_model.Params.OutputFlag = 0
    ray_model.Params.Threads = int(args.threads)
    ray_model.Params.Method = 0
    lower_count = features.shape[0]
    upper_count = len(witness_rows)
    magnitudes = ray_model.addMVar(
      lower_count + upper_count, lb=0.0, name="ray"
    )
    if required_upper_index is not None:
      ray_model.addConstr(
        magnitudes[lower_count + required_upper_index] >= 1e-7,
        name="required_upper_pair",
      )
    balance = sparse.hstack((
      -sparse.csr_matrix(features.astype(np.float64)).T,
      sparse.csr_matrix(features[witness_rows].astype(np.float64)).T,
    ), format="csr")
    ray_model.addMConstr(
      balance, magnitudes, GRB.EQUAL,
      np.zeros(coefficient_count, dtype=np.float64),
    )
    normalization = np.zeros(lower_count + upper_count, dtype=np.float64)
    normalization[:lower_count] = lower_rhs
    ray_model.addConstr(normalization @ magnitudes == 1.0)
    rng = np.random.default_rng(31_031 + modulus)
    previous = None
    support_usage = np.zeros(lower_count + upper_count, dtype=np.int64)
    best_size = len(upper_rows) + len(lower_rows)
    smallest_sampled = best_size
    for trial in range(int(args.ray_trials)):
      random_cost = rng.uniform(0.5, 1.5, lower_count + upper_count)
      if previous is None or trial % 4 == 0:
        costs = random_cost
      elif trial % 4 == 1:
        # Search for a smaller ray inside the previous support.
        costs = random_cost / np.maximum(previous, 1e-5)
      elif trial % 4 == 2:
        # Deliberately leave the previous face to obtain circuit coverage,
        # rather than rediscovering the same minimum ray indefinitely.
        costs = random_cost * (1.0 + 8.0 * (previous > 1e-8))
      else:
        # Long-run coverage pressure spreads upper semantic rows across the
        # retained family while preserving a strictly positive LP objective.
        costs = random_cost * (1.0 + support_usage)
      ray_model.setObjective(costs @ magnitudes, GRB.MINIMIZE)
      ray_model.optimize()
      if ray_model.Status != GRB.OPTIMAL:
        continue
      previous = np.asarray(magnitudes.X, dtype=np.float64)
      support_usage += previous > 1e-8
      candidate_active = []
      for row in np.flatnonzero(previous[:lower_count] > 1e-8):
        row = int(row)
        candidate_active.append((
          "lower", row, tuple(map(int, features[row])),
          -float(previous[row]), int(lower_rhs[row]),
        ))
      for index in np.flatnonzero(previous[lower_count:] > 1e-8):
        index = int(index)
        row = int(witness_rows[index])
        candidate_active.append((
          "upper", row, tuple(map(int, features[row])),
          float(previous[lower_count + index]), 0,
        ))
      candidate_support = _exact_farkas_support(
        candidate_active, coefficient_count
      )
      if candidate_support is None:
        candidate_support = _basic_exact_farkas_support(
          candidate_active, coefficient_count
        )
      if candidate_support is None:
        continue
      candidate_upper, candidate_lower = candidate_support
      retain_state_circuit(candidate_active, candidate_support)
      candidate_size = len(candidate_upper) + len(candidate_lower)
      smallest_sampled = min(smallest_sampled, candidate_size)
      if trial % 10 == 0:
        print(json.dumps({
          "event": "ray_trial",
          "trial": trial + 1,
          "support_rows": candidate_size,
          "upper_rows": len(candidate_upper),
          "lower_rows": len(candidate_lower),
          "smallest_sampled": smallest_sampled,
          "retained_state_circuits": len(collected_signatures),
        }), flush=True)
      if candidate_size < best_size:
        active = candidate_active
        support = candidate_support
        upper_rows, lower_rows = support
        best_size = candidate_size
    ray_model.dispose()
  payload = certificate_payload(active, support)
  payload["sampled_state_circuits"] = len(collected_signatures)
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
