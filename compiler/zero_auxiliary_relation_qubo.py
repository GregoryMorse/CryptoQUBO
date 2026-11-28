"""Exact zero-hidden-auxiliary QUBOs for deterministic multi-output cells."""

from __future__ import annotations

from dataclasses import dataclass
from time import perf_counter
from typing import Sequence

from scipy.optimize import Bounds, LinearConstraint, milp
import numpy as np

from .atom_qubo import evaluate_qubo, qubo_coefficient_count, qubo_features


__all__ = [
  "ZeroAuxiliaryRelationQubo",
  "synthesize_zero_auxiliary_relation_qubo",
]


@dataclass(frozen=True)
class ZeroAuxiliaryRelationQubo:
  status: str
  input_count: int
  output_count: int
  output_words: tuple[int, ...]
  coefficients: tuple[int, ...] | None
  maximum_absolute_coefficient: int | None
  nonzero_coefficients: int | None
  l1_norm: int | None
  positive_gap: int | None
  coefficient_cap: int | None
  seconds: float
  message: str

  def verify(self) -> bool:
    if self.status != "sat" or self.coefficients is None:
      return False
    gaps = []
    for raw, expected in enumerate(self.output_words):
      inputs = tuple((raw >> bit) & 1 for bit in range(self.input_count))
      correct = inputs + tuple(
        (expected >> bit) & 1 for bit in range(self.output_count)
      )
      if evaluate_qubo(self.coefficients, correct) != 0:
        return False
      for alternative in range(1 << self.output_count):
        if alternative == expected:
          continue
        row = inputs + tuple(
          (alternative >> bit) & 1 for bit in range(self.output_count)
        )
        energy = evaluate_qubo(self.coefficients, row)
        if energy < 1:
          return False
        gaps.append(energy)
    return min(gaps) == self.positive_gap

  def record(self) -> dict:
    return {
      "status": self.status,
      "input_count": self.input_count,
      "output_count": self.output_count,
      "output_words": list(self.output_words),
      "coefficients": (
        list(self.coefficients) if self.coefficients is not None else None
      ),
      "maximum_absolute_coefficient": self.maximum_absolute_coefficient,
      "nonzero_coefficients": self.nonzero_coefficients,
      "l1_norm": self.l1_norm,
      "positive_gap": self.positive_gap,
      "coefficient_cap": self.coefficient_cap,
      "seconds": self.seconds,
      "message": self.message,
    }


def synthesize_zero_auxiliary_relation_qubo(
    input_count: int,
    output_count: int,
    output_words: Sequence[int],
    *,
    coefficient_cap: int | None = None,
    timeout: float | None = None,
) -> ZeroAuxiliaryRelationQubo:
  """Lexicographically optimize a complete deterministic cell relation."""

  if min(input_count, output_count) < 1:
    raise ValueError("input and output counts must be positive")
  words = tuple(map(int, output_words))
  if len(words) != 1 << input_count:
    raise ValueError("one output word is required per input row")
  if min(words) < 0 or max(words) >= 1 << output_count:
    raise ValueError("an output word exceeds the declared output width")
  if coefficient_cap is not None and coefficient_cap < 1:
    raise ValueError("coefficient_cap must be positive")
  if timeout is not None and timeout <= 0:
    raise ValueError("timeout must be positive")
  started = perf_counter()
  physical = input_count + output_count
  count = qubo_coefficient_count(physical)
  feature_pairs = []
  for raw, expected in enumerate(words):
    inputs = tuple((raw >> bit) & 1 for bit in range(input_count))
    correct_bits = tuple(
      (expected >> bit) & 1 for bit in range(output_count)
    )
    correct = qubo_features(inputs + correct_bits)
    wrong = []
    for alternative in range(1 << output_count):
      if alternative == expected:
        continue
      wrong.append(qubo_features(inputs + tuple(
        (alternative >> bit) & 1 for bit in range(output_count)
      )))
    feature_pairs.append((correct, tuple(wrong)))

  # Phase one: q coefficients followed by maximum absolute coefficient.
  rows = []
  lower = []
  upper = []
  for index in range(count):
    row = [0.0] * (count + 1)
    row[index], row[-1] = 1.0, -1.0
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
    row = [0.0] * (count + 1)
    row[index], row[-1] = -1.0, -1.0
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
  for correct, wrong_rows in feature_pairs:
    rows.append([*map(float, correct), 0.0])
    lower.append(0.0); upper.append(0.0)
    for wrong in wrong_rows:
      rows.append([*map(float, wrong), 0.0])
      lower.append(1.0); upper.append(np.inf)
  objective = np.zeros(count + 1)
  objective[-1] = 1.0
  options = {"disp": False}
  if timeout is not None:
    options["time_limit"] = timeout
  first = milp(
    objective,
    integrality=np.ones(count + 1, dtype=np.uint8),
    bounds=Bounds(
      np.array([-np.inf] * count + [0.0]),
      np.array([
        *([np.inf] * count),
        np.inf if coefficient_cap is None else coefficient_cap,
      ]),
    ),
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lower), np.asarray(upper),
    ),
    options=options,
  )
  if first.status == 2:
    return ZeroAuxiliaryRelationQubo(
      "unsat", input_count, output_count, words, None,
      None, None, None, None, coefficient_cap, perf_counter() - started,
      "complete zero-hidden-auxiliary relation infeasibility proof",
    )
  if first.x is None:
    return ZeroAuxiliaryRelationQubo(
      "unknown", input_count, output_count, words, None,
      None, None, None, None, coefficient_cap, perf_counter() - started,
      "HiGHS stopped without a certificate",
    )
  optimum_maximum = int(round(first.x[-1]))

  # Phase two and three: q, |q|, used(q).
  total = 3 * count
  rows = []
  lower = []
  upper = []
  for correct, wrong_rows in feature_pairs:
    row = [0.0] * total
    row[:count] = map(float, correct)
    rows.append(row); lower.append(0.0); upper.append(0.0)
    for wrong in wrong_rows:
      row = [0.0] * total
      row[:count] = map(float, wrong)
      rows.append(row); lower.append(1.0); upper.append(np.inf)
  for index in range(count):
    for sign in (-1.0, 1.0):
      row = [0.0] * total
      row[index], row[count + index] = sign, -1.0
      rows.append(row); lower.append(-np.inf); upper.append(0.0)
      row = [0.0] * total
      row[index] = sign
      row[2 * count + index] = -optimum_maximum
      rows.append(row); lower.append(-np.inf); upper.append(0.0)
  bounds = Bounds(
    np.array([-optimum_maximum] * count + [0.0] * (2 * count)),
    np.array(
      [optimum_maximum] * count
      + [optimum_maximum] * count + [1.0] * count
    ),
  )
  objective = np.zeros(total)
  objective[2 * count:] = 1.0
  second = milp(
    objective, integrality=np.ones(total, dtype=np.uint8), bounds=bounds,
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lower), np.asarray(upper),
    ), options=options,
  )
  if second.x is None:
    return ZeroAuxiliaryRelationQubo(
      "unknown", input_count, output_count, words, None,
      None, None, None, None, coefficient_cap, perf_counter() - started,
      "secondary nnz optimization did not resolve",
    )
  optimum_nnz = int(round(sum(second.x[2 * count:])))
  row = [0.0] * total
  row[2 * count:] = [1.0] * count
  rows.append(row); lower.append(optimum_nnz); upper.append(optimum_nnz)
  objective = np.zeros(total)
  objective[count:2 * count] = 1.0
  third = milp(
    objective, integrality=np.ones(total, dtype=np.uint8), bounds=bounds,
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lower), np.asarray(upper),
    ), options=options,
  )
  if third.x is None:
    return ZeroAuxiliaryRelationQubo(
      "unknown", input_count, output_count, words, None,
      None, None, None, None, coefficient_cap, perf_counter() - started,
      "secondary L1 optimization did not resolve",
    )
  coefficients = tuple(int(round(value)) for value in third.x[:count])
  gaps = []
  for raw, expected in enumerate(words):
    inputs = tuple((raw >> bit) & 1 for bit in range(input_count))
    for alternative in range(1 << output_count):
      if alternative == expected:
        continue
      values = inputs + tuple(
        (alternative >> bit) & 1 for bit in range(output_count)
      )
      gaps.append(evaluate_qubo(coefficients, values))
  result = ZeroAuxiliaryRelationQubo(
    "sat", input_count, output_count, words, coefficients,
    max(map(abs, coefficients)), sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)), min(gaps), coefficient_cap,
    perf_counter() - started,
    "globally optimized zero-hidden-auxiliary multi-output cell",
  )
  if not result.verify():
    raise AssertionError("multi-output relation certificate failed audit")
  return result
