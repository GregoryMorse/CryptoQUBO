#!/usr/bin/env python3
"""Test prime-uniform collision-graph laws on existing catalog leaves.

Threshold coefficient vectors are non-unique LP representatives, so regressing
those vectors directly is not invariant.  This script instead predicts the
induced orientation of every collision edge incident to the catalog-selected
representative.  A successful law must make the selected word a sink for every
residue, not merely attain high average edge accuracy.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler
from sklearn.tree import DecisionTreeClassifier

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


TRAIN_PRIMES = (41, 43, 47, 53, 59, 61, 67, 73)
EXTERNAL_PRIMES = (71, 79)
MAX_WIDTH = 10


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> index) & 1 for index in range(width))


def padded(values, scale: float = 1.0) -> list[float]:
  result = [float(value) / scale for value in values]
  return result + [0.0] * (MAX_WIDTH - len(result))


def catalog_payload(entries: dict, prime: int) -> dict:
  entry = entries[(prime, 1, False)]
  left_width, right_width = map(int, entry[:2])
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
  selected = ({}, {})
  for left_word, right_word, auxiliary in entry[5]:
    if auxiliary:
      continue
    left = bits(left_word, left_width)
    right = bits(right_word, right_width)
    left_value = sum(a * b for a, b in zip(left, left_basis)) % prime
    right_value = sum(a * b for a, b in zip(right, right_basis)) % prime
    selected[0][left_value] = left
    selected[1][right_value] = right
  return {
    "basis": (left_basis, right_basis),
    "selected": selected,
  }


def build_rows(entries: dict, primes: tuple[int, ...]) -> list[dict]:
  rows = []
  for prime in primes:
    payload = catalog_payload(entries, prime)
    for side in (0, 1):
      basis = payload["basis"][side]
      selected = payload["selected"][side]
      opposite_selected = payload["selected"][1 - side]
      grouped = defaultdict(list)
      for word in product((0, 1), repeat=len(basis)):
        residue = sum(bit * weight for bit, weight in zip(word, basis)) % prime
        grouped[residue].append(word)
      mask_occurrences = Counter()
      for words in grouped.values():
        for first, second in combinations(words, 2):
          mask_occurrences[tuple(a ^ b for a, b in zip(first, second))] += 1
      for residue in range(1, prime):
        chosen = selected[residue]
        opposite_residue = pow(residue, -1, prime)
        opposite = opposite_selected[opposite_residue]
        words = grouped[residue]
        for other in words:
          if other == chosen:
            continue
          first, second = sorted((chosen, other))
          mask = tuple(a ^ b for a, b in zip(first, second))
          delta = tuple(b - a for a, b in zip(first, second))
          signed_weight_delta = sum(
            change * weight for change, weight in zip(delta, basis)
          )
          positive_weight = sum(
            weight for change, weight in zip(delta, basis) if change > 0
          )
          negative_weight = sum(
            weight for change, weight in zip(delta, basis) if change < 0
          )
          structural = [
            float(side), len(basis) / MAX_WIDTH,
            len(words) / (1 << len(basis)),
            sum(mask) / len(basis),
            mask_occurrences[mask] / (1 << len(basis)),
            sum(first) / len(basis), sum(second) / len(basis),
            positive_weight / prime, negative_weight / prime,
            signed_weight_delta / prime,
            *padded(basis, prime),
            *padded(mask),
            *padded(delta),
            *padded(first),
          ]
          arithmetic = [
            *structural,
            math.log2(prime) / 12.0,
            residue / prime,
            opposite_residue / prime,
          ]
          coupled = [*arithmetic, *padded(opposite)]
          rows.append({
            "prime": prime,
            "side": side,
            "residue": residue,
            "label": int(chosen == second),
            "features": {
              "structural": structural,
              "arithmetic": arithmetic,
              "coupled": coupled,
            },
          })
  return rows


def make_model(kind: str):
  if kind == "linear":
    return make_pipeline(
      StandardScaler(),
      LogisticRegression(C=1e4, max_iter=5000, solver="lbfgs"),
    )
  if kind == "quadratic":
    return make_pipeline(
      PolynomialFeatures(degree=2, include_bias=False),
      StandardScaler(),
      LogisticRegression(C=1e3, max_iter=5000, solver="lbfgs"),
    )
  if kind.startswith("tree"):
    depth = None if kind == "tree_full" else int(kind.removeprefix("tree"))
    return DecisionTreeClassifier(
      max_depth=depth, min_samples_leaf=1, random_state=0,
    )
  raise ValueError(kind)


def matrix(rows: list[dict], family: str) -> tuple[np.ndarray, np.ndarray]:
  return (
    np.asarray([row["features"][family] for row in rows], dtype=float),
    np.asarray([row["label"] for row in rows], dtype=np.uint8),
  )


def score_predictions(rows: list[dict], predicted: np.ndarray) -> dict:
  correct = predicted == np.asarray([row["label"] for row in rows])
  by_fiber = defaultdict(list)
  for row, is_correct in zip(rows, correct):
    by_fiber[(row["prime"], row["side"], row["residue"])].append(
      bool(is_correct)
    )
  exact_fibers = Counter()
  total_fibers = Counter()
  for (prime, _side, _residue), values in by_fiber.items():
    total_fibers[prime] += 1
    exact_fibers[prime] += int(all(values))
  return {
    "edge_accuracy": float(np.mean(correct)),
    "incorrect_edges": int(np.sum(~correct)),
    "exact_sink_fibers_by_prime": {
      str(prime): {
        "exact": exact_fibers[prime],
        "total": total_fibers[prime],
      }
      for prime in sorted(total_fibers)
    },
    "all_catalog_representatives_are_sinks": bool(np.all(correct)),
  }


def fit_report(rows: list[dict], family: str, kind: str) -> dict:
  training = [row for row in rows if row["prime"] in TRAIN_PRIMES]
  external = [row for row in rows if row["prime"] in EXTERNAL_PRIMES]
  x_train, y_train = matrix(training, family)
  model = make_model(kind)
  model.fit(x_train, y_train)
  report = {
    "feature_family": family,
    "model": kind,
    "feature_count": int(x_train.shape[1]),
    "training": score_predictions(training, model.predict(x_train)),
  }
  if kind.startswith("tree"):
    tree = model.tree_
    report["tree_nodes"] = int(tree.node_count)
    report["tree_leaves"] = int(tree.n_leaves)
    report["tree_depth"] = int(tree.max_depth)

  x_external, _ = matrix(external, family)
  report["external_71_79"] = score_predictions(
    external, model.predict(x_external),
  )

  held_out = {}
  combined_predictions = []
  combined_rows = []
  for prime in TRAIN_PRIMES:
    fit_rows = [row for row in training if row["prime"] != prime]
    test_rows = [row for row in training if row["prime"] == prime]
    x_fit, y_fit = matrix(fit_rows, family)
    x_test, _ = matrix(test_rows, family)
    fold_model = make_model(kind)
    fold_model.fit(x_fit, y_fit)
    prediction = fold_model.predict(x_test)
    held_out[str(prime)] = score_predictions(test_rows, prediction)
    combined_predictions.extend(map(int, prediction))
    combined_rows.extend(test_rows)
  report["leave_one_prime_out"] = score_predictions(
    combined_rows, np.asarray(combined_predictions, dtype=np.uint8),
  )
  report["leave_one_prime_out_by_prime"] = held_out
  return report


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  entries = load_modular_cache(args.cache)
  rows = build_rows(entries, TRAIN_PRIMES + EXTERNAL_PRIMES)
  reports = []
  for family in ("structural", "arithmetic", "coupled"):
    # Dense quadratic logistic regression turned this diagnostic into a
    # multi-minute optimizer and failed to converge.  Bounded and unrestricted
    # trees provide the nonlinear controls without hiding complexity in 2,000+
    # polynomial coefficients.
    for kind in ("linear", "tree4", "tree8", "tree_full"):
      reports.append(fit_report(rows, family, kind))
  result = {
    "format": "cryptoqubo.collision-graph-orientation-law.v1",
    "invariant_target": (
      "orientation of collision edges incident to each catalog-selected word; "
      "raw threshold coefficients are intentionally not regressed"
    ),
    "training_primes": TRAIN_PRIMES,
    "external_primes": EXTERNAL_PRIMES,
    "observations_by_prime": dict(sorted(Counter(
      row["prime"] for row in rows
    ).items())),
    "models": reports,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  summary = []
  for report in reports:
    summary.append({
      "features": report["feature_family"],
      "model": report["model"],
      "train_edge": report["training"]["edge_accuracy"],
      "train_all_sinks": report["training"][
        "all_catalog_representatives_are_sinks"
      ],
      "lopo_edge": report["leave_one_prime_out"]["edge_accuracy"],
      "lopo_all_sinks": report["leave_one_prime_out"][
        "all_catalog_representatives_are_sinks"
      ],
      "external_edge": report["external_71_79"]["edge_accuracy"],
      "external_all_sinks": report["external_71_79"][
        "all_catalog_representatives_are_sinks"
      ],
      "tree_leaves": report.get("tree_leaves"),
    })
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
