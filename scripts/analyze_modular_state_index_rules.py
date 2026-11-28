#!/usr/bin/env python3
"""Regress exact monomial leaf states against simple modulus-bit selectors.

The training criterion is deliberately weaker than predicting the
coefficient winner: a rule succeeds when it selects *any* exact one-monomial
state at every training prime.  Candidate index selectors include absolute
positions, offsets from the MSB, and ranked set/zero bit positions of the
modulus.  Holdout primes are checked first against the coefficient-free trade
filter, so a failed prediction is an exact structural rejection requiring no
QUBO optimization.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_modular_quotient_state_functions import make_problem
from scripts.search_modular_state_monomials import monomial_candidates


MONOMIAL = re.compile(r"([xy])(\d+)\*([xy])(\d+)")


def bit_selectors(modulus: int) -> dict[str, int]:
  width = (modulus - 1).bit_length()
  result = {f"absolute-{index}": index for index in range(width)}
  result.update(
    {f"msb-minus-{offset}": width - 1 - offset for offset in range(width)}
  )
  for bit, label in ((1, "set"), (0, "zero")):
    positions = [
      index for index in range(width) if ((modulus >> index) & 1) == bit
    ]
    result.update({
      f"{label}-from-lsb-{rank}": index
      for rank, index in enumerate(positions)
    })
    result.update({
      f"{label}-from-msb-{rank}": index
      for rank, index in enumerate(reversed(positions))
    })
  return result


def exact_operand_monomials(root: Path) -> dict[int, dict[str, tuple[int, int]]]:
  """Map modulus/expression to ``(max coefficient, nonzeros)``."""

  result: dict[int, dict[str, tuple[int, int]]] = {}
  for path in root.rglob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      continue
    if not isinstance(payload, dict):
      continue
    solved = payload.get("result") or {}
    if (
        payload.get("format") != "cryptoqubo.modular-quotient-leaf.v1"
        or solved.get("status") != "sat"
        or solved.get("coefficients") is None
    ):
      continue
    expression = payload.get("state_expression")
    products = payload.get("correction_products") or ()
    if expression is None and len(products) == 1:
      first, second = products[0]
      expression = f"x{int(first)}*y{int(second)}"
    match = MONOMIAL.fullmatch(str(expression))
    if match is None:
      continue
    coefficients = tuple(map(int, solved["coefficients"]))
    score = max(map(abs, coefficients)), sum(value != 0 for value in coefficients)
    prime = int(payload["modulus"])
    previous = result.setdefault(prime, {}).get(str(expression))
    if previous is None or score < previous:
      result[prime][str(expression)] = score
  return result


def expressions_for_rule(
  family: str, first: int, second: int,
) -> tuple[str, ...]:
  if first == second:
    return ()
  if family == "same-operand":
    low, high = sorted((first, second))
    return f"x{low}*x{high}", f"y{low}*y{high}"
  return f"x{first}*y{second}", f"x{second}*y{first}"


def regress_rules(
  catalog: dict[int, dict[str, tuple[int, int]]],
  training_primes: tuple[int, ...],
) -> tuple[dict, ...]:
  selectors = {
    prime: bit_selectors(prime) for prime in training_primes
  }
  common_names = sorted(set.intersection(*(
    set(values) for values in selectors.values()
  )))
  rules = []
  for family in ("same-operand", "cross-operand"):
    for first_name in common_names:
      for second_name in common_names:
        if second_name < first_name:
          continue
        witnesses = []
        for prime in training_primes:
          expressions = expressions_for_rule(
            family,
            selectors[prime][first_name], selectors[prime][second_name],
          )
          hits = [
            (catalog.get(prime, {})[expression], expression)
            for expression in expressions
            if expression in catalog.get(prime, {})
          ]
          if not hits:
            break
          score, expression = min(hits)
          witnesses.append({
            "modulus": prime,
            "expression": expression,
            "maximum_coefficient": score[0],
            "nonzeros": score[1],
          })
        if len(witnesses) == len(training_primes):
          rules.append({
            "family": family,
            "first_selector": first_name,
            "second_selector": second_name,
            "training_witnesses": witnesses,
            "training_maximum_coefficient": max(
              item["maximum_coefficient"] for item in witnesses
            ),
          })
  return tuple(sorted(
    rules,
    key=lambda rule: (
      rule["training_maximum_coefficient"],
      rule["family"], rule["first_selector"], rule["second_selector"],
    ),
  ))


def validate_rule(rule: dict, primes: tuple[int, ...]) -> tuple[dict, ...]:
  records = []
  for prime in primes:
    selectors = bit_selectors(prime)
    names = rule["first_selector"], rule["second_selector"]
    if any(name not in selectors for name in names):
      records.append({
        "modulus": prime, "status": "selector-undefined", "expressions": (),
      })
      continue
    expressions = expressions_for_rule(
      rule["family"], selectors[names[0]], selectors[names[1]]
    )
    survivors = {
      expression for expression, _column in monomial_candidates(
        make_problem(prime)
      )
    }
    surviving = tuple(
      expression for expression in expressions if expression in survivors
    )
    records.append({
      "modulus": prime,
      "status": "trade-compatible" if surviving else "trade-infeasible",
      "expressions": expressions,
      "surviving_expressions": surviving,
    })
  return tuple(records)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--root", type=Path, default=Path("research_results/linear_leaf")
  )
  parser.add_argument("--training-primes", default="13,19,23,29")
  parser.add_argument("--holdout-primes", default="37,41,43")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  training = tuple(map(int, args.training_primes.split(",")))
  holdout = tuple(map(int, args.holdout_primes.split(",")))
  catalog = exact_operand_monomials(args.root)
  rules = regress_rules(catalog, training)
  records = tuple({
    **rule,
    "holdout": validate_rule(rule, holdout),
  } for rule in rules)
  payload = {
    "format": "cryptoqubo.modular-state-index-regression.v1",
    "training_primes": training,
    "holdout_primes": holdout,
    "exact_single_monomial_counts": {
      str(prime): len(catalog.get(prime, {}))
      for prime in tuple(dict.fromkeys(training + holdout))
    },
    "rules_fitting_every_training_prime": len(records),
    "rules_surviving_every_holdout_trade_filter": sum(
      all(item["status"] == "trade-compatible" for item in rule["holdout"])
      for rule in records
    ),
    "rules": records,
    "conclusion": (
      "simple modulus-bit index rules fit the small training set but fail "
      "the coefficient-free holdout trade equations"
      if records and not any(
        all(item["status"] == "trade-compatible" for item in rule["holdout"])
        for rule in records
      ) else
      "the requested selector family was not structurally falsified"
    ),
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
