#!/usr/bin/env python3
"""Leave-one-modulus-out validation of a small-parent radix-lineage rank.

The rank is deliberately only a scheduler: it never declares a radix
feasible or infeasible.  For a target ``n`` it uses exclusively verified
zero-auxiliary k=1 operands at moduli below ``n``.  Each candidate operand is
factored post-hoc into at most two congruent parent blocks and one free digit.
Candidates whose best decomposition uses smaller parent moduli rank first.

This gives a falsifiable guard against fitting a lineage rule to the prime it
is meant to predict.  In particular, 41/43/47 can be held out while their
already-generated candidate pools are ranked from earlier leaves only.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import is_prime_power_modulus, load_modular_cache
from scripts.audit_lifted_parent_grammar import operand_decompositions


def canonical_basis(values):
  return tuple(sorted(map(int, values)))


def canonical_pair(left, right):
  left, right = canonical_basis(left), canonical_basis(right)
  return min((left, right), (right, left))


def linked_operands(catalogs, target):
  operands = {}
  for path in catalogs:
    for (modulus, residue, square), entry in load_modular_cache(path).items():
      if (
          square or residue != 1 or entry[7]
          or modulus >= target or not is_prime_power_modulus(modulus)
      ):
        continue
      for side, basis in (("left", entry[2]), ("right", entry[3])):
        basis = canonical_basis(basis)
        operands.setdefault((modulus, basis), {
          "modulus": int(modulus),
          "leaf": f"n{modulus}:{','.join(map(str, basis))}",
          "side": side, "basis": basis,
        })
  return tuple(operands.values())


def decomposition_metrics(basis, parents):
  rows = operand_decompositions(
    basis, parents, maximum_parents=2, maximum_free_digits=1,
  )
  candidates = []
  for row in rows:
    moduli = tuple(sorted(
      int(parent["modulus"]) for parent in row.get("parents", ())
    ))
    candidates.append((
      max(moduli, default=10**9), sum(moduli),
      len(row.get("additions", ())), len(moduli), moduli, row,
    ))
  if not candidates:
    return (10**9, 10**9, 10**9, 10**9, (), None)
  return min(candidates, key=lambda item: (
    item[:5], json.dumps(item[5], sort_keys=True, separators=(",", ":")),
  ))


def lineage_score(left_metrics, right_metrics):
  """Return the pre-registered small-parent scheduling score."""
  return (
    max(left_metrics[0], right_metrics[0]),
    left_metrics[0] + right_metrics[0],
    left_metrics[1] + right_metrics[1],
    left_metrics[2] + right_metrics[2],
    left_metrics[3] + right_metrics[3],
  )


def load_attempts(path, modulus, total_width):
  pairs = {}
  for line in path.read_text(encoding="utf-8").splitlines():
    if not line.strip():
      continue
    row = json.loads(line)
    if (
        int(row.get("modulus", -1)) != modulus
        or int(row.get("total_width", -1)) != total_width
    ):
      continue
    pair = canonical_pair(row["left_basis"], row["right_basis"])
    previous = pairs.get(pair)
    if previous is None or previous.get("status") != "sat":
      pairs[pair] = row
  return pairs


def validate_modulus(modulus, attempts, catalogs, top):
  production = load_modular_cache(catalogs[0]).get((modulus, 1, False))
  widths = []
  for line in attempts.read_text(encoding="utf-8").splitlines():
    if line.strip():
      row = json.loads(line)
      if int(row.get("modulus", -1)) == modulus:
        widths.append(int(row["total_width"]))
  if production is not None:
    total_width = int(production[0]) + int(production[1])
    known_pair = canonical_pair(production[2], production[3])
  elif widths:
    total_width = max(widths)
    known_pair = None
  else:
    raise ValueError(f"no candidate attempts exist for modulus {modulus}")
  pairs = load_attempts(attempts, modulus, total_width)
  parents = linked_operands(catalogs, modulus)
  ranked = []
  for pair, attempt in pairs.items():
    left = decomposition_metrics(pair[0], parents)
    right = decomposition_metrics(pair[1], parents)
    ranked.append({
      "left_basis": list(pair[0]), "right_basis": list(pair[1]),
      "attempt_status": attempt.get("status", "unknown"),
      "score": list(lineage_score(left, right)),
      "left_parent_moduli": list(left[4]),
      "right_parent_moduli": list(right[4]),
      "left_decomposition": left[5], "right_decomposition": right[5],
      "known_production_pair": pair == known_pair,
    })
  ranked.sort(key=lambda row: (
    tuple(row["score"]), row["left_basis"], row["right_basis"],
  ))
  known_rank = next((
    index + 1 for index, row in enumerate(ranked)
    if row["known_production_pair"]
  ), None)
  return {
    "modulus": modulus, "total_width": total_width,
    "candidate_count": len(ranked), "known_production_rank": known_rank,
    "parents_are_strictly_earlier": True,
    "top": ranked[:top],
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--attempts", type=Path, required=True)
  parser.add_argument("--catalog", type=Path, action="append", required=True)
  parser.add_argument("--modulus", type=int, action="append", required=True)
  parser.add_argument("--top", type=int, default=8)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = {
    "format": "cryptoqubo.prime-lineage-leave-one-out.v1",
    "interpretation": "ranking-only; never a feasibility certificate",
    "rank_rule": (
      "minimize largest parent, sum of side maxima, total parent moduli, "
      "free digits, then parent-block count"
    ),
    "results": [
      validate_modulus(
        modulus, args.attempts, args.catalog, max(1, args.top),
      )
      for modulus in args.modulus
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    row["modulus"]: {
      "candidate_count": row["candidate_count"],
      "known_production_rank": row["known_production_rank"],
    }
    for row in payload["results"]
  }, indent=2))


if __name__ == "__main__":
  main()
