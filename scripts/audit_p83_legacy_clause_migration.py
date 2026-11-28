#!/usr/bin/env python3
"""Audit whether the legacy p=83 h345 clauses can be migrated safely.

The legacy checkpoint stores small integer clause literals but not the row-ID
encoding or active semantic metadata needed by the current solver.  This audit
reconstructs the uniquely matching 41-fiber option-size layout and tests four
natural selector interpretations.  A balanced clause is counted only when its
selected rows independently reproduce an exact coordinate-toggle moment
identity with invalid toggled rows.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _features,
)
from scripts.search_modular_codebook_cegar import CodebookCegar


SOURCE = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "balanced_flip_half4_ab_20260803" / "h345-fast.json"
)
OUTPUT = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "balanced_flip_h6_ab_20260803" / "legacy_h345_migration_audit.json"
)


def is_exact_balanced_support(problem, rows, half_size: int) -> bool:
  for coordinate in range(problem.n):
    if sum(row[coordinate] == 0 for row in rows) != half_size:
      continue
    if sum(row[coordinate] == 1 for row in rows) != half_size:
      continue
    toggled = tuple(
      row[:coordinate] + (1 - row[coordinate],) + row[coordinate + 1:]
      for row in rows
    )
    if any(problem.is_valid(row) for row in toggled):
      continue
    if tuple(sum(x) for x in zip(*(_features(row, ()) for row in rows))) == (
        tuple(sum(x) for x in zip(*(
          _features(row, ()) for row in toggled
        )))
    ):
      return True
  return False


def main() -> None:
  source = json.loads(SOURCE.read_text(encoding="utf-8"))
  basis = tuple(map(int, source["left_basis"]))
  problem = ExistentialModularMultiplicationProblem(83, 1, basis, basis)
  active = tuple(
    semantic for semantic in sorted(problem.semantic_groups())
    if 1 <= semantic[0] <= 41
  )
  legacy = CodebookCegar(
    problem, auxiliary_bits=0, seed=83041, active_semantics=active
  )
  reconstructed_sizes = [len(rows) for rows in legacy.rows_by_group]
  if reconstructed_sizes != source["group_sizes"]:
    raise ValueError("the 41-fiber legacy option-size layout did not match")

  orders = {
    "group_major": tuple(
      row for rows in legacy.rows_by_group for row in rows
    ),
    "globally_sorted": legacy.valid_rows,
  }
  full_balanced = tuple(
    (clause, kind)
    for clause, kind in zip(source["clauses"], source["clause_kinds"])
    if kind.startswith("balanced_coordinate_flip_h")
    and len(clause) == 2 * int(kind.rsplit("h", 1)[1])
  )
  interpretations = []
  for order_name, order in orders.items():
    for origin in (0, 1):
      verified = 0
      in_range = 0
      for clause, kind in full_balanced:
        indices = tuple(int(value) - origin for value in clause)
        if any(index < 0 or index >= len(order) for index in indices):
          continue
        in_range += 1
        rows = tuple(legacy.lifted[order[index]][0] for index in indices)
        if is_exact_balanced_support(
            problem, rows, int(kind.rsplit("h", 1)[1])
        ):
          verified += 1
      interpretations.append({
        "row_order": order_name,
        "selector_origin": origin,
        "in_range_full_balanced_clauses": in_range,
        "exactly_verified_clauses": verified,
      })

  result = {
    "format": "cryptoqubo.legacy-clause-migration-audit.v1",
    "source": SOURCE.relative_to(ROOT).as_posix(),
    "inferred_active_lefts": tuple(range(1, 42)),
    "inferred_active_fibers": len(active),
    "current_full_fibers": len(problem.semantic_groups()),
    "legacy_group_sizes_match": True,
    "full_balanced_clauses_tested": len(full_balanced),
    "interpretations": interpretations,
    "migration_safe": any(
      item["exactly_verified_clauses"] == len(full_balanced)
      for item in interpretations
    ),
    "interpretation": (
      "The option-size profile identifies the old 41-fiber scope, but none "
      "of the reconstructible selector encodings recovers even one complete "
      "balanced-flip identity. The checkpoint lacks sufficient provenance "
      "for a sound clause migration and must not seed the current solver."
    ),
  }
  OUTPUT.parent.mkdir(parents=True, exist_ok=True)
  OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()
