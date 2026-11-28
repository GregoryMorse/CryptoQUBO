#!/usr/bin/env python3
"""Extract deletion-minimal exponent-phase cores for failed p=53 quadruples."""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
import random
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from scripts.search_cyclic_mother_modular_codebook import (
  least_primitive_root,
  offset_representation_system,
)


PAIR_SCAN = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "cyclic_mother_pairs_p53_20260803.json"
)
OUTPUT = (
  ROOT / "research_results" / "fixed_modular_qubo"
  / "cyclic_mother_quadruple_phase_cores_p53_20260803.json"
)


def is_feasible(matrix, rhs, rows) -> bool:
  rows = tuple(rows)
  result = milp(
    np.zeros(matrix.shape[1]),
    integrality=np.ones(matrix.shape[1], dtype=np.uint8),
    bounds=Bounds(0.0, 1.0),
    constraints=LinearConstraint(matrix[list(rows)], rhs[list(rows)], rhs[list(rows)]),
  )
  if result.status not in (0, 2):
    raise RuntimeError(f"phase-core MILP was undecided: {result.message}")
  return result.status == 0


def deletion_core(matrix, rhs, order) -> tuple[int, ...]:
  core = list(range(matrix.shape[0]))
  for phase in order:
    trial = tuple(item for item in core if item != phase)
    if not is_feasible(matrix, rhs, trial):
      core.remove(phase)
  if is_feasible(matrix, rhs, core):
    raise RuntimeError("reported phase core is feasible")
  if any(not is_feasible(matrix, rhs, tuple(x for x in core if x != phase))
         for phase in core):
    raise RuntimeError("phase core is not deletion-minimal")
  return tuple(core)


def coset_stats(core, index: int) -> dict:
  counts = [sum(phase % index == residue for phase in core)
            for residue in range(index)]
  probabilities = [count / len(core) for count in counts if count]
  entropy = -sum(value * math.log2(value) for value in probabilities)
  return {
    "index": index,
    "counts": counts,
    "cosets_touched": sum(count > 0 for count in counts),
    "maximum_fraction": max(counts) / len(core),
    "normalized_entropy": entropy / math.log2(index) if index > 1 else 0.0,
  }


def main() -> None:
  prime = 53
  basis = (1, 1, 1, 2, 4, 8, 16, 20)
  generator = least_primitive_root(prime)
  group = (3, 4, 5, 7)
  pair_payload = json.loads(PAIR_SCAN.read_text(encoding="utf-8"))
  allowed = {}
  for item in pair_payload["scans"]:
    if item["status"] == "feasible":
      allowed.setdefault(tuple(item["coordinates"]), set()).add(item["delta"])
  offset_cases = []
  for first in sorted(allowed[(3, 4)]):
    for second in sorted(allowed[(3, 5)]):
      if (second - first) % 52 not in allowed[(4, 5)]:
        continue
      for third in sorted(allowed[(3, 7)]):
        if (
            (third - first) % 52 in allowed[(4, 7)]
            and (third - second) % 52 in allowed[(5, 7)]
        ):
          offset_cases.append((0, first, second, third))
  if len(offset_cases) != 22:
    raise RuntimeError(f"expected 22 pair-compatible cases, got {len(offset_cases)}")

  started = time.time()
  records = []
  for case_index, offsets in enumerate(offset_cases):
    matrix, rhs = offset_representation_system(
      prime, basis, generator, group, offsets
    )
    if is_feasible(matrix, rhs, range(52)):
      raise RuntimeError(f"quadruple case unexpectedly feasible: {offsets}")
    orders = [list(range(52)), list(reversed(range(52)))]
    for seed in (0, 1):
      order = list(range(52))
      random.Random(1009 * case_index + seed).shuffle(order)
      orders.append(order)
    cores = []
    for order_index, order in enumerate(orders):
      core = deletion_core(matrix, rhs, order)
      cores.append({
        "deletion_order": order_index,
        "phases": core,
        "size": len(core),
        "cosets": [coset_stats(core, index) for index in (2, 4, 13)],
      })
    records.append({"offsets": offsets, "cores": cores})
    print(f"case {case_index + 1}/22 offsets={offsets} "
          f"core_sizes={[item['size'] for item in cores]}", flush=True)

  all_cores = [core for record in records for core in record["cores"]]
  coset_summary = {}
  for index in (2, 4, 13):
    stats = [
      next(item for item in core["cosets"] if item["index"] == index)
      for core in all_cores
    ]
    group_size = 52 // index
    expected_one_coset = sum(
      index * math.comb(group_size, core["size"])
      / math.comb(52, core["size"])
      if core["size"] <= group_size else 0.0
      for core in all_cores
    )
    coset_summary[str(index)] = {
      "observed_one_coset_cores": sum(
        item["cosets_touched"] == 1 for item in stats
      ),
      "random_same_size_expected_one_coset_cores": expected_one_coset,
      "mean_normalized_entropy": sum(
        item["normalized_entropy"] for item in stats
      ) / len(stats),
    }
  result = {
    "format": "cryptoqubo.cyclic-mother-quadruple-phase-cores",
    "prime": prime,
    "basis": basis,
    "generator": generator,
    "coordinates": group,
    "weights": tuple(basis[index] for index in group),
    "records": records,
    "summary": {
      "offset_cases": len(records),
      "deletion_cores": len(all_cores),
      "minimum_core_size": min(core["size"] for core in all_cores),
      "maximum_core_size": max(core["size"] for core in all_cores),
      "mean_core_size": sum(core["size"] for core in all_cores) / len(all_cores),
      "coset_concentration": coset_summary,
      "elapsed_seconds": time.time() - started,
    },
  }
  OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result["summary"], indent=2))
  print(f"wrote {OUTPUT}")


if __name__ == "__main__":
  main()
