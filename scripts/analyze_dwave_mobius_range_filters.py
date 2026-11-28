#!/usr/bin/env python3
"""Minor-embed complete range-safe dyadic Mobius factoring QUBOs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import dimod
import minorminer
import networkx as nx

from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2_sparse,
)
from scripts.analyze_dwave_mobius_embeddings import (
  _embedding_record,
  _ideal_graph,
)


def logical_bqm(payload: dict) -> dimod.BinaryQuadraticModel:
  if payload.get("status") != "sat":
    raise ValueError("a complete SAT range-filter certificate is required")
  linear = {}
  quadratic = {}
  for first, second, value in payload["combined_sparse_terms"]:
    if first == second:
      linear[int(first)] = float(value)
    else:
      quadratic[int(first), int(second)] = float(value)
  return dimod.BinaryQuadraticModel(
    linear,
    quadratic,
    float(payload["combined_constant"]),
    dimod.BINARY,
  )


def analyze(
    path: Path,
    *,
    timeout: int,
    threads: int,
    tries: int,
    seed: int,
) -> dict:
  payload = json.loads(path.read_text(encoding="utf-8"))
  bqm = logical_bqm(payload)
  variables = int(payload["mobius_variables"])
  bqm.add_variables_from({index: 0.0 for index in range(variables)})
  source = nx.Graph()
  source.add_nodes_from(range(variables))
  source.add_edges_from(bqm.quadratic)
  target_graph, profile = _ideal_graph("zephyr12")
  started = time.perf_counter()
  embedding, _valid = minorminer.find_embedding(
    source,
    target_graph,
    timeout=timeout,
    threads=threads,
    tries=tries,
    random_seed=seed,
    chainlength_patience=20,
    max_no_improvement=10,
    return_overlap=True,
  )
  elapsed = time.perf_counter() - started
  record = _embedding_record(
    int(payload["exponent"]),
    source,
    bqm,
    target_graph,
    profile,
    dict(embedding),
    seed,
    elapsed,
  )
  problem, encoding = direct_power_of_two_unit_product_qubo_q2_sparse(
    int(payload["exponent"]), int(payload["target"])
  )
  minimum = int(payload["factor_minimum"])
  maximum = int(payload["factor_maximum"])
  factor_energies = [
    float(bqm.energy(dict(enumerate(original))))
    for semantic, original, auxiliary in encoding.zero_witnesses
    if (
      not auxiliary
      and minimum <= int(semantic[0]) <= maximum
      and minimum <= int(semantic[1]) <= maximum
    )
  ]
  return {
    "certificate": str(path),
    "target": int(payload["target"]),
    "factor_bits": int(payload["factor_bits"]),
    "factor_witness_energies": factor_energies,
    "logical_max_abs_qubo_coefficient": int(
      payload["combined_max_abs_qubo_coefficient"]
    ),
    **record,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificates", nargs="+", type=Path)
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--tries", type=int, default=2)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  records = [
    analyze(
      path,
      timeout=args.timeout,
      threads=args.threads,
      tries=args.tries,
      seed=args.seed + index,
    )
    for index, path in enumerate(args.certificates)
  ]
  result = {
    "schema": "cryptoqubo.dwave-mobius-range-filter-embedding.v1",
    "topology": "ideal_zephyr12",
    "qpu_samples_submitted": False,
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps([
    {
      key: record.get(key) for key in (
        "exponent", "target", "factor_bits", "logical_variables",
        "logical_couplers", "logical_maximum_degree", "physical_qubits_used",
        "mean_chain", "p95_chain", "maximum_chain", "valid",
      )
    }
    for record in records
  ]))


if __name__ == "__main__":
  main()
