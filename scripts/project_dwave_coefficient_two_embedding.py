#!/usr/bin/env python3
"""Restrict a valid larger serial-array embedding to a contained instance."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import networkx as nx

from sat_qubo.block_multiplication_qubo import (
  coefficient_two_serial_factoring_bqm,
  coefficient_two_serial_witness,
)
from scripts.analyze_dwave_mobius_embeddings import (
  _embedding_record,
  _ideal_graph,
)


def _one(payload: dict) -> dict:
  return payload.get("record") or payload["records"][0]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target_report", type=Path)
  parser.add_argument("donor_report", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument(
    "--topology", choices=("zephyr12", "pegasus16"), default="zephyr12"
  )
  args = parser.parse_args()

  target_record = _one(json.loads(
    args.target_report.read_text(encoding="utf-8")
  ))
  donor_record = _one(json.loads(
    args.donor_report.read_text(encoding="utf-8")
  ))
  if not donor_record.get("valid") or not donor_record.get("embedding"):
    raise ValueError("donor report does not contain a valid embedding")
  bits = int(target_record.get("bits", target_record.get("exponent")))
  factors = [int(value) for value in target_record["factors"]]
  factor_bits = target_record.get("factor_bits") or [
    value.bit_length() for value in factors
  ]
  bqm, metadata = coefficient_two_serial_factoring_bqm(
    int(target_record["target"]), int(factor_bits[0]), int(factor_bits[1])
  )
  witness = coefficient_two_serial_witness(metadata, *factors)
  witness_energy = float(bqm.energy(witness))
  if witness_energy != 0:
    raise AssertionError("target witness has nonzero energy")
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  embedding = {
    variable: list(chain)
    for variable, chain in donor_record["embedding"].items()
    if variable in source
  }
  missing = set(source) - set(embedding)
  if missing:
    raise ValueError(f"donor embedding misses {len(missing)} target variables")
  target_graph, profile = _ideal_graph(args.topology)
  record = _embedding_record(
    bits, source, bqm, target_graph, profile, embedding,
    int(donor_record.get("seed", 0)), 0.0,
  )
  if not record["valid"]:
    raise AssertionError("restricted donor chains are not a valid embedding")
  record.update({
    "bits": bits,
    "target": int(target_record["target"]),
    "factors": factors,
    "factor_bits": list(map(int, factor_bits)),
    "construction": metadata["construction"],
    "logical_linear_nonzeros": int(sum(
      value != 0 for value in bqm.linear.values()
    )),
    "logical_quadratic_nonzeros": int(sum(
      value != 0 for value in bqm.quadratic.values()
    )),
    "logical_total_nonzeros": int(
      sum(value != 0 for value in bqm.linear.values())
      + sum(value != 0 for value in bqm.quadratic.values())
    ),
    "logical_max_abs_q": float(max(
      [abs(value) for value in bqm.linear.values()]
      + [abs(value) for value in bqm.quadratic.values()]
      + [0.0]
    )),
    "factor_witness_energy": witness_energy,
    "embedding_method": "exact restriction of valid donor embedding",
    "embedding_donor": str(args.donor_report),
  })
  payload = {
    "schema": "cryptoqubo.coefficient-two-serial-embedding.v1",
    "sampling_submitted": False,
    "scope": "exact subgraph projection of a valid ideal-topology embedding",
    "hardware": asdict(profile),
    "record": record,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "bits": bits,
    "valid": record["valid"],
    "physical_qubits_used": record["physical_qubits_used"],
    "mean_chain": record["mean_chain"],
    "p95_chain": record["p95_chain"],
    "maximum_chain": record["maximum_chain"],
  }))


if __name__ == "__main__":
  main()
