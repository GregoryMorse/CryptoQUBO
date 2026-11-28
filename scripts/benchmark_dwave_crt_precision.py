#!/usr/bin/env python3
"""Offline coefficient-budget sweep for the compact CRT factoring compiler."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
from dwave.embedding.chain_strength import uniform_torque_compensation
import networkx as nx

from scripts.analyze_dwave_crt_factoring import _build, _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import (
  _ideal_graph,
  best_coupler_sign_gauge,
  embedded_ising_scale,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bits", nargs="+", type=int, default=[24, 25, 26])
  parser.add_argument("--caps", nargs="+", type=int, default=[16, 32, 64, 128])
  parser.add_argument("--seed", type=int, default=0xC0DEC0DE)
  parser.add_argument("--timeout", type=int, default=5,
                      help="seconds per heuristic embedding trial; 0 builds only")
  parser.add_argument("--warm-start", nargs="*", type=Path, default=[])
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  graph, profile = _ideal_graph()
  references = []
  for path in args.warm_start:
    references.extend(json.loads(path.read_text(encoding="utf-8"))["records"])
  rows = []
  payload = {
    "schema": "cryptoqubo.crt_precision_sweep.v1",
    "hardware": asdict(profile),
    "sampling_submitted": False,
    "compiler": "compact factor-ported CRT, blocksize 4",
    "prime_pair_seed": args.seed,
    "embedding_timeout_seconds": args.timeout,
    "warm_start": list(map(str, args.warm_start)),
    "records": rows,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  for bits in args.bits:
    for cap in args.caps:
      row = {"bits": bits, "requested_maxQ": cap}
      try:
        left, right, moduli, bqm, index = _build(
          bits, args.seed, 4, factor_ports=True, maximum_abs_coefficient=cap,
        )
      except RuntimeError as error:
        detail = str(error)
        if "assembled CRT QUBO exceeds maximum_abs_coefficient" in detail:
          status = "compiler_exceeded_cap"
        elif (detail == "no CRT modulus satisfies the coefficient bound"
              or "CRT covering MILP failed: The problem is infeasible" in detail):
          status = "no_coverage_under_current_leaf_filter"
        else:
          raise
        row.update(status=status, detail=detail)
      else:
        if not args.timeout:
          row.update(status="built", target=left * right, moduli=moduli,
                     witness_verified=True, **_logical_metrics(bqm))
        else:
          row.update(embedding_preflight(
            bits, left, right, moduli, bqm, index, graph, profile,
            args.timeout, references,
          ))
      rows.append(row)
      args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
      print(json.dumps({key: row.get(key) for key in (
        "bits", "requested_maxQ", "status", "logical_variables",
        "logical_couplers", "maximum_abs_h", "maximum_abs_j",
        "physical_qubits_used", "maximum_chain", "autoscale_divisor",
        "autoscale_limiting_term",
      )}), flush=True)


def embedding_preflight(bits, left, right, moduli, bqm, index, graph, profile,
                        timeout, references):
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  warm = sorted(
    (r for r in references if r.get("target") == left * right and r.get("embedding")),
    key=lambda r: (r["maximum_chain"], r["physical_qubits_used"]),
  )
  # Replay a validated embedding or use a nearby one as a starting point.
  for reference in warm:
    embedding = reference["embedding"]
    if set(source) == set(embedding) and is_valid_embedding(embedding, source, graph):
      row = {key: reference[key] for key in (
        "embedding", "mapped_variables", "physical_qubits_used", "mean_chain",
        "p95_chain", "maximum_chain", "seed",
      )}
      row.update(embedding_origin="validated_replay", moduli=moduli,
                 substitution_index=index, target=left * right, valid_embedding=True,
                 witness_verified=True, **_logical_metrics(bqm))
      break
  else:
    warmest = max(warm, key=lambda r: len(source.nodes & r["embedding"].keys()),
                  default=None)
    row = _record(
      bits, left, right, moduli, bqm, index, graph, profile,
      seed=bits * 1000, timeout=timeout, threads=1, tries=1,
      chainlength_patience=5, max_no_improvement=8,
      initial_chains=warmest["embedding"] if warmest else None,
    )
    row["embedding_origin"] = "bounded_warm_trial" if warmest else "bounded_trial"
  row["status"] = "embedded" if row["valid_embedding"] else "not_embedded"
  if not row["valid_embedding"]:
    return row

  spin = bqm.change_vartype(dimod.SPIN, inplace=False)
  chain_strength = float(uniform_torque_compensation(spin, embedding=row["embedding"]))
  row["uniform_torque_chain_strength"] = chain_strength
  # Raw Ising units, with the same dimensionless chain ratio for every BQM.
  peak = max(map(abs, spin.quadratic.values()), default=1.0) or 1.0
  row["chain_sweep"] = [
    {"ratio_to_logical_max_abs_J": ratio, "chain_strength": ratio * peak,
     **embedded_ising_scale(
       embed_bqm(spin, row["embedding"], graph, chain_strength=ratio * peak),
       graph, profile,
     )}
    for ratio in (0.5, 1.0, 1.5, 2.0)
  ]
  physical = embed_bqm(spin, row["embedding"], graph, chain_strength=chain_strength)
  row.update(embedded_ising_scale(physical, graph, profile))
  gauged, flipped, coupler_optimum = best_coupler_sign_gauge(
    physical, row["embedding"], profile,
  )
  row["coupler_sign_gauge"] = {
    "flipped_variables": flipped,
    "exact_minimum_individual_coupler_divisor": coupler_optimum,
    **embedded_ising_scale(gauged, graph, profile),
  }
  return row


if __name__ == "__main__":
  main()
