#!/usr/bin/env python3
"""Compare static chain-repair margins on a matched, complete factoring target."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

if __package__ in (None, ""):
  sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
import minorminer
import networkx as nx

from sat_qubo.block_multiplication_qubo import (
  carry_save_catalog_crt_factoring_bqm,
  carry_save_catalog_crt_witness,
  coefficient_two_ported_serial_factoring_bqm,
  coefficient_two_serial_witness,
)
from scripts.analyze_dwave_crt_factoring import _build, _logical_metrics
from scripts.analyze_dwave_single_leaf_factoring import (
  _ideal_graph, best_coupler_sign_gauge, single_leaf_factoring_bqm, witness_sample,
)
from scripts.optimize_dwave_chain_preflight import cut_obligations, optimize_chain_weights


def verify_witness(bqm, witness):
  if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
    raise ValueError("expected a complete zero-energy factor witness")


def models():
  left, right, _, compact, _ = _build(
    24, 0xC0DEC0DE, 4, factor_ports=True, maximum_abs_coefficient=64,
  )
  bits = left.bit_length(), right.bit_length()
  target = left * right
  yield target, "compact CRT", compact, "dwave_crt", (
    "precision_budget_sweep_20261124.json", "factor_ported_24*.json",
  ), (24000, 124004)
  bqm, meta = carry_save_catalog_crt_factoring_bqm(target, *bits, (15, 17, 31, 41, 64))
  verify_witness(bqm, carry_save_catalog_crt_witness(meta, left, right))
  yield target, "carry-save CRT", bqm, "dwave_crt", (
    "carry_save_catalog_signed_24_chain7.json",
  ), (2424002,)
  bqm, meta = coefficient_two_ported_serial_factoring_bqm(target, *bits)
  verify_witness(bqm, coefficient_two_serial_witness(meta, left, right))
  yield target, "coefficient-two schoolbook", bqm, "dwave_single_leaf", (
    "coefficient_two_ported_24bit_z12_seed*.json",
  ), (62000, 63000)
  bqm, meta = single_leaf_factoring_bqm(target, *bits, factor_ports=True)
  verify_witness(bqm, witness_sample(meta, left, right))
  yield target, "ported Wallace", bqm, "dwave_single_leaf", (), (324005, 324001)


def certified_result(spin, embedding, graph, profile):
  unit = embed_bqm(spin, embedding, graph, chain_strength=1.0)
  gauged, flips, _ = best_coupler_sign_gauge(unit, embedding, profile)
  internal, external, obligations = cut_obligations(unit, embedding)
  results = []
  for gauge, model in (("original", unit), ("coupler_gauge", gauged)):
    # Flipping whole chains changes common signs in the two cost vectors,
    # so the cut obligations are unchanged; signed hardware loads are not.
    couplings = {edge: model.get_quadratic(*edge) for edge in external}
    plan = optimize_chain_weights(model, embedding, graph, profile, repair_margin=1,
                                  cut_data=(internal, couplings, obligations))
    for weights in ("certified_uniform", "certified_per_edge"):
      row = plan[weights]
      margin = min(1.0, row["guaranteed_raw_repair_margin"] or 1.0)
      results.append({"gauge": gauge, "weights": weights, "flips": flips if gauge != "original" else [],
                      "chain_cuts": plan["chain_cuts"], **row,
                      "normalized_certified_gap_floor": margin / row["autoscale_divisor"]})
  return max(results, key=lambda row: row["normalized_certified_gap_floor"])


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=6, help="seconds per fresh seed (0 skips)")
  parser.add_argument("--cut-limit", type=int, default=11, choices=range(7, 13))
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not (0 <= args.timeout <= 15):
    parser.error("timeout must be between 0 and 15 seconds")
  graph, profile = _ideal_graph()
  report = {"schema": "cryptoqubo.dwave_matched_margins.v1", "hardware": asdict(profile),
            "sampling_submitted": False, "fresh_trial_timeout": args.timeout,
            "chain_cut_limit": args.cut_limit, "models": []}
  for target, name, bqm, directory, patterns, seeds in models():
    source = nx.Graph()
    source.add_nodes_from(bqm.variables)
    source.add_edges_from(bqm.quadratic)
    if not all(float(c).is_integer() for c in (*bqm.linear.values(), *bqm.quadratic.values())):
      raise ValueError("unit logical gap floor requires integer binary energies")
    spin = bqm.change_vartype(dimod.SPIN, inplace=False)
    model = {"method": name, "target": target, **_logical_metrics(bqm), "trials": []}
    report["models"].append(model)
    seen = set()
    warm_starts = []

    def add(embedding, reference, seed):
      row = {"reference": reference, "seed": seed}
      if embedding and set(embedding) == set(source) and is_valid_embedding(embedding, source, graph):
        signature = frozenset((v, frozenset(chain)) for v, chain in embedding.items())
        if signature in seen:
          return
        seen.add(signature)
        longest = max(map(len, embedding.values()))
        row.update(maximum_chain=longest, physical_qubits=sum(map(len, embedding.values())))
        if longest <= args.cut_limit:
          row.update(status="certified", **certified_result(spin, embedding, graph, profile),
                     embedding=embedding)
        else:
          row["status"] = "valid_over_cut_enumeration_limit"
      else:
        row["status"] = "no_valid_embedding_for_live_graph"
      model["trials"].append(row)

    for pattern in patterns:
      for path in sorted((Path("research_results") / directory).glob(pattern)):
        payload = json.loads(path.read_text(encoding="utf-8"))
        for row in payload.get("records") or [payload.get("record")]:
          if row and row.get("embedding") and row["bits"] == 24 and (row["target"] == target or "schoolbook" in name):
            initial = {key: value for key, value in row["embedding"].items() if key in source}
            warm_starts.append((len(initial), -row["maximum_chain"], initial))
            add(row["embedding"], path.as_posix(), row["seed"])
    if args.timeout > 0:
      initial = max(warm_starts, key=lambda row: row[:2])[2] if warm_starts else {}
      valid_warm_start = set(initial) == set(source) and is_valid_embedding(initial, source, graph)
      for i, seed in enumerate(seeds):
        warm = ({"initial_chains": initial, "skip_initialization": valid_warm_start}
                if i == 0 and initial else {})
        emb = minorminer.find_embedding(source, graph, random_seed=seed, threads=1,
                                       tries=3, timeout=args.timeout, chainlength_patience=20,
                                       **warm)
        add(emb, "warm retry" if warm else "fresh", seed)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for row in model["trials"]:
      print(name, row["seed"], row["status"], row.get("maximum_chain"),
            row.get("normalized_certified_gap_floor"), flush=True)


if __name__ == "__main__":
  main()
