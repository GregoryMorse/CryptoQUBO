#!/usr/bin/env python3
"""Offline precision audit of saved, short-chain catalog CRT embeddings."""

from __future__ import annotations

import argparse
import itertools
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

from sat_qubo.block_multiplication_qubo import (
  carry_save_catalog_crt_factoring_bqm,
  carry_save_catalog_crt_witness,
)
from sat_qubo.factoring_qubo import get_check_bqm, get_crt_factoring_qubo, load_num
from scripts.analyze_dwave_crt_factoring import _dimod_bqm, _logical_metrics
from scripts.analyze_dwave_single_leaf_factoring import (
  _ideal_graph,
  best_coupler_sign_gauge,
  embedded_ising_scale,
)


def singleton_deltas(spin, sample):
  return {
    u: -2 * sample[u] * (
      h + sum(j * sample[v] for v, j in spin.adj[u].items())
    )
    for u, h in spin.linear.items()
  }


def logical_neighborhood(spin, sample):
  """Check all one- and two-logical-spin flips at the witness."""
  singles = singleton_deltas(spin, sample)
  counts = {"negative": 0, "zero": 0, "positive": 0}
  positive = float("inf")

  def record(delta):
    nonlocal positive
    if delta > 0:
      positive = min(positive, delta)
      counts["positive"] += 1
    elif delta < 0:
      counts["negative"] += 1
    else:
      counts["zero"] += 1

  for delta in singles.values():
    record(delta)
  for u, v in itertools.combinations(singles, 2):
    # The shared edge was counted twice in the singleton deltas; a double
    # flip leaves that interaction unchanged.
    record(singles[u] + singles[v]
           + 4 * spin.get_quadratic(u, v, default=0) * sample[u] * sample[v])
  return {"flip_counts": counts,
          "minimum_positive_energy": positive if counts["positive"] else None}


def chain_cut_lines(unit_physical, embedding, sample):
  """Energy change intercept and slope for every proper cut of one chain.

  The input model is embedded with chain strength 1. All other chains stay
  fixed at the given chain-consistent witness. Each affected internal edge
  contributes +2 per unit of chain strength; nonchain terms are unchanged.
  """
  singles = singleton_deltas(unit_physical, sample)
  result = []
  for chain in embedding.values():
    members = set(chain)
    if len(members) != len(chain) or len({sample[u] for u in chain}) != 1:
      raise ValueError("expected a simple, aligned chain")
    internal = {
      u: {v for v, j in unit_physical.adj[u].items() if v in members and j}
      for u in chain
    }
    if any(unit_physical.get_quadratic(u, v) != -1
           for u in chain for v in internal[u]):
      raise ValueError("expected unit ferromagnetic chain couplers")
    for size in range(1, len(chain)):
      for subset in itertools.combinations(chain, size):
        chosen = set(subset)
        slope = 2 * sum(len(internal[u] - chosen) for u in subset)
        if not slope:
          raise ValueError("disconnected chain")
        # The singleton cost already included every cut edge once and every
        # internal edge within the flipped subset twice. Undo the latter.
        energy_at_one = sum(singles[u] for u in subset) - 4 * sum(
          v in internal[u] for u, v in itertools.combinations(subset, 2)
        )
        result.append((energy_at_one - slope, slope))
  return result


def rebuild_embedded_model(record, graph, *, carry_save, blocksize, cap):
  left, right = record["left_factor"], record["right_factor"]
  if left * right != record["target"]:
    raise ValueError("inconsistent reference target")
  if carry_save:
    bqm, metadata = carry_save_catalog_crt_factoring_bqm(
      record["target"], *record["factor_bits"], tuple(record["moduli"]),
    )
    binary_witness = carry_save_catalog_crt_witness(metadata, left, right)
  else:
    pvars, qvars, _, sparse, constant, submap, _ = get_crt_factoring_qubo(
      left, right, factor_ports=True, fallback_blocksize=blocksize,
      maximum_abs_coefficient=cap,
    )
    bqm = _dimod_bqm(sparse, constant)
    values = get_check_bqm({**load_num(pvars, left), **load_num(qvars, right)},
                           sparse, constant, submap)
    binary_witness = {u: values[u] for u in bqm.variables}
  if set(bqm.variables) != set(binary_witness) or bqm.energy(binary_witness) != 0:
    raise ValueError("rebuilt model does not reproduce the zero-energy witness")
  metrics = _logical_metrics(bqm)
  if any(val != record[key] for key, val in metrics.items() if key in record):
    raise ValueError("rebuilt model disagrees with saved logical metrics")
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  embedding = record["embedding"]
  if set(embedding) != set(source) or not is_valid_embedding(embedding, source, graph):
    raise ValueError("saved embedding does not embed the rebuilt source")
  if max(map(len, embedding.values())) > 12:
    raise ValueError("chain cut enumeration is limited to chains of length 12")
  spin = bqm.change_vartype(dimod.SPIN, inplace=False)
  logical_sample = {u: 2 * bit - 1 for u, bit in binary_witness.items()}
  return spin, embedding, logical_sample, metrics


def replay(record, graph, profile, *, carry_save, blocksize, cap):
  spin, embedding, logical_sample, metrics = rebuild_embedded_model(
    record, graph, carry_save=carry_save, blocksize=blocksize, cap=cap,
  )
  physical_sample = {v: logical_sample[u] for u, c in embedding.items() for v in c}
  neighborhood = logical_neighborhood(spin, logical_sample)
  if neighborhood["flip_counts"]["negative"]:
    raise ValueError("negative logical excitation around the witness")
  unit = embed_bqm(spin, embedding, graph, chain_strength=1)
  cuts = chain_cut_lines(unit, embedding, physical_sample)
  if not cuts:
    raise ValueError("expected at least one nontrivial chain")
  unit_cut_strength = max(0.0, max((1 - intercept) / slope for intercept, slope in cuts))
  peak_j = max(map(abs, spin.quadratic.values()))
  strengths = {
    "uniform_torque": float(uniform_torque_compensation(spin, embedding=embedding)),
    "half_peak_J": 0.5 * peak_j,
    "peak_J": peak_j,
    "one_and_half_peak_J": 1.5 * peak_j,
    "twice_peak_J": 2 * peak_j,
    "witness_unit_cut_margin": unit_cut_strength,
  }
  rows = {}
  for label, strength in strengths.items():
    physical = embed_bqm(spin, embedding, graph, chain_strength=strength)
    margin = min(intercept + strength * slope for intercept, slope in cuts)
    gauged, _, _ = best_coupler_sign_gauge(physical, embedding, profile)
    rows[label] = {}
    for gauge, model in (("original", physical), ("coupler_gauge", gauged)):
      scale = embedded_ising_scale(model, graph, profile)
      divisor = scale["autoscale_divisor"]
      rows[label][gauge] = {
        "chain_strength": strength, **scale,
        "minimum_chain_cut_energy_at_witness": margin,
        "normalized_chain_cut_energy_at_witness": margin / divisor,
        "normalized_minimum_positive_logical_flip_energy": (
          neighborhood["minimum_positive_energy"] / divisor
          if neighborhood["minimum_positive_energy"] is not None else None
        ),
      }
  return {
    "bits": record["bits"], "target": record["target"], "moduli": record["moduli"],
    **metrics, "maximum_chain": max(map(len, embedding.values())),
    "physical_qubits_used": len(physical_sample),
    "logical_maximum_abs_ising_h": max(map(abs, spin.linear.values())),
    "logical_maximum_abs_ising_j": peak_j,
    "logical_witness_neighborhood": neighborhood, "chain_cuts_checked": len(cuts),
    "zero_cut_margin_strength_at_witness": max(-b / a for b, a in cuts),
    "strength_sweep": rows,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("references", nargs="+", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--only-cap", type=int, help="skip rows from other precision budgets")
  args = parser.parse_args()
  graph, profile = _ideal_graph()
  rows = []
  for path in args.references:
    source = json.loads(path.read_text(encoding="utf-8"))
    if source["hardware"]["name"] != profile.name:
      raise ValueError(f"not an ideal-Zephyr report: {path}")
    parameters = source.get("parameters", {})
    compact_sweep = source["schema"] == "cryptoqubo.crt_precision_sweep.v1"
    carry_save = parameters.get("carry_save_catalog_adapters", False)
    if not (carry_save or compact_sweep or parameters.get("factor_ports")):
      raise ValueError(f"not a supported CRT report: {path}")
    for record in source["records"]:
      cap = record.get("requested_maxQ", parameters.get("maximum_abs_coefficient"))
      if record.get("valid_embedding") and (args.only_cap is None or cap == args.only_cap):
        result = replay(
          record, graph, profile, carry_save=carry_save,
          blocksize=parameters.get("blocksize", 4),
          cap=cap,
        )
        rows.append({"reference": path.as_posix(), "requested_maxQ": cap,
                     "embedding_seed": record["seed"], **result})
  if not rows:
    raise ValueError("no valid saved embeddings to audit")
  args.output.write_text(json.dumps({
    "schema": "cryptoqubo.crt_witness_margins.v1", "sampling_submitted": False,
    "hardware_profile": profile.__dict__,
    "interpretation": "Ideal topology; local witness checks, not a global stability proof or a sampling prediction.",
    "records": rows,
  }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
