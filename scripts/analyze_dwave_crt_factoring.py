#!/usr/bin/env python3
"""Build and minor-embed complete CRT factoring QUBOs without QPU sampling."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
import math
from pathlib import Path
import statistics
import sys
import time
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
from dwave.embedding.chain_strength import uniform_torque_compensation
import minorminer
import networkx as nx

from sat_qubo.block_multiplication_qubo import (
  carry_save_catalog_crt_factoring_bqm,
  carry_save_catalog_crt_witness,
  carry_save_crt_factoring_bqm,
  carry_save_crt_witness,
)

from scripts.analyze_dwave_single_leaf_factoring import (
  HardwareProfile,
  _actual_qpu_graph,
  _ideal_graph,
  _percentile,
  embedded_ising_scale,
)
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from sat_qubo.factoring_qubo import (
  check_bqm,
  get_crt_factoring_qubo,
  get_covering_primes,
  load_num,
)


def _dimod_bqm(
    sparse: dict[tuple[Any, Any], int | float], constant: int | float
) -> dimod.BinaryQuadraticModel:
  linear: dict[Any, float] = {}
  quadratic: dict[tuple[Any, Any], float] = {}
  for (first, second), value in sparse.items():
    if not value:
      continue
    if first == second:
      linear[first] = linear.get(first, 0.0) + float(value)
    else:
      quadratic[first, second] = (
        quadratic.get((first, second), 0.0) + float(value)
      )
  return dimod.BinaryQuadraticModel(
    linear, quadratic, float(constant), dimod.BINARY
  )


def _logical_metrics(bqm: dimod.BinaryQuadraticModel) -> dict[str, Any]:
  graph = nx.Graph()
  graph.add_nodes_from(bqm.variables)
  graph.add_edges_from(bqm.quadratic)
  degrees = dict(graph.degree())
  return {
    "logical_variables": len(bqm.variables),
    "logical_couplers": len(bqm.quadratic),
    "logical_linear_nonzeros": sum(
      1 for value in bqm.linear.values() if value
    ),
    "logical_total_nonzeros": (
      len(bqm.quadratic)
      + sum(1 for value in bqm.linear.values() if value)
    ),
    "logical_maximum_degree": max(degrees.values(), default=0),
    "maximum_abs_h": max(map(abs, bqm.linear.values()), default=0.0),
    "maximum_abs_j": max(map(abs, bqm.quadratic.values()), default=0.0),
  }


def _build(
    bits: int, seed: int, blocksize: int, *, factor_ports: bool = False,
    maximum_abs_coefficient: int | None = None,
    carry_save_catalog_adapters: bool = False,
    carry_save_crt: bool = False,
    explicit_moduli: tuple[int, ...] | None = None,
):
  left, right = deterministic_prime_pair(bits, seed)
  maximum_product = (
    ((1 << left.bit_length()) - 1)
    * ((1 << right.bit_length()) - 1)
    + 1
  )
  moduli = list(explicit_moduli) if explicit_moduli else get_covering_primes(
      maximum_product,
      target=left * right,
      factor_bits=(left.bit_length(), right.bit_length()),
      fallback_blocksize=blocksize,
      maximum_abs_coefficient=maximum_abs_coefficient,
    )
  if carry_save_crt:
    bqm, metadata = carry_save_crt_factoring_bqm(
      left * right, left.bit_length(), right.bit_length(), tuple(moduli)
    )
    witness = carry_save_crt_witness(metadata, left, right)
    if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
      raise AssertionError("fully carry-save CRT witness failed")
    if (
        maximum_abs_coefficient is not None
        and max(
          max(map(abs, bqm.linear.values()), default=0),
          max(map(abs, bqm.quadratic.values()), default=0),
        ) > maximum_abs_coefficient
    ):
      raise RuntimeError("assembled fully carry-save CRT exceeds bias bound")
    return left, right, moduli, bqm, len(bqm.variables)
  if carry_save_catalog_adapters:
    bqm, metadata = carry_save_catalog_crt_factoring_bqm(
      left * right, left.bit_length(), right.bit_length(),
      tuple(moduli),
    )
    witness = carry_save_catalog_crt_witness(metadata, left, right)
    if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
      raise AssertionError("carry-save catalog CRT witness failed")
    if (
        maximum_abs_coefficient is not None
        and max(
          max(map(abs, bqm.linear.values()), default=0),
          max(map(abs, bqm.quadratic.values()), default=0),
        ) > maximum_abs_coefficient
    ):
      raise RuntimeError("assembled carry-save catalog CRT exceeds bias bound")
    return left, right, moduli, bqm, len(bqm.variables)
  pvars, qvars, _relations, sparse, constant, submap, subidx = (
    get_crt_factoring_qubo(
      left, right, fallback_blocksize=blocksize,
      factor_ports=factor_ports,
      maximum_abs_coefficient=maximum_abs_coefficient,
    )
  )
  check_bqm(
    {**load_num(pvars, left), **load_num(qvars, right)},
    sparse,
    constant,
    submap,
  )
  return left, right, moduli, _dimod_bqm(sparse, constant), subidx


def _record(
    bits: int,
    left: int,
    right: int,
    moduli: Any,
    bqm: dimod.BinaryQuadraticModel,
    substitution_index: int,
    target_graph: nx.Graph,
    profile: HardwareProfile,
    *,
    seed: int,
    timeout: int,
    threads: int,
    tries: int,
    chainlength_patience: int,
    max_no_improvement: int,
    initial_chains: dict[str, list[int]] | None = None,
) -> dict[str, Any]:
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  started = time.perf_counter()
  parameters: dict[str, Any] = {
    "timeout": timeout,
    "tries": tries,
    "threads": threads,
    "random_seed": seed,
    "chainlength_patience": chainlength_patience,
    "max_no_improvement": max_no_improvement,
    "return_overlap": True,
  }
  if initial_chains:
    filtered_chains = {
      variable: chain for variable, chain in initial_chains.items()
      if variable in source
    }
    parameters.update({
      "initial_chains": filtered_chains,
      "skip_initialization": (
        set(filtered_chains) == set(source)
        and is_valid_embedding(filtered_chains, source, target_graph)
      ),
    })
  embedding, prevalid = minorminer.find_embedding(
    source, target_graph, **parameters
  )
  elapsed = time.perf_counter() - started
  embedding = dict(embedding)
  valid = set(embedding) == set(source) and is_valid_embedding(
    embedding, source, target_graph
  )
  lengths = [len(embedding[node]) for node in source if node in embedding]
  used = {qubit for chain in embedding.values() for qubit in chain}
  result: dict[str, Any] = {
    "bits": bits,
    "left_factor": left,
    "right_factor": right,
    "target": left * right,
    "factor_bits": [left.bit_length(), right.bit_length()],
    "moduli": list(moduli),
    "substitution_index": substitution_index,
    "witness_verified": True,
    **_logical_metrics(bqm),
    "seed": seed,
    "elapsed_seconds": elapsed,
    "minorminer_valid": bool(prevalid),
    "valid_embedding": valid,
    "mapped_variables": len(embedding),
    "physical_qubits_used": len(used) if valid else None,
    "mean_chain": statistics.fmean(lengths) if valid and lengths else None,
    "p95_chain": _percentile(lengths, 0.95) if valid else None,
    "maximum_chain": max(lengths) if valid and lengths else None,
    "embedding": (
      {str(variable): list(chain) for variable, chain in embedding.items()}
      if valid else None
    ),
  }
  if valid:
    spin = bqm.change_vartype(dimod.SPIN, inplace=False)
    chain_strength = float(uniform_torque_compensation(
      spin, embedding=embedding
    ))
    physical = embed_bqm(
      spin, embedding, target_graph, chain_strength=chain_strength
    )
    result.update({
      "uniform_torque_chain_strength": chain_strength,
      **embedded_ising_scale(physical, target_graph, profile),
    })
  else:
    result.update({
      "uniform_torque_chain_strength": None,
      "embedded_maximum_abs_h": None,
      "embedded_maximum_abs_j": None,
      "required_hardware_downscale": None,
    })
  return result


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-bits", type=int, default=24)
  parser.add_argument("--maximum-bits", type=int, default=36)
  parser.add_argument("--step", type=int, default=2)
  parser.add_argument("--blocksize", type=int, default=4)
  parser.add_argument(
    "--moduli", nargs="+", type=int,
    help="explicit CRT moduli for a one-width reproducibility/embedding run",
  )
  parser.add_argument(
    "--factor-ports", action="store_true",
    help="give every CRT leaf a bounded-degree copy of each factor bit",
  )
  parser.add_argument(
    "--carry-save-catalog-adapters", action="store_true",
    help="retain compact catalog leaves but replace dense radix adapters",
  )
  parser.add_argument(
    "--carry-save-crt", action="store_true",
    help="replace all CRT weighted equalities by ported carry-save networks",
  )
  parser.add_argument(
    "--maximum-abs-coefficient", type=int, default=64,
    help="exclude CRT leaf blocks whose logical coefficients exceed this",
  )
  parser.add_argument("--qpu", action="store_true")
  parser.add_argument("--solver")
  parser.add_argument("--seed", type=int, default=0xC0DEC0DE)
  parser.add_argument("--embedding-seeds", type=int, default=2)
  parser.add_argument("--embedding-seed-base", type=int, default=0)
  parser.add_argument(
    "--maximum-chain-target", type=int,
    help="continue valid portfolio trials until this chain target is met",
  )
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--tries", type=int, default=10)
  parser.add_argument("--chainlength-patience", type=int, default=30)
  parser.add_argument("--max-no-improvement", type=int, default=15)
  parser.add_argument(
    "--initial-embedding-report", type=Path,
    help="warm-start chain-length reduction from the best valid report row",
  )
  parser.add_argument(
    "--output", type=Path,
    default=Path("research_results/dwave_crt/embedding_report.json"),
  )
  args = parser.parse_args()
  if not 4 <= args.minimum_bits <= args.maximum_bits:
    parser.error("require 4 <= minimum <= maximum")
  if args.moduli and args.minimum_bits != args.maximum_bits:
    parser.error("--moduli requires a single target width")
  if args.carry_save_crt and args.carry_save_catalog_adapters:
    parser.error("choose either full or catalog-only carry-save CRT")
  target_graph, profile = (
    _actual_qpu_graph(args.solver) if args.qpu else _ideal_graph()
  )
  payload = {
    "schema": "cryptoqubo.complete_crt_factoring_embedding.v1",
    "sampling_submitted": False,
    "hardware": asdict(profile),
    "parameters": vars(args) | {
      "output": str(args.output),
      "initial_embedding_report": (
        str(args.initial_embedding_report)
        if args.initial_embedding_report else None
      ),
    },
    "records": [],
  }
  initial_by_bits: dict[int, dict[str, list[int]]] = {}
  if args.initial_embedding_report:
    initial_payload = json.loads(
      args.initial_embedding_report.read_text(encoding="utf-8")
    )
    for record in initial_payload.get("records", ()):
      if not record.get("valid_embedding") or not record.get("embedding"):
        continue
      bits = int(record["bits"])
      current = initial_by_bits.get(bits)
      if current is None or max(map(len, record["embedding"].values())) < max(
          map(len, current.values())
      ):
        initial_by_bits[bits] = record["embedding"]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  for bits in range(args.minimum_bits, args.maximum_bits + 1, args.step):
    left, right, moduli, bqm, subidx = _build(
      bits, args.seed, args.blocksize, factor_ports=args.factor_ports,
      maximum_abs_coefficient=args.maximum_abs_coefficient,
      carry_save_catalog_adapters=args.carry_save_catalog_adapters,
      carry_save_crt=args.carry_save_crt,
      explicit_moduli=tuple(args.moduli) if args.moduli else None,
    )
    found = False
    for trial in range(args.embedding_seeds):
      record = _record(
        bits, left, right, moduli, bqm, subidx, target_graph, profile,
        seed=args.embedding_seed_base + bits * 1000 + trial,
        timeout=args.timeout,
        threads=args.threads,
        tries=args.tries,
        chainlength_patience=args.chainlength_patience,
        max_no_improvement=args.max_no_improvement,
        initial_chains=initial_by_bits.get(bits),
      )
      payload["records"].append(record)
      args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
      print(json.dumps({key: record[key] for key in (
        "bits", "logical_variables", "logical_couplers",
        "maximum_abs_h", "maximum_abs_j", "valid_embedding",
        "physical_qubits_used", "mean_chain", "p95_chain",
        "maximum_chain", "required_hardware_downscale",
      )}), flush=True)
      if (
          record["valid_embedding"]
          and (
            args.maximum_chain_target is None
            or record["maximum_chain"] <= args.maximum_chain_target
          )
      ):
        found = True
        break
    if not found:
      break
  print(json.dumps({
    "output": str(args.output),
    "records": len(payload["records"]),
    "sampling_submitted": False,
  }))


if __name__ == "__main__":
  main()
