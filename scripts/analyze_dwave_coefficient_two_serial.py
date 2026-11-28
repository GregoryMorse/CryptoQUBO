#!/usr/bin/env python3
"""Build and minor-embed the coefficient-two serial factoring compiler.

No QPU samples are submitted.  Each row is generated from the universal
duplicated-product/duplicated-carry tile and pinned only by the public target
bits, so the preprocessing never enumerates or searches factor candidates.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import minorminer
import networkx as nx

from sat_qubo.block_multiplication_qubo import (
  coefficient_two_serial_factoring_bqm,
  coefficient_two_serial_witness,
)
from scripts.analyze_dwave_mobius_embeddings import (
  _embedding_record,
  _ideal_graph,
)
from scripts.analyze_dwave_single_leaf_factoring import (
  _actual_qpu_graph,
  deterministic_prime_pair,
)


def analyze(
    bits: int,
    *,
    topology: str,
    timeout: int,
    threads: int,
    tries: int,
    seed: int,
    factor_ports: bool = False,
    target_graph: nx.Graph | None = None,
    hardware_profile: object | None = None,
    improve_timeout: int = 0,
    initial_chains: dict[str, list[int]] | None = None,
) -> tuple[dict, object]:
  left_factor, right_factor = deterministic_prime_pair(bits, seed)
  left_bits = left_factor.bit_length()
  right_bits = right_factor.bit_length()
  target_value = left_factor * right_factor
  bqm, metadata = coefficient_two_serial_factoring_bqm(
    target_value, left_bits, right_bits, factor_ports=factor_ports
  )
  witness = coefficient_two_serial_witness(
    metadata, left_factor, right_factor
  )
  witness_energy = float(bqm.energy(witness))
  if witness_energy != 0:
    raise AssertionError("the constructed factor witness has nonzero energy")
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  if target_graph is None or hardware_profile is None:
    target_graph, hardware_profile = _ideal_graph(topology)
  started = time.perf_counter()
  filtered_initial = {
    variable: list(chain) for variable, chain in (initial_chains or {}).items()
    if variable in source
  }
  search_parameters = {
    "timeout": timeout,
    "tries": tries,
    "threads": threads,
    "random_seed": seed,
    "chainlength_patience": 40,
    "max_no_improvement": 20,
    "return_overlap": True,
  }
  if filtered_initial:
    search_parameters["initial_chains"] = filtered_initial
  embedding, minorminer_valid = minorminer.find_embedding(
    source, target_graph, **search_parameters
  )
  initial_valid = bool(minorminer_valid)
  initial_objective = (
    max((len(chain) for chain in embedding.values()), default=0),
    sum(len(chain) for chain in embedding.values()),
  )
  improvement_attempted = bool(minorminer_valid and improve_timeout > 0)
  improvement_accepted = False
  if improvement_attempted:
    improved, improved_valid = minorminer.find_embedding(
      source,
      target_graph,
      timeout=improve_timeout,
      tries=1,
      threads=threads,
      random_seed=seed + 1_000_000,
      chainlength_patience=100,
      max_no_improvement=100,
      initial_chains=dict(embedding),
      skip_initialization=True,
      return_overlap=True,
    )
    improved_objective = (
      max((len(chain) for chain in improved.values()), default=0),
      sum(len(chain) for chain in improved.values()),
    )
    if improved_valid and improved_objective < initial_objective:
      embedding = improved
      minorminer_valid = True
      improvement_accepted = True
  elapsed = time.perf_counter() - started
  record = _embedding_record(
    bits,
    source,
    bqm,
    target_graph,
    hardware_profile,
    dict(embedding),
    seed,
    elapsed,
  )
  record.update({
    "bits": bits,
    "target": target_value,
    "factors": [left_factor, right_factor],
    "factor_bits": [left_bits, right_bits],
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
    "minorminer_valid_before_isolate_completion": initial_valid,
    "chain_improvement": {
      "attempted": improvement_attempted,
      "accepted": improvement_accepted,
      "timeout": improve_timeout,
      "initial_maximum_chain": initial_objective[0],
      "initial_physical_qubits": initial_objective[1],
    },
    "warm_start_chain_count": len(filtered_initial),
  })
  return record, hardware_profile


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-bits", type=int, default=24)
  parser.add_argument("--maximum-bits", type=int, default=30)
  parser.add_argument(
    "--topology", choices=("zephyr12", "pegasus16"), default="zephyr12"
  )
  parser.add_argument(
    "--qpu", action="store_true",
    help="embed against a Solver-API working graph without submitting samples",
  )
  parser.add_argument("--solver")
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--tries", type=int, default=20)
  parser.add_argument(
    "--seeds", type=int, default=1,
    help="independent minorminer seeds per width",
  )
  parser.add_argument(
    "--target-maximum-chain", type=int,
    help="stop a width's seed portfolio once this chain target is met",
  )
  parser.add_argument(
    "--improve-timeout", type=int, default=0,
    help="seconds of minorminer chain-only improvement after a valid embedding",
  )
  parser.add_argument(
    "--initial-report", type=Path,
    help="warm-start from the best valid embedding in this JSON report",
  )
  parser.add_argument("--seed-base", type=int, default=24000)
  parser.add_argument(
    "--factor-ports", action="store_true",
    help="replace shared factor wires by coefficient-two equality paths",
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/dwave_single_leaf/"
      "coefficient_two_serial_embedding_frontier.json"
    ),
  )
  args = parser.parse_args()
  if not 4 <= args.minimum_bits <= args.maximum_bits:
    parser.error("require 4 <= minimum <= maximum")
  if args.seeds < 1:
    parser.error("--seeds must be positive")
  initial_chains = None
  if args.initial_report is not None:
    initial_payload = json.loads(args.initial_report.read_text(encoding="utf-8"))
    initial_records = initial_payload.get("records") or [
      initial_payload.get("record")
    ]
    initial_candidates = [
      record for record in initial_records
      if record and record.get("valid") and record.get("embedding")
    ]
    if not initial_candidates:
      parser.error("--initial-report contains no valid embedding")
    initial_record = min(
      initial_candidates,
      key=lambda record: (
        int(record.get("maximum_chain") or 10**12),
        int(record.get("physical_qubits_used") or 10**12),
      ),
    )
    initial_chains = {
      str(variable): list(chain)
      for variable, chain in initial_record["embedding"].items()
    }
  payload = {
    "schema": "cryptoqubo.coefficient-two-serial-embedding.v1",
    "sampling_submitted": False,
    "scope": (
      "complete exact-width odd fixed-target factoring QUBOs generated "
      "without target-specific synthesis"
    ),
    "parameters": vars(args) | {
      "output": str(args.output),
      "initial_report": (
        str(args.initial_report) if args.initial_report else None
      ),
    },
    "records": [],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  target_graph, profile = (
    _actual_qpu_graph(args.solver)
    if args.qpu else _ideal_graph(args.topology)
  )
  payload["hardware"] = asdict(profile)
  for bits in range(args.minimum_bits, args.maximum_bits + 1):
    for trial in range(args.seeds):
      record, profile = analyze(
        bits,
        topology=args.topology,
        timeout=args.timeout,
        threads=args.threads,
        tries=args.tries,
        seed=args.seed_base + bits + 100_000 * trial,
        factor_ports=args.factor_ports,
        target_graph=target_graph,
        hardware_profile=profile,
        improve_timeout=args.improve_timeout,
        initial_chains=initial_chains,
      )
      payload["records"].append(record)
      args.output.write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
      )
      print(json.dumps({
        key: record.get(key) for key in (
          "bits", "logical_variables", "logical_couplers",
          "logical_max_abs_q", "valid", "physical_qubits_used",
          "mean_chain", "p95_chain", "maximum_chain",
        )
      }), flush=True)
      if (
        args.target_maximum_chain is not None
        and record.get("valid")
        and record.get("maximum_chain") is not None
        and int(record["maximum_chain"]) <= args.target_maximum_chain
      ):
        break


if __name__ == "__main__":
  main()
