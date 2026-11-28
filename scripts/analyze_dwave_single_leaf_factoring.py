#!/usr/bin/env python3
"""Build and minor-embed complete one-leaf factoring QUBOs.

Unlike ``analyze_dwave_mobius_embeddings.py``, this script embeds a complete
factorization Hamiltonian.  The two factor words are bounded binary words;
their partial products are reduced with a Wallace-style carry-save network,
and a final ripple relation fixes the product to ``N``.  Equivalently this is
one congruence leaf modulo ``2**r`` with ``r = pbits + qbits``.  Since every
candidate product is strictly below ``2**r``, the congruence is integer
equality and no range alias is possible.

The script performs no QPU sampling.  It can use either an ideal Zephyr-12
graph or a Solver-API working graph, and writes every logical and embedding
metric needed by the annealer preflight manuscript.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
import random
import statistics
import sys
import time
from typing import Any, Hashable, Iterable

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
from dwave.embedding.chain_strength import uniform_torque_compensation
from dwave.graphs import zephyr_graph
import minorminer
import networkx as nx
from sympy import nextprime

from sat_qubo.block_multiplication_qubo import (
  carry_save_karatsuba_factoring_bqm,
  carry_save_karatsuba_witness,
)


Variable = Hashable


@dataclass(frozen=True)
class HardwareProfile:
  name: str
  topology: str
  nodes: int
  edges: int
  maximum_degree: int
  h_range: tuple[float, float]
  j_range: tuple[float, float]
  extended_j_range: tuple[float, float] | None
  per_qubit_coupling_range: tuple[float, float] | None
  source: str
  per_group_coupling_range: tuple[float, float] | None = None


def _pair(value: Any, fallback: tuple[float, float]) -> tuple[float, float]:
  if value is None:
    return fallback
  return float(value[0]), float(value[1])


def _ideal_graph() -> tuple[nx.Graph, HardwareProfile]:
  graph = zephyr_graph(12)
  return graph, HardwareProfile(
    name="ideal_zephyr12",
    topology="zephyr",
    nodes=graph.number_of_nodes(),
    edges=graph.number_of_edges(),
    maximum_degree=max(dict(graph.degree()).values()),
    h_range=(-6.0, 6.0),
    j_range=(-1.0, 1.0),
    extended_j_range=(-2.0, 1.0),
    per_qubit_coupling_range=None,
    source="ideal topology; nominal Advantage2 ranges",
    per_group_coupling_range=(-13.0, 10.0),
  )


def _actual_qpu_graph(
    solver_name: str | None,
) -> tuple[nx.Graph, HardwareProfile]:
  from dwave.cloud import Client

  with Client.from_config(client="qpu") as client:
    filters = {"name": solver_name} if solver_name else {}
    solvers = client.get_solvers(**filters)
    if not solvers:
      raise RuntimeError("no matching online QPU solver is available")
    solver = max(
      solvers,
      key=lambda item: (
        max((len(item.adjacency[node]) for node in item.nodes), default=0),
        len(item.edges),
        len(item.nodes),
      ),
    )
    graph = nx.Graph()
    graph.add_nodes_from(solver.nodes)
    graph.add_edges_from(solver.edges)
    properties = solver.properties
    topology = properties.get("topology", {})
    if topology.get("type") == "zephyr":
      graph.graph.update(family="zephyr", rows=int(topology["shape"][0]))
    extended = properties.get("extended_j_range")
    coupling = properties.get("per_qubit_coupling_range")
    group = properties.get("per_group_coupling_range")
    return graph, HardwareProfile(
      name=solver.id,
      topology=topology.get("type", "unknown"),
      nodes=graph.number_of_nodes(),
      edges=graph.number_of_edges(),
      maximum_degree=max(dict(graph.degree()).values(), default=0),
      h_range=_pair(properties.get("h_range"), (-4.0, 4.0)),
      j_range=_pair(properties.get("j_range"), (-1.0, 1.0)),
      extended_j_range=(
        _pair(extended, (-2.0, 1.0)) if extended is not None else None
      ),
      per_qubit_coupling_range=(
        _pair(coupling, (-math.inf, math.inf))
        if coupling is not None else None
      ),
      source="D-Wave Solver API working graph",
      per_group_coupling_range=(tuple(map(float, group)) if group else None),
    )


def embedded_ising_scale(
    physical: dimod.BinaryQuadraticModel,
    target_graph: nx.Graph,
    profile: HardwareProfile,
) -> dict[str, Any]:
  """Score the programmed Ising model, including chain couplings, pre-sampling."""
  if physical.vartype != dimod.SPIN:
    raise ValueError("physical model must be Ising")

  def extrema(values):
    low = high = 0.0
    for value in values:
      low, high = min(low, value), max(high, value)
    return low, high

  def required(bounds, limits):
    return max(bounds[0] / limits[0], bounds[1] / limits[1])

  h = extrema(physical.linear.values())
  j = extrema(physical.quadratic.values())
  factors = {
    "fields": required(h, profile.h_range),
    "couplers": required(j, profile.extended_j_range or profile.j_range),
  }
  if profile.per_group_coupling_range is not None:
    from dwave.system.coupling_groups import coupling_groups

    if target_graph.graph.get("family") != "zephyr":
      raise ValueError("coupling groups require the Zephyr working graph")
    # Keep the original labels and geometry, even on a defective working graph.
    supported = target_graph.subgraph(physical.variables)
    totals = (
      sum(physical.get_quadratic(u, v, default=0.0) for u, v in edges)
      for edges in coupling_groups(supported)
    )
    factors["coupling_groups"] = required(
      extrema(totals), profile.per_group_coupling_range
    )
  elif profile.per_qubit_coupling_range is not None:
    totals = (sum(neighbors.values()) for neighbors in physical.adj.values())
    factors["qubit_totals"] = required(
      extrema(totals), profile.per_qubit_coupling_range
    )

  limiting = max(factors, key=factors.__getitem__)
  divisor = factors[limiting] or 1.0
  return {
    "embedded_maximum_abs_h": max(map(abs, h)),
    "embedded_maximum_abs_j": max(map(abs, j)),
    "embedded_h_extrema": h,
    "embedded_j_extrema": j,
    "autoscale_divisor": divisor,
    "autoscale_factors": factors,
    "autoscale_limiting_term": limiting if any(factors.values()) else None,
    "normalized_energy_per_logical_unit": 1.0 / divisor,
    "required_hardware_downscale": max(1.0, divisor),
  }


def best_coupler_sign_gauge(physical, embedding, profile):
  """Minimize the individual-coupler divisor over chain-preserving gauges.

  Does not optimize fields or aggregate coupling limits. Above a trial
  divisor's tighter |J| limit, a coupler has a forced sign. The first
  inconsistent parity cycle, scanned in decreasing threshold order, gives
  the exact additional lower bound and leaves a gauge for the optimum.
  """
  if physical.vartype != dimod.SPIN:
    raise ValueError("physical model must be Ising")
  low, high = profile.extended_j_range or profile.j_range
  prefer_negative = -low >= high
  tight, loose = sorted((-low, high))
  owner = {qubit: variable for variable, chain in embedding.items() for qubit in chain}
  parent = {variable: variable for variable in embedding}
  parity = dict.fromkeys(parent, 0)
  size = dict.fromkeys(parent, 1)

  def find(node):
    if parent[node] != node:
      root, flip = find(parent[node])
      parent[node] = root
      parity[node] ^= flip
    return parent[node], parity[node]

  constraints = []
  lower = 0.0
  for (u, v), value in physical.quadratic.items():
    a, b = owner[u], owner[v]
    if a == b:
      lower = max(lower, value / (low if value < 0 else high))
    elif value:
      lower = max(lower, abs(value) / loose)
      constraints.append((abs(value) / tight, a, b, (value < 0) != prefer_negative))

  for threshold, a, b, flip in sorted(constraints, key=lambda c: -c[0]):
    if threshold <= lower:
      break
    ra, pa = find(a)
    rb, pb = find(b)
    if ra == rb:
      if (pa ^ pb) != flip:
        lower = threshold
        break
      continue
    if size[ra] < size[rb]:
      ra, rb = rb, ra
    parent[rb] = ra
    parity[rb] = pa ^ pb ^ flip
    size[ra] += size[rb]

  flipped = [var for var in parent if find(var)[1]]
  transformed = physical.copy()
  for variable in flipped:
    for qubit in embedding[variable]:
      transformed.flip_variable(qubit)
  return transformed, flipped, lower


def deterministic_prime_pair(bits: int, seed: int) -> tuple[int, int]:
  """Return balanced exact-width primes whose product has ``bits`` bits."""
  rng = random.Random((seed << 16) ^ bits)
  left_bits = (bits + 1) // 2
  right_bits = bits // 2
  while True:
    left = int(nextprime(
      rng.getrandbits(left_bits - 1) | (1 << (left_bits - 1)) | 1
    ))
    right = int(nextprime(
      rng.getrandbits(right_bits - 1) | (1 << (right_bits - 1)) | 1
    ))
    if (
        left.bit_length() == left_bits
        and right.bit_length() == right_bits
        and (left * right).bit_length() == bits
    ):
      return left, right


class QuboBuilder:
  def __init__(self) -> None:
    self.linear: dict[Variable, float] = {}
    self.quadratic: dict[tuple[Variable, Variable], float] = {}
    self.offset = 0.0
    self.serial = 0
    self.operations: list[tuple[Any, ...]] = []

  def auxiliary(self, prefix: str) -> str:
    value = f"{prefix}{self.serial}"
    self.serial += 1
    return value

  def add_linear(self, variable: Variable, bias: float) -> None:
    self.linear[variable] = self.linear.get(variable, 0.0) + bias

  def add_quadratic(
      self, first: Variable, second: Variable, bias: float
  ) -> None:
    if first == second:
      self.add_linear(first, bias)
      return
    key = tuple(sorted((first, second), key=str))
    self.quadratic[key] = self.quadratic.get(key, 0.0) + bias

  def square(
      self, terms: Iterable[tuple[Variable, int]], constant: int = 0
  ) -> None:
    combined: dict[Variable, int] = {}
    for variable, coefficient in terms:
      combined[variable] = combined.get(variable, 0) + coefficient
    combined = {key: value for key, value in combined.items() if value}
    self.offset += constant * constant
    items = list(combined.items())
    for variable, coefficient in items:
      self.add_linear(
        variable, coefficient * coefficient + 2 * constant * coefficient
      )
    for index, (first, first_coefficient) in enumerate(items):
      for second, second_coefficient in items[index + 1:]:
        self.add_quadratic(
          first, second, 2 * first_coefficient * second_coefficient
        )

  def fixed_one(self, variable: Variable) -> None:
    self.offset += 1
    self.add_linear(variable, -1)

  def logical_and(
      self, first: Variable, second: Variable, output: Variable
  ) -> None:
    # xy - 2xz - 2yz + 3z is nonnegative and vanishes iff z=xy.
    self.add_quadratic(first, second, 1)
    self.add_quadratic(first, output, -2)
    self.add_quadratic(second, output, -2)
    self.add_linear(output, 3)
    self.operations.append(("and", first, second, output))

  def full_adder(
      self, inputs: tuple[Variable, ...], target_bit: int | None = None
  ) -> tuple[Variable | None, Variable]:
    """Add up to three bits; expose sum unless it is a fixed target bit."""
    if not 1 <= len(inputs) <= 3:
      raise ValueError("a full-adder needs one to three inputs")
    carry = self.auxiliary("c")
    if target_bit is None:
      summation = self.auxiliary("s")
      self.square(
        [(variable, 1) for variable in inputs]
        + [(summation, -1), (carry, -2)]
      )
      self.operations.append(("adder", inputs, summation, carry))
      return summation, carry
    self.square(
      [(variable, 1) for variable in inputs] + [(carry, -2)],
      -target_bit,
    )
    self.operations.append(("target_adder", inputs, target_bit, carry))
    return None, carry

  def bqm(self) -> dimod.BinaryQuadraticModel:
    return dimod.BinaryQuadraticModel(
      {key: value for key, value in self.linear.items() if value},
      {key: value for key, value in self.quadratic.items() if value},
      self.offset,
      dimod.BINARY,
    )


def single_leaf_factoring_bqm(
    target: int, left_bits: int, right_bits: int, *, factor_ports: bool = False,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile ``P*Q=target`` as one alias-free leaf modulo ``2**r``."""
  if target <= 0 or left_bits < 2 or right_bits < 2:
    raise ValueError("positive target and factor widths >= 2 required")
  exponent = left_bits + right_bits
  if target >= 1 << exponent:
    raise ValueError("target does not fit below the one-leaf modulus")
  builder = QuboBuilder()
  left = tuple(f"p{bit}" for bit in range(left_bits))
  right = tuple(f"q{bit}" for bit in range(right_bits))
  # Odd, exact-width factors remove even and leading-zero aliases without
  # using knowledge of either factor value.
  for variable in (left[0], right[0], left[-1], right[-1]):
    builder.fixed_one(variable)

  def port_paths(
      variables: tuple[Variable, ...], uses: int, prefix: str,
  ) -> tuple[tuple[Variable, ...], ...]:
    paths = []
    for bit, original in enumerate(variables):
      path = [original]
      if factor_ports:
        for use in range(1, uses):
          port = builder.auxiliary(f"{prefix}{bit}p")
          builder.square(((path[-1], 1), (port, -1)))
          builder.operations.append(("copy", original, port))
          path.append(port)
      else:
        path.extend([original] * (uses - 1))
      paths.append(tuple(path))
    return tuple(paths)

  left_ports = port_paths(left, right_bits, "lp")
  right_ports = port_paths(right, left_bits, "rp")

  columns: list[list[Variable]] = [
    [] for _ in range(exponent + 1)
  ]
  partials: list[tuple[Variable, ...]] = []
  for left_index, _left_variable in enumerate(left):
    row = []
    for right_index, _right_variable in enumerate(right):
      product = builder.auxiliary("z")
      builder.logical_and(
        left_ports[left_index][right_index],
        right_ports[right_index][left_index],
        product,
      )
      columns[left_index + right_index].append(product)
      row.append(product)
    partials.append(tuple(row))

  # Carry-save reduction: each tile replaces three bits in one column by a
  # sum bit in that column and a carry in the next.
  for column in range(exponent):
    while len(columns[column]) > 2:
      inputs = tuple(columns[column].pop() for _ in range(3))
      summation, carry = builder.full_adder(inputs)
      assert summation is not None
      columns[column].append(summation)
      columns[column + 1].append(carry)

  # Final two-row ripple addition, with the output bits fixed directly to N.
  ripple: Variable | None = None
  for column in range(exponent):
    inputs = list(columns[column])
    if ripple is not None:
      inputs.append(ripple)
    bit = (target >> column) & 1
    if not inputs:
      if bit:
        raise AssertionError("empty product column cannot equal one")
      ripple = None
      continue
    if len(inputs) > 3:
      raise AssertionError("carry-save reduction left too many row bits")
    _, ripple = builder.full_adder(tuple(inputs), bit)
  if ripple is not None:
    # No candidate product reaches 2**exponent.
    builder.add_linear(ripple, 1)

  bqm = builder.bqm()
  metadata = {
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "modulus_exponent": exponent,
    "modulus": 1 << exponent,
    "left_radix": [1 << bit for bit in range(left_bits)],
    "right_radix": [1 << bit for bit in range(right_bits)],
    "left_variables": list(left),
    "right_variables": list(right),
    "factor_ports": factor_ports,
    "partial_products": [list(row) for row in partials],
    "operations": builder.operations,
  }
  return bqm, metadata


def witness_sample(
    metadata: dict[str, Any], left_value: int, right_value: int
) -> dict[Variable, int]:
  sample: dict[Variable, int] = {}
  for bit, variable in enumerate(metadata["left_variables"]):
    sample[variable] = (left_value >> bit) & 1
  for bit, variable in enumerate(metadata["right_variables"]):
    sample[variable] = (right_value >> bit) & 1
  for operation in metadata["operations"]:
    if operation[0] == "and":
      _, first, second, output = operation
      sample[output] = sample[first] * sample[second]
    elif operation[0] == "copy":
      _, source, output = operation
      sample[output] = sample[source]
    elif operation[0] == "adder":
      _, inputs, summation, carry = operation
      value = sum(sample[item] for item in inputs)
      sample[summation] = value & 1
      sample[carry] = value >> 1
    elif operation[0] == "target_adder":
      _, inputs, target_bit, carry = operation
      value = sum(sample[item] for item in inputs)
      if (value & 1) != target_bit:
        raise AssertionError("witness does not match fixed product bit")
      sample[carry] = value >> 1
    else:
      raise AssertionError(f"unknown operation {operation[0]!r}")
  return sample


def _percentile(values: list[int], fraction: float) -> float:
  ordered = sorted(values)
  if not ordered:
    return 0.0
  position = fraction * (len(ordered) - 1)
  low, high = math.floor(position), math.ceil(position)
  if low == high:
    return float(ordered[low])
  return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def _logical_metrics(bqm: dimod.BinaryQuadraticModel) -> dict[str, Any]:
  graph = nx.Graph()
  graph.add_nodes_from(bqm.variables)
  graph.add_edges_from(bqm.quadratic)
  degree = dict(graph.degree())
  return {
    "logical_variables": int(len(bqm.variables)),
    "linear_nnz": int(sum(value != 0 for value in bqm.linear.values())),
    "quadratic_nnz": int(sum(value != 0 for value in bqm.quadratic.values())),
    "nnz": int(
      sum(value != 0 for value in bqm.linear.values())
      + sum(value != 0 for value in bqm.quadratic.values())
    ),
    "maximum_abs_h": float(max(map(abs, bqm.linear.values()), default=0.0)),
    "maximum_abs_j": float(max(map(abs, bqm.quadratic.values()), default=0.0)),
    "maximum_degree": int(max(degree.values(), default=0)),
  }


def _embed_record(
    bits: int,
    left: int,
    right: int,
    bqm: dimod.BinaryQuadraticModel,
    metadata: dict[str, Any],
    target_graph: nx.Graph,
    profile: HardwareProfile,
    seed: int,
    timeout: int,
    threads: int,
    tries: int,
) -> dict[str, Any]:
  source = nx.Graph()
  source.add_nodes_from(bqm.variables)
  source.add_edges_from(bqm.quadratic)
  started = time.perf_counter()
  embedding, _valid = minorminer.find_embedding(
    source,
    target_graph,
    timeout=timeout,
    tries=tries,
    threads=threads,
    random_seed=seed,
    chainlength_patience=20,
    max_no_improvement=10,
    return_overlap=True,
  )
  elapsed = time.perf_counter() - started
  embedding = dict(embedding)
  valid = is_valid_embedding(embedding, source.edges, target_graph.edges)
  lengths = [len(embedding[node]) for node in source if node in embedding]
  used = {qubit for chain in embedding.values() for qubit in chain}
  record: dict[str, Any] = {
    "bits": bits,
    "left_factor": left,
    "right_factor": right,
    "target": left * right,
    "left_radix": metadata["left_radix"],
    "right_radix": metadata["right_radix"],
    "witness_energy": float(bqm.energy(
      carry_save_karatsuba_witness(metadata, left, right)
      if metadata.get("compiler") == "carry-save-ported-karatsuba"
      else witness_sample(metadata, left, right)
    )),
    **_logical_metrics(bqm),
    "seed": seed,
    "elapsed_seconds": elapsed,
    "valid_embedding": valid,
    "mapped_variables": len(embedding),
    "physical_qubits_used": len(used) if valid else None,
    "mean_chain": statistics.fmean(lengths) if valid and lengths else None,
    "p95_chain": _percentile(lengths, 0.95) if valid else None,
    "maximum_chain": max(lengths) if valid and lengths else None,
    "target_occupancy": (
      len(used) / target_graph.number_of_nodes() if valid else None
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
    record.update({
      "uniform_torque_chain_strength": chain_strength,
      **embedded_ising_scale(physical, target_graph, profile),
    })
  else:
    record.update({
      "uniform_torque_chain_strength": None,
      "embedded_maximum_abs_h": None,
      "embedded_maximum_abs_j": None,
      "required_hardware_downscale": None,
    })
  return record


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-bits", type=int, default=16)
  parser.add_argument("--maximum-bits", type=int, default=30)
  parser.add_argument("--qpu", action="store_true")
  parser.add_argument(
    "--method", choices=("wallace", "karatsuba"), default="wallace"
  )
  parser.add_argument("--factor-ports", action="store_true")
  parser.add_argument("--basecase", type=int, default=6)
  parser.add_argument("--solver")
  parser.add_argument("--seeds", type=int, default=2)
  parser.add_argument("--seed-base", type=int, default=1)
  parser.add_argument("--embedding-seed-base", type=int, default=0)
  parser.add_argument(
    "--maximum-chain-target", type=int,
    help="continue valid portfolio trials until this chain target is met",
  )
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--tries", type=int, default=1)
  parser.add_argument(
    "--output", type=Path,
    default=Path(
      "research_results/dwave_single_leaf/embedding_report.json"
    ),
  )
  args = parser.parse_args()
  if not 4 <= args.minimum_bits <= args.maximum_bits:
    parser.error("require 4 <= minimum <= maximum")
  target_graph, profile = (
    _actual_qpu_graph(args.solver) if args.qpu else _ideal_graph()
  )
  payload: dict[str, Any] = {
    "schema": "cryptoqubo.complete_single_dyadic_leaf_embedding.v1",
    "sampling_submitted": False,
    "hardware": asdict(profile),
    "parameters": vars(args) | {"output": str(args.output)},
    "records": [],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  for bits in range(args.minimum_bits, args.maximum_bits + 1):
    left, right = deterministic_prime_pair(bits, args.seed_base)
    if args.method == "karatsuba":
      bqm, metadata = carry_save_karatsuba_factoring_bqm(
        left * right, left.bit_length(), right.bit_length(),
        basecase=args.basecase,
      )
    else:
      bqm, metadata = single_leaf_factoring_bqm(
        left * right, left.bit_length(), right.bit_length(),
        factor_ports=args.factor_ports,
      )
    found = False
    for trial in range(args.seeds):
      record = _embed_record(
        bits, left, right, bqm, metadata, target_graph, profile,
        args.embedding_seed_base + bits * 1000 + trial,
        args.timeout, args.threads, args.tries,
      )
      payload["records"].append(record)
      args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
      print(json.dumps({key: record[key] for key in (
        "bits", "logical_variables", "nnz", "maximum_abs_h",
        "maximum_abs_j", "valid_embedding", "physical_qubits_used",
        "mean_chain", "p95_chain", "maximum_chain",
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
