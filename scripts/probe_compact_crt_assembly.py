#!/usr/bin/env python3
"""Measure the glue around verified low-coefficient modular CRT leaves.

The modular basis catalog measures the fixed-product leaf itself.  A complete
factoring block must also convert the shared binary factors to the leaf
radices, and coefficients from several blocks accumulate on shared inputs.
This probe keeps those layers separate so a max-|Q| <= 2 leaf is never
mistaken for a max-|Q| <= 2 assembled QUBO.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from functools import reduce
import json
import math
from pathlib import Path
import sys
from typing import Iterable, Mapping

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.crt_tree_multiplication_qubo import (
  build_crt_tree_multiplication_qubo,
)
from sat_qubo.factoring_qubo import (
  _add_crt_modular_constraints,
  get_crt_modulus_cost,
  get_qubo_ilp_mul_mod_n_eq_k,
  get_qubo_metrics,
  var_to_bits,
)
import sat_qubo.factoring_qubo as factoring_qubo
from scripts.generate_qubo_mod_cache import basis_catalog_entries


DEFAULT_CASES = (
  (4, 13 * 13, (2, 3, 5, 11)),
  (5, 29 * 29, (2, 3, 5, 7, 11)),
  (6, 61 * 61, (2, 3, 5, 7, 11, 13)),
  (7, 127 * 127, (2, 3, 5, 7, 11, 13, 17)),
  (8, 251 * 251, (2, 3, 5, 7, 11, 13, 17, 19)),
)

DEFAULT_OVERLAY = (
  ROOT / "research_results" / "fixed_modular_qubo" /
  "basis_pair_catalog" / "qubo_basis_pairs.jsonl"
)


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


@contextmanager
def _catalog_overlay(path: Path | None):
  """Temporarily expose verified research leaves to the legacy assembler."""
  if path is None or not path.exists():
    yield
    return
  # Preserve the production cache choices where they already satisfy the
  # low-Q condition.  The overlay is only for the verified p=17/19 leaves
  # that have not yet landed in that cache; replacing earlier choices would
  # confound prime-count growth with a different adapter radix.
  additions = {
    key: entry for key, entry in basis_catalog_entries(path).items()
    if key[0] >= 17
  }
  soldict = factoring_qubo.get_qubo_ilp_mul_mod_n_eq_k_sols()
  missing = object()
  previous = {key: soldict.get(key, missing) for key in additions}
  soldict.update(additions)
  factoring_qubo._compact_modular_auxiliary_count.cache_clear()
  factoring_qubo.get_crt_modulus_cost.cache_clear()
  try:
    yield
  finally:
    for key, value in previous.items():
      if value is missing:
        soldict.pop(key, None)
      else:
        soldict[key] = value
    factoring_qubo._compact_modular_auxiliary_count.cache_clear()
    factoring_qubo.get_crt_modulus_cost.cache_clear()


def _integer(value) -> int:
  result = int(value)
  if result != value:
    raise ValueError(f"non-integral QUBO coefficient {value!r}")
  return result


def _assembled_metrics(bqm: Mapping, constant, inputs: Iterable) -> dict:
  structural = get_qubo_metrics(bqm, tuple(inputs))
  # The additive offset has no hardware coupling and may always be discarded.
  # Keep it in the artifact for reproducibility, but exclude it from the
  # primitive coefficient range just as get_qubo_metrics does.
  values = [_integer(value) for value in bqm.values() if value]
  nonzero = [abs(value) for value in values if value]
  divisor = reduce(math.gcd, nonzero, 0)
  primitive = [value // max(1, divisor) for value in nonzero]

  degrees = {}
  for (left, right), value in bqm.items():
    if not value or left == right:
      continue
    degrees[left] = degrees.get(left, 0) + 1
    degrees[right] = degrees.get(right, 0) + 1
  variables = max(1, structural["variables"])
  return {
    **structural,
    "constant": _integer(constant),
    "coefficient_gcd": divisor,
    "primitive_max_abs_coefficient": max(primitive, default=0),
    "minimum_nonzero_abs_coefficient": min(nonzero, default=0),
    "maximum_degree": max(degrees.values(), default=0),
    "mean_degree": 2 * structural["quadratic_terms"] / variables,
  }


def _term_class(term: tuple, inputs: set) -> str:
  left, right = term
  if left == right:
    return "input_linear" if left in inputs else "auxiliary_linear"
  count = int(left in inputs) + int(right in inputs)
  return ("input_input" if count == 2 else
          "input_auxiliary" if count == 1 else "auxiliary_auxiliary")


def _coefficient_classes(bqm: Mapping, inputs: Iterable) -> dict:
  input_set = set(inputs)
  grouped = {}
  for term, value in bqm.items():
    if not value:
      continue
    name = _term_class(term, input_set)
    item = grouped.setdefault(name, {"terms": 0, "max_abs_coefficient": 0})
    item["terms"] += 1
    item["max_abs_coefficient"] = max(
      item["max_abs_coefficient"], abs(_integer(value))
    )
  return grouped


def _add_coefficient(bqm: dict, left, right, coefficient: int) -> None:
  term = (left, right) if str(left) <= str(right) else (right, left)
  bqm[term] = bqm.get(term, 0) + int(coefficient)
  if not bqm[term]:
    del bqm[term]


def _localized_input_assembly(
    deltas: Iterable[tuple[int, Mapping]], inputs: Iterable,
    *, topology: str = "chain",
) -> dict:
  """Separate block inputs and join each signal's copies by a tree.

  Every constituent modular block is nonnegative.  Therefore adding
  ``(x_i-x_j)^2`` with unit weight preserves the common zero set; no
  coefficient larger than two is needed to dominate a negative block.

  A balanced topology reduces equality depth, but not the replica count:
  every one of the independent input signals still needs one occurrence in
  every modular block.  Thus both supported topologies use
  ``len(inputs) * (len(deltas)-1)`` replicas and equality edges.
  """
  return _grouped_input_assembly(
    deltas, inputs, group_size=1, topology=topology
  )


def _grouped_input_assembly(
    deltas: Iterable[tuple[int, Mapping]], inputs: Iterable,
    *, group_size: int, topology: str = "balanced",
    group_assignment: Iterable[int] | None = None,
) -> dict:
  """Let one scalar input occurrence serve at most ``group_size`` blocks.

  This spans the complete scalar-sharing trade-off: group size one is full
  localization, while a group containing every block is full sharing.  It
  does not model a joint word/residue computation, which may evade this
  incidence bound by changing the adapter semantics.
  """
  deltas = tuple(deltas)
  inputs = tuple(inputs)
  group_size = int(group_size)
  if group_size < 1:
    raise ValueError("group_size must be positive")
  if topology not in {"chain", "balanced"}:
    raise ValueError(f"unsupported equality topology {topology!r}")
  assignment = tuple(
    block_index // group_size for block_index in range(len(deltas))
  ) if group_assignment is None else tuple(map(int, group_assignment))
  if len(assignment) != len(deltas):
    raise ValueError("group assignment must name every modular block")
  group_ids = sorted(set(assignment))
  if group_ids != list(range(len(group_ids))):
    raise ValueError("group assignment must use dense zero-based identifiers")
  group_count = len(group_ids)
  localized = {}
  instances = {name: [] for name in inputs}
  group_maps = []
  replica_count = 0
  for group_index in range(group_count):
    current = {}
    for name in inputs:
      if group_index == 0:
        current[name] = name
      else:
        current[name] = f"{name}__crt_g{group_index}"
        replica_count += 1
      instances[name].append(current[name])
    group_maps.append(current)
  for block_index, (_modulus, delta) in enumerate(deltas):
    current = group_maps[assignment[block_index]]
    for (left, right), coefficient in delta.items():
      _add_coefficient(
        localized,
        current.get(left, left),
        current.get(right, right),
        _integer(coefficient),
      )

  equality_edges = []
  for name in inputs:
    signal_instances = instances[name]
    for child_index in range(1, len(signal_instances)):
      parent_index = (
        child_index - 1 if topology == "chain"
        else (child_index - 1) // 2
      )
      previous = signal_instances[parent_index]
      following = signal_instances[child_index]
      equality_edges.append((previous, following))
      _add_coefficient(localized, previous, previous, 1)
      _add_coefficient(localized, following, following, 1)
      _add_coefficient(localized, previous, following, -2)

  equality_degrees = {}
  for left, right in equality_edges:
    equality_degrees[left] = equality_degrees.get(left, 0) + 1
    equality_degrees[right] = equality_degrees.get(right, 0) + 1
  equality_depth = (
    max(0, group_count - 1) if topology == "chain"
    else (group_count.bit_length() - 1 if group_count else 0)
  )
  return {
    "bqm": localized,
    "topology": topology,
    "group_size": group_size,
    "groups": group_count,
    "group_assignment": list(assignment),
    "maximum_blocks_per_input_instance": max(
      (assignment.count(group) for group in range(group_count)), default=0
    ),
    "replica_variables": replica_count,
    "equality_terms": len(equality_edges),
    "equality_depth": equality_depth,
    "maximum_equality_degree": max(equality_degrees.values(), default=0),
  }


def _set_partitions(block_count: int, group_count: int):
  """Yield each unlabeled set partition as a restricted-growth string."""
  if block_count < 1 or not 1 <= group_count <= block_count:
    return
  assignment = [0]

  def descend(index: int, maximum: int):
    if index == block_count:
      if maximum + 1 == group_count:
        yield tuple(assignment)
      return
    remaining_after = block_count - index - 1
    for group in range(min(maximum + 1, group_count - 1) + 1):
      following_maximum = max(maximum, group)
      if following_maximum + 1 + remaining_after < group_count:
        continue
      assignment.append(group)
      yield from descend(index + 1, following_maximum)
      assignment.pop()

  yield from descend(1, 0)


def _best_scalar_group_partitions(deltas, inputs, constant) -> dict:
  """Exact finite Pareto scan over all groupings of the controlled blocks."""
  deltas = tuple(deltas)
  inputs = tuple(inputs)
  result = {}
  for group_count in range(1, len(deltas) + 1):
    best_score = None
    best = None
    scanned = 0
    for assignment in _set_partitions(len(deltas), group_count):
      scanned += 1
      grouped = _grouped_input_assembly(
        deltas,
        inputs,
        group_size=max(assignment.count(group) for group in range(group_count)),
        topology="balanced",
        group_assignment=assignment,
      )
      bqm = grouped.pop("bqm")
      metrics = _assembled_metrics(bqm, constant, inputs)
      score = (
        metrics["max_abs_coefficient"],
        metrics["terms"],
        sum(abs(_integer(value)) for value in bqm.values()),
      )
      if best_score is None or score < best_score:
        best_score = score
        best = {
          **grouped,
          **metrics,
          "l1": score[2],
          "partition": [
            [deltas[index][0] for index, value in enumerate(assignment)
             if value == group]
            for group in range(group_count)
          ],
        }
    best["partitions_scanned"] = scanned
    result[str(group_count)] = best
  return result


def _input_distribution_accounting(input_count: int, block_count: int) -> dict:
  """Count the price of local scalar access to independent input signals.

  This is a lower bound for the equality-copy adapter architecture, not for
  every imaginable joint CRT encoding.  If each modular block consumes a
  local scalar occurrence of every independent input bit, there are
  ``input_count * block_count`` block/input incidences.  Reusing the original
  occurrence in one block leaves ``input_count * (block_count-1)`` necessary
  replicas.  Changing the connected equality graph from a chain to a balanced
  tree changes depth and degree only.
  """
  input_count = int(input_count)
  block_count = int(block_count)
  occurrences = input_count * block_count
  replicas = input_count * max(0, block_count - 1)
  return {
    "independent_input_signals": input_count,
    "modular_blocks": block_count,
    "block_input_occurrences": occurrences,
    "minimum_replicas_in_scalar_copy_architecture": replicas,
    "minimum_equality_edges": replicas,
    "independent_distribution_trees": input_count,
    "single_scalar_tree_is_sufficient": input_count <= 1,
    "scope": (
      "lower bound for adapters giving every modular block a local scalar "
      "occurrence of every independent input bit"
    ),
    "grouped_scalar_tradeoff": [
      {
        "group_size": group_size,
        "groups": math.ceil(block_count / group_size),
        "replicas": input_count * (
          math.ceil(block_count / group_size) - 1
        ),
        "input_instances": input_count * math.ceil(
          block_count / group_size
        ),
        "instance_capacity": (
          input_count * math.ceil(block_count / group_size) * group_size
        ),
      }
      for group_size in range(1, block_count + 1)
    ],
  }


def _leaf_metrics(modulus: int, target: int, operand_bits: int) -> dict:
  entry = get_qubo_ilp_mul_mod_n_eq_k(modulus, target, square=False)
  coefficients = tuple(map(int, entry[6]))
  return {
    "modulus": modulus,
    "target": target % modulus,
    "left_variables": int(entry[0]),
    "right_variables": int(entry[1]),
    "auxiliary_variables": len(entry[7]),
    "fits_operand_width": (
      int(entry[0]) <= operand_bits and int(entry[1]) <= operand_bits
    ),
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    "nonzero_coefficients": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
  }


def probe_case(
    operand_bits: int, target: int, moduli: Iterable[int],
    *, scan_partitions: bool = True,
) -> dict:
  bits = int(operand_bits)
  target = int(target)
  moduli = tuple(map(int, moduli))
  maximum_product = ((1 << bits) - 1) ** 2
  coverage_limit = max(maximum_product, target)
  crt_product = math.prod(moduli)
  if crt_product <= coverage_limit:
    raise ValueError(
      f"CRT product {crt_product} does not exceed {coverage_limit}"
    )

  first = [item[0] for item in var_to_bits("p", bits)]
  second = [item[0] for item in var_to_bits("q", bits)]
  binary_weights = [1 << bit for bit in range(bits)]
  leaves = tuple(
    _leaf_metrics(modulus, target, bits) for modulus in moduli
  )
  if not all(leaf["fits_operand_width"] for leaf in leaves):
    raise ValueError("a selected compact leaf does not fit the operand width")

  bqm, constant, submap, substitution_index = {}, 0, {}, 0
  deltas = []
  prefix = []
  for modulus in moduli:
    before = dict(bqm)
    before_constant = constant
    bqm, constant, submap, substitution_index = (
      _add_crt_modular_constraints(
        [(modulus, None)],
        first,
        second,
        target,
        binary_weights,
        binary_weights,
        bqm,
        constant,
        submap,
        substitution_index,
      )
    )
    delta = {
      term: bqm.get(term, 0) - before.get(term, 0)
      for term in set(before) | set(bqm)
      if bqm.get(term, 0) - before.get(term, 0)
    }
    deltas.append((modulus, delta))
    prefix.append({
      "modulus": modulus,
      "delta": _assembled_metrics(
        delta, constant - before_constant, first + second
      ),
      "delta_classes": _coefficient_classes(delta, first + second),
      "cumulative": _assembled_metrics(bqm, constant, first + second),
      "cumulative_classes": _coefficient_classes(bqm, first + second),
    })
  blocks = []
  for leaf in leaves:
    block = get_crt_modulus_cost(
      bits, bits, leaf["modulus"], leaf["target"]
    )
    blocks.append({
      "modulus": leaf["modulus"],
      "target": leaf["target"],
      "variables": int(block["variables"]),
      "auxiliary_variables": int(block["auxiliary_variables"]),
      "quadratic_terms": int(block["quadratic_terms"]),
      "max_abs_coefficient": _integer(block["max_abs_coefficient"]),
    })

  references = {}
  for reduction in ("coordinate", "tree"):
    encoding = build_crt_tree_multiplication_qubo(
      bits, bits, target=target, reduction=reduction
    )
    references[reduction] = {
      "primes": list(encoding.plan.primes),
      "variables": len(encoding.qubo.variables),
      "quadratic_terms": len(encoding.qubo.quadratic),
      "nonzero_terms": encoding.qubo.nonzero_terms,
      "max_abs_coefficient": (
        encoding.qubo.maximum_absolute_coefficient
      ),
    }

  input_set = set(first + second)
  top_terms = sorted(
    ((abs(_integer(value)), term, _integer(value))
     for term, value in bqm.items() if value),
    reverse=True,
  )[:12]
  term_decomposition = []
  for _magnitude, term, coefficient in top_terms:
    term_decomposition.append({
      "term": list(term),
      "class": _term_class(term, input_set),
      "coefficient": coefficient,
      "contributions": [
        {"modulus": modulus, "coefficient": _integer(delta[term])}
        for modulus, delta in deltas if term in delta
      ],
    })

  localized_assemblies = {}
  for topology in ("chain", "balanced"):
    localized = _localized_input_assembly(
      deltas, first + second, topology=topology
    )
    localized_metrics = _assembled_metrics(
      localized.pop("bqm"), constant, first + second
    )
    localized_assemblies[topology] = {
      **localized,
      **localized_metrics,
      "proof": (
        "unit equality trees preserve the common zero set because every "
        "constituent modular block is nonnegative"
      ),
    }
  grouped_assemblies = {}
  for group_size in range(1, len(deltas) + 1):
    grouped = _grouped_input_assembly(
      deltas, first + second, group_size=group_size, topology="balanced"
    )
    grouped_metrics = _assembled_metrics(
      grouped.pop("bqm"), constant, first + second
    )
    grouped_assemblies[str(group_size)] = {
      **grouped,
      **grouped_metrics,
    }
  best_group_partitions = (
    _best_scalar_group_partitions(deltas, first + second, constant)
    if scan_partitions else {}
  )

  return {
    "operand_bits": bits,
    "target": target,
    "moduli": list(moduli),
    "crt_product": crt_product,
    "coverage_limit": coverage_limit,
    "raw_leaves": list(leaves),
    "maximum_raw_leaf_coefficient": max(
      leaf["max_abs_coefficient"] for leaf in leaves
    ),
    "complete_single_modulus_blocks": blocks,
    "maximum_single_block_coefficient": max(
      block["max_abs_coefficient"] for block in blocks
    ),
    "assembled": _assembled_metrics(bqm, constant, first + second),
    "assembled_coefficient_classes": _coefficient_classes(
      bqm, first + second
    ),
    "prefix_accumulation": prefix,
    "largest_term_decomposition": term_decomposition,
    # Retain the old field as the stable name for the chain construction.
    "localized_input_assembly": localized_assemblies["chain"],
    "localized_input_assemblies": localized_assemblies,
    "grouped_scalar_assemblies": grouped_assemblies,
    "best_scalar_group_partitions": best_group_partitions,
    "input_distribution_accounting": _input_distribution_accounting(
      len(first) + len(second), len(moduli)
    ),
    "substitution_index": substitution_index,
    "reference_partial_product_constructors": references,
  }


def render_text(payload: Mapping) -> str:
  rows = [
    "# Compact-leaf CRT assembly coefficient probe",
    "# raw=max coefficient of catalog leaves; block=leaf plus one binary/radix adapter",
    "# assembled=all controlled moduli sharing the same binary factor variables",
  ]
  for case in payload["cases"]:
    assembled = case["assembled"]
    rows.append(
      f"bits={case['operand_bits']} moduli={','.join(map(str, case['moduli']))} "
      f"raw_maxQ={case['maximum_raw_leaf_coefficient']} "
      f"block_maxQ={case['maximum_single_block_coefficient']} "
      f"assembled_maxQ={assembled['max_abs_coefficient']} "
      f"primitive_maxQ={assembled['primitive_max_abs_coefficient']} "
      f"vars={assembled['variables']} aux={assembled['auxiliary_variables']} "
      f"quadratic={assembled['quadratic_terms']} "
      f"max_degree={assembled['maximum_degree']} "
      f"max_class={case['largest_term_decomposition'][0]['class']} "
      f"localized_maxQ={case['localized_input_assembly']['max_abs_coefficient']} "
      f"localized_vars={case['localized_input_assembly']['variables']} "
      f"balanced_vars={case['localized_input_assemblies']['balanced']['variables']} "
      f"chain_depth={case['localized_input_assemblies']['chain']['equality_depth']} "
      f"balanced_depth={case['localized_input_assemblies']['balanced']['equality_depth']} "
      f"group_tradeoff=" + ",".join(
        f"{size}:{row['variables']}/{row['max_abs_coefficient']}"
        for size, row in case["grouped_scalar_assemblies"].items()
      ) + " best_partitions=" + ",".join(
        f"{groups}:{row['variables']}/{row['max_abs_coefficient']}"
        for groups, row in case["best_scalar_group_partitions"].items()
      )
    )
  return "\n".join(rows) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  parser.add_argument(
    "--catalog-overlay", type=Path, default=DEFAULT_OVERLAY,
    help="verified research basis JSONL used without changing the main cache",
  )
  args = parser.parse_args()

  with _catalog_overlay(args.catalog_overlay):
    payload = {
      "format": "cryptoqubo.compact-crt-assembly-probe.v3",
      "interpretation": (
        "leaf coefficient bounds do not include residue adapters or "
        "coefficient accumulation on shared factor variables"
      ),
      "catalog_overlay": str(args.catalog_overlay),
      "cases": [probe_case(*case) for case in DEFAULT_CASES],
    }
  _atomic_write(args.json, json.dumps(payload, indent=2) + "\n")
  _atomic_write(args.text, render_text(payload))
  print(render_text(payload), end="")


if __name__ == "__main__":
  main()
