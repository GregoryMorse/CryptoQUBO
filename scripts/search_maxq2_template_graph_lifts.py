#!/usr/bin/env python3
"""Search local coefficient-graph lifts of verified max-Q=2 QUBO leaves.

The fixed-template transfer experiment established an exact obstruction: every
observed 5+5 template for p=17/19 has only 16 or 18 Boolean zeros, whereas a
p=23 unit leaf needs at least 22.  This lane changes the coefficient graph
locally instead of reusing it verbatim.

All one-coefficient edits in [-2, 2] are enumerated exactly.  A candidate is
kept only if its energy is globally nonnegative on the complete Boolean cube,
the all-zero (invalid) row has energy at least one, and it has at least the
required number of zeros.  If this complete radius-one neighborhood is empty,
a deliberately bounded radius-two search combines promising nonnegative
single moves.  Graph isomorphism is only a sound deduplication step; it is not
used as a feasibility proxy.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
from pathlib import Path
import sys
import time
from typing import Iterable, Mapping, Sequence


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_maxq2_coefficient_templates import (
  coefficient_graph,
  exactly_isomorphic,
  graph_hash,
)
from scripts.search_joint_maxq2_radix import atomic_json, qubo_feature_row
from scripts.search_maxq2_template_radix_labels import (
  coefficient_count,
  observed_templates,
  solve_template,
)


DEFAULT_OUTPUT_DIR = (
  ROOT / "research_results" / "maxq2_tournament"
  / "template_graph_lift_lane"
)


@dataclass(frozen=True)
class LiftCandidate:
  coefficients: tuple[int, ...]
  source_modulus: int
  source: str
  edits: tuple[tuple[int, int, int], ...]
  zero_count: int
  minimum_energy: int
  maximum_energy: int
  nnz: int
  l1: int

  def as_dict(self) -> dict:
    return {
      "coefficients": list(self.coefficients),
      "source_modulus": self.source_modulus,
      "source": self.source,
      "edits": [
        {"index": index, "old": old, "new": new}
        for index, old, new in self.edits
      ],
      "edit_radius": len(self.edits),
      "zero_support_size": self.zero_count,
      "minimum_energy": self.minimum_energy,
      "maximum_energy": self.maximum_energy,
      "nnz": self.nnz,
      "l1": self.l1,
    }


def feature_columns(width: int) -> tuple[tuple[int, ...], ...]:
  """Return one length-2**width Boolean column per QUBO coefficient."""
  rows = tuple(
    qubo_feature_row(tuple((word >> bit) & 1 for bit in range(width)))
    for word in range(1 << width)
  )
  return tuple(tuple(row[index] for row in rows) for index in range(len(rows[0])))


def energy_vector(
    coefficients: Sequence[int], columns: Sequence[Sequence[int]],
) -> tuple[int, ...]:
  if len(coefficients) != len(columns):
    raise ValueError("coefficient/feature dimensions differ")
  size = len(columns[0])
  return tuple(
    sum(int(coefficients[index]) * columns[index][row]
        for index in range(len(coefficients)))
    for row in range(size)
  )


def summarize_energy(energies: Sequence[int]) -> tuple[int, int, int]:
  return min(energies), max(energies), sum(energy == 0 for energy in energies)


def _candidate(
    coefficients: tuple[int, ...], template: Mapping,
    edits: tuple[tuple[int, int, int], ...], energies: Sequence[int],
) -> LiftCandidate:
  minimum, maximum, zeros = summarize_energy(energies)
  return LiftCandidate(
    coefficients=coefficients,
    source_modulus=int(template["source_modulus"]),
    source=str(template["source"]),
    edits=edits,
    zero_count=zeros,
    minimum_energy=minimum,
    maximum_energy=maximum,
    nnz=sum(value != 0 for value in coefficients),
    l1=sum(map(abs, coefficients)),
  )


def enumerate_one_edits(
    templates: Sequence[Mapping], *, width: int = 10,
    required_zeros: int = 22,
) -> tuple[list[LiftCandidate], dict]:
  """Exhaust the complete coefficient-Hamming-radius-one neighborhood."""
  columns = feature_columns(width)
  expected = coefficient_count(width)
  retained: dict[tuple[int, ...], LiftCandidate] = {}
  evaluated = globally_nonnegative = enriched = 0
  best_zeros = 0
  best_distribution: Counter = Counter()
  for template in templates:
    base = tuple(map(int, template["coefficients"]))
    if len(base) != expected:
      raise ValueError("source template does not have the requested width")
    base_energy = energy_vector(base, columns)
    source_best = sum(value == 0 for value in base_energy)
    for index, old in enumerate(base):
      values: Iterable[int] = (-2, -1, 0, 1, 2)
      if index == expected - 1:
        # The all-zero assignment has energy equal to the constant and is
        # invalid for a target-one leaf.
        values = (1, 2)
      column = columns[index]
      for new in values:
        if new == old:
          continue
        evaluated += 1
        delta = new - old
        energies = tuple(
          energy + delta * feature
          for energy, feature in zip(base_energy, column)
        )
        minimum, _maximum, zeros = summarize_energy(energies)
        if minimum < 0 or energies[0] < 1:
          continue
        globally_nonnegative += 1
        best_zeros = max(best_zeros, zeros)
        source_best = max(source_best, zeros)
        if zeros > int(template["zero_support_size"]):
          enriched += 1
        if zeros < required_zeros:
          continue
        changed = list(base)
        changed[index] = new
        vector = tuple(changed)
        candidate = _candidate(
          vector, template, ((index, old, new),), energies
        )
        previous = retained.get(vector)
        if previous is None or candidate_key(candidate) < candidate_key(previous):
          retained[vector] = candidate
    best_distribution[source_best] += 1
  candidates = sorted(retained.values(), key=candidate_key)
  return candidates, {
    "source_template_count": len(templates),
    "evaluated_edits": evaluated,
    "globally_nonnegative_edits": globally_nonnegative,
    "zero_enriching_edits": enriched,
    "retained_vector_count": len(candidates),
    "best_zero_support": best_zeros,
    "best_zero_support_by_source_distribution": {
      str(key): value for key, value in sorted(best_distribution.items())
    },
  }


def candidate_key(candidate: LiftCandidate) -> tuple:
  return (
    -candidate.zero_count, candidate.nnz, candidate.l1,
    len(candidate.edits), candidate.source_modulus, candidate.source,
    candidate.coefficients,
  )


def enumerate_bounded_two_edits(
    templates: Sequence[Mapping], *, width: int = 10,
    required_zeros: int = 22, promising_moves: int = 32,
    budget: int = 100_000,
) -> tuple[list[LiftCandidate], dict]:
  """Combine promising radius-one moves under a strict evaluation budget.

  Only moves that individually preserve nonnegativity and do not reduce the
  source zero count enter the beam.  Consequently this is explicitly a
  bounded structured search, not an exhaustive radius-two UNSAT proof.
  """
  columns = feature_columns(width)
  expected = coefficient_count(width)
  retained: dict[tuple[int, ...], LiftCandidate] = {}
  evaluated = globally_nonnegative = enriching = 0
  best_zeros = 0
  beam_sizes: list[int] = []
  exhausted_budget = False
  for template in templates:
    if evaluated >= budget:
      exhausted_budget = True
      break
    base = tuple(map(int, template["coefficients"]))
    base_energy = energy_vector(base, columns)
    base_zeros = sum(energy == 0 for energy in base_energy)
    moves: list[tuple[dict, int, int, tuple[int, ...]]] = []
    for index, old in enumerate(base):
      values: Iterable[int] = (-2, -1, 0, 1, 2)
      if index == expected - 1:
        values = (1, 2)
      for new in values:
        if new == old:
          continue
        delta = new - old
        energies = tuple(
          energy + delta * feature
          for energy, feature in zip(base_energy, columns[index])
        )
        minimum, maximum, zeros = summarize_energy(energies)
        if energies[0] < 1:
          continue
        negative_count = sum(energy < 0 for energy in energies)
        negative_mass = -sum(min(energy, 0) for energy in energies)
        ones = sum(energy == 1 for energy in energies)
        metrics = {
          "minimum": minimum,
          "maximum": maximum,
          "zeros": zeros,
          "ones": ones,
          "negative_count": negative_count,
          "negative_mass": negative_mass,
          "delta": delta,
        }
        moves.append((metrics, index, new, energies))
    # Two complementary beams: almost-feasible moves, and zero-exposing moves
    # which a second edit may repair.  This avoids silently assuming that each
    # member of a useful two-edit move is feasible on its own.
    near_feasible = sorted(moves, key=lambda row: (
      row[0]["negative_count"], row[0]["negative_mass"],
      -row[0]["zeros"], -row[0]["ones"], abs(row[0]["delta"]),
      row[1], row[2],
    ))
    zero_exposing = sorted(moves, key=lambda row: (
      -row[0]["zeros"], row[0]["negative_count"],
      row[0]["negative_mass"], -row[0]["ones"],
      abs(row[0]["delta"]), row[1], row[2],
    ))
    selected: dict[tuple[int, int], tuple[dict, int, int, tuple[int, ...]]] = {}
    first_quota = (promising_moves + 1) // 2
    for row in near_feasible[:first_quota]:
      selected[row[1], row[2]] = row
    for row in zero_exposing:
      selected[row[1], row[2]] = row
      if len(selected) >= promising_moves:
        break
    moves = sorted(selected.values(), key=lambda row: (row[1], row[2]))
    beam_sizes.append(len(moves))
    for first_position, (_metrics, first_index, first_new, first_energy) in enumerate(moves):
      for _metrics2, second_index, second_new, _second_energy in moves[first_position + 1:]:
        if evaluated >= budget:
          exhausted_budget = True
          break
        if first_index == second_index:
          continue
        evaluated += 1
        second_delta = second_new - base[second_index]
        energies = tuple(
          energy + second_delta * feature
          for energy, feature in zip(first_energy, columns[second_index])
        )
        minimum, _maximum, zeros = summarize_energy(energies)
        if minimum < 0 or energies[0] < 1:
          continue
        globally_nonnegative += 1
        best_zeros = max(best_zeros, zeros)
        if zeros > base_zeros:
          enriching += 1
        if zeros < required_zeros:
          continue
        changed = list(base)
        changed[first_index] = first_new
        changed[second_index] = second_new
        vector = tuple(changed)
        edits = tuple(sorted((
          (first_index, base[first_index], first_new),
          (second_index, base[second_index], second_new),
        )))
        candidate = _candidate(vector, template, edits, energies)
        previous = retained.get(vector)
        if previous is None or candidate_key(candidate) < candidate_key(previous):
          retained[vector] = candidate
      if exhausted_budget:
        break
  candidates = sorted(retained.values(), key=candidate_key)
  return candidates, {
    "search_is_exhaustive": False,
    "budget": budget,
    "evaluated_pairs": evaluated,
    "globally_nonnegative_pairs": globally_nonnegative,
    "zero_enriching_pairs": enriching,
    "budget_exhausted": exhausted_budget,
    "promising_moves_per_source_limit": promising_moves,
    "beam_size_distribution": dict(Counter(beam_sizes)),
    "retained_vector_count": len(candidates),
    "best_zero_support": best_zeros,
  }


def canonical_dedupe(
    candidates: Sequence[LiftCandidate], *, left_width: int = 5,
    right_width: int = 5,
) -> tuple[list[LiftCandidate], dict]:
  """Dedupe by exact side-preserving/whole-side-swap graph isomorphism."""
  representatives: list[LiftCandidate] = []
  representative_graphs = []
  buckets: dict[tuple[str, int, int], list[int]] = defaultdict(list)
  duplicates = 0
  for candidate in sorted(candidates, key=candidate_key):
    entry = {
      "modulus": candidate.source_modulus,
      "left_basis": [1] * left_width,
      "right_basis": [1] * right_width,
      "coefficients": list(candidate.coefficients),
    }
    graph = coefficient_graph(entry)
    key = (graph_hash(graph), int(graph.graph["constant"]), candidate.zero_count)
    matched = False
    for position in buckets[key]:
      if exactly_isomorphic(graph, representative_graphs[position]):
        duplicates += 1
        matched = True
        break
    if not matched:
      position = len(representatives)
      representatives.append(candidate)
      representative_graphs.append(graph)
      buckets[key].append(position)
  return representatives, {
    "input_vectors": len(candidates),
    "exact_graph_classes": len(representatives),
    "isomorphic_duplicates_removed": duplicates,
    "warning": "WL hashes are prefilters only; equality used exact isomorphism.",
  }


def run(
    *, target_modulus: int = 23, source_moduli: Sequence[int] = (17, 19),
    required_zeros: int | None = None, two_edit_budget: int = 100_000,
    promising_moves: int = 32, label_limit: int = 12,
    timeout: float = 90.0, threads: int = 2, seed: int = 0,
    output_dir: Path = DEFAULT_OUTPUT_DIR, run_labels: bool = True,
    verbose: bool = False, force_two_edit: bool = False,
) -> dict:
  started = time.monotonic()
  if required_zeros is None:
    required_zeros = sum(
      1 for residue in range(1, target_modulus)
      if __import__("math").gcd(residue, target_modulus) == 1
    )
  templates = observed_templates(source_moduli)
  one, one_stats = enumerate_one_edits(
    templates, required_zeros=required_zeros
  )
  two: list[LiftCandidate] = []
  two_stats: dict = {"skipped": True, "reason": "radius-one produced candidates"}
  if (not one or force_two_edit) and two_edit_budget > 0:
    two, two_stats = enumerate_bounded_two_edits(
      templates, required_zeros=required_zeros,
      promising_moves=promising_moves, budget=two_edit_budget,
    )
  candidates, dedupe_stats = canonical_dedupe((*one, *two))
  candidates.sort(key=candidate_key)

  output_dir = output_dir.resolve()
  output_dir.mkdir(parents=True, exist_ok=True)
  label_results: list[dict] = []
  if run_labels:
    for index, candidate in enumerate(candidates[:label_limit]):
      result = solve_template(
        target_modulus, 5, 5, candidate.coefficients,
        timeout=timeout, threads=threads, seed=seed + index,
        verbose=verbose,
        metadata={
          "lane": "local-coefficient-graph-lift",
          **{key: value for key, value in candidate.as_dict().items()
             if key != "coefficients"},
        },
      )
      path = output_dir / f"p{target_modulus}_lift_{index:03d}.json"
      atomic_json(path, result)
      label_results.append({
        "path": path.relative_to(ROOT.resolve()).as_posix(),
        "candidate_index": index,
        "status": result["status"],
        "solver_status": result["solver_status"],
        "verified": result["verified"],
        "elapsed_seconds": result["elapsed_seconds"],
        "node_count": result["node_count"],
        "zero_support_size": candidate.zero_count,
      })
      if result["status"] == "sat":
        break

  report = {
    "format": "cryptoqubo.maxq2-template-graph-lift.v1",
    "status": (
      "sat" if any(row["status"] == "sat" for row in label_results)
      else "no-sat-in-bounded-search"
    ),
    "target_modulus": target_modulus,
    "source_moduli": list(map(int, source_moduli)),
    "left_width": 5,
    "right_width": 5,
    "auxiliary_bits": 0,
    "coefficient_bound": 2,
    "required_zero_support": required_zeros,
    "source_template_count": len(templates),
    "source_zero_support_distribution": dict(Counter(
      int(row["zero_support_size"]) for row in templates
    )),
    "radius_one": one_stats,
    "radius_two": two_stats,
    "canonical_deduplication": dedupe_stats,
    "candidate_count": len(candidates),
    "candidates": [candidate.as_dict() for candidate in candidates],
    "label_search": {
      "enabled": run_labels,
      "limit": label_limit,
      "timeout_seconds_per_candidate": timeout,
      "completed": len(label_results),
      "status_counts": dict(Counter(row["status"] for row in label_results)),
      "results": label_results,
    },
    "elapsed_seconds": time.monotonic() - started,
    "interpretation": (
      "Radius-one statistics are exhaustive for the observed source vectors. "
      "Radius-two statistics are bounded and cannot certify UNSAT. A labeling "
      "SAT is accepted only after solve_template exhaustively verifies the leaf."
    ),
  }
  atomic_json(output_dir / "summary.json", report)
  return report


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--target-modulus", type=int, default=23)
  parser.add_argument("--source-moduli", type=int, nargs="+", default=[17, 19])
  parser.add_argument("--required-zeros", type=int)
  parser.add_argument("--two-edit-budget", type=int, default=100_000)
  parser.add_argument("--promising-moves", type=int, default=32)
  parser.add_argument("--label-limit", type=int, default=12)
  parser.add_argument("--timeout", type=float, default=90.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
  parser.add_argument("--no-label-search", action="store_true")
  parser.add_argument(
    "--force-two-edit", action="store_true",
    help=(
      "run the bounded radius-two beam even when radius one has a structural "
      "candidate (use after its exact radix-label model is UNSAT)"
    ),
  )
  parser.add_argument("--verbose", action="store_true")
  args = parser.parse_args()
  report = run(
    target_modulus=args.target_modulus,
    source_moduli=args.source_moduli,
    required_zeros=args.required_zeros,
    two_edit_budget=args.two_edit_budget,
    promising_moves=args.promising_moves,
    label_limit=args.label_limit,
    timeout=args.timeout,
    threads=args.threads,
    seed=args.seed,
    output_dir=args.output_dir,
    run_labels=not args.no_label_search,
    verbose=args.verbose,
    force_two_edit=args.force_two_edit,
  )
  print(json.dumps({
    "status": report["status"],
    "radius_one": report["radius_one"],
    "radius_two": report["radius_two"],
    "candidate_count": report["candidate_count"],
    "label_statuses": report["label_search"]["status_counts"],
    "summary": str(args.output_dir / "summary.json"),
  }))


if __name__ == "__main__":
  main()
