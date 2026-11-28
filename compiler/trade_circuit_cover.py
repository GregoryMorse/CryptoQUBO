"""Cheap circuit-column covers for coefficient-free QUBO obstructions.

The direct QUBO coefficient search is deliberately absent from this module.
It first generates a library of small Boolean circuit outputs, then solves a
set-cover problem: select truth columns whose four-way parities break every
octahedral trade of a relation.  A returned cover is a promising auxiliary
codebook, not by itself an ideal-QUBO certificate.  An UNSAT result for a
complete candidate library excludes that circuit library only.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import Callable, Sequence

from .trade_qubo import octahedral_trade_hyperedges


__all__ = [
  "CircuitSignalCandidate",
  "TradeCircuitCover",
  "enumerate_trade_circuit_covers",
  "generate_small_circuit_columns",
  "find_trade_circuit_cover",
  "verify_trade_circuit_cover",
]


@dataclass(frozen=True)
class CircuitSignalCandidate:
  """One Boolean truth column produced by a small reusable circuit."""

  kind: str
  arguments: tuple[int, ...]
  column: int
  inverted: bool
  rewrite_cost: int
  expression: str


@dataclass(frozen=True)
class TradeCircuitCover:
  """A circuit-library set cover of all coefficient-free trade obstructions."""

  status: str
  semantic_input_count: int
  circuit_input_count: int
  candidates: tuple[CircuitSignalCandidate, ...]
  selected: tuple[CircuitSignalCandidate, ...]
  hyperedges: tuple[tuple[int, int, int, int], ...]
  projected_hyperedges: tuple[tuple[int, int, int, int], ...]
  selected_hit_counts: tuple[int, ...]
  sat_variables: int
  sat_clauses: int
  objective: int | None
  message: str


def _canonical(column: int, mask: int) -> tuple[int, bool]:
  complement = mask ^ column
  return (
    (column, False) if column <= complement else (complement, True)
  )


def _and_or_auxiliaries(fanin: int) -> int:
  return max(0, (fanin - 1).bit_length() - 1)


def _xor_auxiliaries(fanin: int) -> int:
  return max(0, fanin.bit_length() - 1)


def generate_small_circuit_columns(
  input_count: int,
  *,
  include_cubes: bool = True,
  include_parities: bool = True,
  include_symmetric_gates: bool = True,
  symmetric_scopes: Sequence[Sequence[int]] | None = None,
) -> tuple[CircuitSignalCandidate, ...]:
  """Enumerate literal ANDs, parities, thresholds, and exact-count signals.

  Complemented outputs are canonicalized because NOT is free.  The
  ``rewrite_cost`` is only a deterministic secondary ranking measure.  It is
  exact for a single generalized AND/XOR gate; threshold and exact-count
  signals receive their fan-in as a conservative structural score.
  """

  if not 1 <= input_count <= 10:
    raise ValueError("small-circuit enumeration supports 1 through 10 inputs")
  rows = 1 << input_count
  mask = (1 << rows) - 1
  best: dict[int, CircuitSignalCandidate] = {}
  if symmetric_scopes is None:
    scope_masks = frozenset(range(1, 1 << input_count))
  else:
    scope_masks = frozenset(
      sum(1 << int(index) for index in scope)
      for scope in symmetric_scopes
    )
    if any(
      scope <= 0
      or scope >= 1 << input_count
      for scope in scope_masks
    ):
      raise ValueError("a symmetric scope contains an invalid input index")

  def install(
    raw_column: int,
    kind: str,
    arguments: tuple[int, ...],
    rewrite_cost: int,
    expression: str,
  ) -> None:
    column, inverted = _canonical(raw_column, mask)
    if column in (0, mask):
      return
    candidate = CircuitSignalCandidate(
      kind,
      arguments,
      column,
      inverted,
      rewrite_cost,
      f"not({expression})" if inverted else expression,
    )
    previous = best.get(column)
    if previous is None or (
      candidate.rewrite_cost,
      candidate.kind,
      candidate.arguments,
    ) < (
      previous.rewrite_cost,
      previous.kind,
      previous.arguments,
    ):
      best[column] = candidate

  if include_cubes:
    for pattern in product((-1, 0, 1), repeat=input_count):
      fanin = sum(value >= 0 for value in pattern)
      if not fanin:
        continue
      column = sum(
        1 << row
        for row in range(rows)
        if all(
          value < 0 or ((row >> index) & 1) == value
          for index, value in enumerate(pattern)
        )
      )
      terms = tuple(
        f"x{index}" if value else f"~x{index}"
        for index, value in enumerate(pattern)
        if value >= 0
      )
      install(
        column,
        "cube",
        tuple(pattern),
        _and_or_auxiliaries(fanin),
        " & ".join(terms),
      )

  for subset in range(1, 1 << input_count):
    indices = tuple(
      index for index in range(input_count) if (subset >> index) & 1
    )
    fanin = len(indices)
    if include_parities:
      column = sum(
        1 << row
        for row in range(rows)
        if (row & subset).bit_count() & 1
      )
      install(
        column,
        "xor",
        indices,
        _xor_auxiliaries(fanin),
        " ^ ".join(f"x{index}" for index in indices),
      )
    if include_symmetric_gates and fanin >= 2 and subset in scope_masks:
      for threshold in range(1, fanin + 1):
        at_least = sum(
          1 << row
          for row in range(rows)
          if (row & subset).bit_count() >= threshold
        )
        exactly = sum(
          1 << row
          for row in range(rows)
          if (row & subset).bit_count() == threshold
        )
        joined = ",".join(f"x{index}" for index in indices)
        install(
          at_least,
          "threshold",
          indices + (threshold,),
          fanin,
          f"at_least_{threshold}({joined})",
        )
        install(
          exactly,
          "exact",
          indices + (threshold,),
          fanin,
          f"exactly_{threshold}({joined})",
        )

  return tuple(sorted(
    best.values(),
    key=lambda item: (
      item.rewrite_cost,
      item.kind,
      item.arguments,
      item.column,
    ),
  ))


def find_trade_circuit_cover(
  predicate: Callable[..., bool] | Sequence[bool],
  semantic_input_count: int,
  circuit_input_count: int,
  project_true_row: Callable[[int], int],
  *,
  candidates: Sequence[CircuitSignalCandidate] | None = None,
  forbidden_covers: Sequence[Sequence[int]] = (),
) -> TradeCircuitCover:
  """Select the fewest small-circuit columns breaking every trade.

  The primary objective is selected truth-column count.  A cheap
  cardinality-preserving replacement pass improves ``rewrite_cost`` after the
  exact cover solve; it deliberately avoids a much slower second MaxSAT
  optimization.
  """

  if semantic_input_count < 1 or circuit_input_count < 1:
    raise ValueError("input counts must be positive")
  circuit_rows = 1 << circuit_input_count
  hyperedges = octahedral_trade_hyperedges(
    predicate, semantic_input_count
  )
  projected = tuple(
    tuple(int(project_true_row(row)) for row in edge)
    for edge in hyperedges
  )
  if any(
    row < 0 or row >= circuit_rows
    for edge in projected
    for row in edge
  ):
    raise ValueError("project_true_row returned an out-of-range circuit row")
  library = tuple(
    generate_small_circuit_columns(circuit_input_count)
    if candidates is None else candidates
  )
  hits = tuple(
    tuple(
      edge_index
      for edge_index, edge in enumerate(projected)
      if sum((candidate.column >> row) & 1 for row in edge) & 1
    )
    for candidate in library
  )
  useful = tuple(
    (candidate, candidate_hits)
    for candidate, candidate_hits in zip(library, hits)
    if candidate_hits
  )
  if not hyperedges:
    return TradeCircuitCover(
      "sat", semantic_input_count, circuit_input_count,
      tuple(candidate for candidate, _ in useful), (), hyperedges, projected,
      (), len(useful), 0, 0, "the relation has no obstructing trades",
    )
  uncovered = tuple(
    edge_index
    for edge_index in range(len(hyperedges))
    if not any(edge_index in candidate_hits for _, candidate_hits in useful)
  )
  if uncovered:
    return TradeCircuitCover(
      "unsat", semantic_input_count, circuit_input_count,
      tuple(candidate for candidate, _ in useful), (), hyperedges, projected,
      (), len(useful), 0, None,
      f"the circuit library cannot hit {len(uncovered)} trades",
    )

  try:
    from pysat.card import CardEnc, EncType
    from pysat.solvers import Solver
  except ImportError as error:  # pragma: no cover - environment dependent
    raise RuntimeError("python-sat is required for circuit-cover search") from error

  # Deduplicate trade syndromes and discard candidates dominated in both
  # coverage and circuit cost.
  by_hit_mask = {}
  for candidate, candidate_hits in useful:
    hit_mask = sum(1 << edge for edge in candidate_hits)
    incumbent = by_hit_mask.get(hit_mask)
    if incumbent is None or (
      candidate.rewrite_cost,
      candidate.kind,
      candidate.arguments,
    ) < (
      incumbent.rewrite_cost,
      incumbent.kind,
      incumbent.arguments,
    ):
      by_hit_mask[hit_mask] = candidate
  distinct = tuple(
    (candidate, hit_mask)
    for hit_mask, candidate in by_hit_mask.items()
  )
  nondominated = tuple(
    (candidate, hit_mask)
    for index, (candidate, hit_mask) in enumerate(distinct)
    if not any(
      other_index != index
      and other.rewrite_cost <= candidate.rewrite_cost
      and hit_mask | other_mask == other_mask
      and (
        hit_mask != other_mask
        or other.rewrite_cost < candidate.rewrite_cost
      )
      for other_index, (other, other_mask) in enumerate(distinct)
    )
  )
  useful = tuple(
    (
      candidate,
      tuple(
        edge for edge in range(len(hyperedges))
        if hit_mask & (1 << edge)
      ),
    )
    for candidate, hit_mask in nondominated
  )
  hard = [
    tuple(
      index + 1
      for index, (_candidate, candidate_hits) in enumerate(useful)
      if edge_index in candidate_hits
    )
    for edge_index in range(len(hyperedges))
  ]
  if any(not clause for clause in hard):
    raise AssertionError("candidate reduction removed the last trade hit")
  variable_for_column = {
    candidate.column: index + 1
    for index, (candidate, _hits) in enumerate(useful)
  }
  for forbidden in forbidden_covers:
    variables = tuple(
      variable_for_column.get(int(column)) for column in forbidden
    )
    if variables and all(variable is not None for variable in variables):
      hard.append(tuple(-int(variable) for variable in variables))

  # A greedy cover is a safe small upper bound.  Ordinary SAT then proves the
  # first feasible cardinality, avoiding core-guided MaxSAT's severe runtime
  # on this otherwise tiny circuit problem.
  uncovered_mask = (1 << len(hyperedges)) - 1
  greedy_count = 0
  hit_masks = tuple(
    sum(1 << edge for edge in candidate_hits)
    for _candidate, candidate_hits in useful
  )
  while uncovered_mask:
    best_mask = max(
      (mask & uncovered_mask for mask in hit_masks),
      key=int.bit_count,
    )
    if not best_mask:
      raise AssertionError("greedy circuit cover became stuck")
    uncovered_mask &= ~best_mask
    greedy_count += 1

  model = None
  selected_count = None
  clause_count = 0
  variable_count = len(useful)
  maximum_bound = min(
    len(useful),
    greedy_count + len(tuple(forbidden_covers)) + 4,
  )
  for bound in range(1, maximum_bound + 1):
    cardinality = CardEnc.atmost(
      list(range(1, len(useful) + 1)),
      bound=bound,
      top_id=len(useful),
      encoding=EncType.seqcounter,
    )
    clause_count = len(hard) + len(cardinality.clauses)
    variable_count = cardinality.nv
    with Solver(
      name="cadical195",
      bootstrap_with=[*hard, *cardinality.clauses],
    ) as solver:
      if solver.solve():
        model = solver.get_model()
        selected_count = bound
        break
  if model is None or selected_count is None:
    raise AssertionError("the greedy circuit-cover upper bound was not SAT")
  objective = selected_count
  positive = frozenset(literal for literal in model if literal > 0)
  selected_pairs = [
    pair for index, pair in enumerate(useful) if index + 1 in positive
  ]
  forbidden_sets = {
    frozenset(map(int, cover)) for cover in forbidden_covers
  }
  # Preserve the exact minimum cardinality while cheaply improving the
  # selected circuit descriptions.
  changed = True
  while changed:
    changed = False
    selected_columns = {
      candidate.column for candidate, _hits in selected_pairs
    }
    for selected_index, selected_pair in enumerate(tuple(selected_pairs)):
      selected_candidate, _selected_hits = selected_pair
      for alternative in useful:
        candidate, _candidate_hits = alternative
        if (
          candidate.column in selected_columns
          or candidate.rewrite_cost >= selected_candidate.rewrite_cost
        ):
          continue
        trial = selected_pairs.copy()
        trial[selected_index] = alternative
        covered = set().union(*(set(hit) for _item, hit in trial))
        trial_columns = frozenset(
          item.column for item, _hits in trial
        )
        if (
          len(covered) == len(hyperedges)
          and trial_columns not in forbidden_sets
        ):
          selected_pairs = trial
          changed = True
          break
      if changed:
        break
  result = TradeCircuitCover(
    "sat",
    semantic_input_count,
    circuit_input_count,
    tuple(candidate for candidate, _ in useful),
    tuple(candidate for candidate, _hits in selected_pairs),
    hyperedges,
    projected,
    tuple(len(candidate_hits) for _candidate, candidate_hits in selected_pairs),
    variable_count,
    clause_count,
    objective,
    "minimum-cardinality cover with local circuit-cost improvement",
  )
  verified, message = verify_trade_circuit_cover(result)
  if not verified:
    raise AssertionError(message)
  return result


def enumerate_trade_circuit_covers(
  predicate: Callable[..., bool] | Sequence[bool],
  semantic_input_count: int,
  circuit_input_count: int,
  project_true_row: Callable[[int], int],
  *,
  limit: int,
  candidates: Sequence[CircuitSignalCandidate] | None = None,
) -> tuple[TradeCircuitCover, ...]:
  """Enumerate distinct exact covers in nondecreasing cardinality."""

  if limit < 1:
    raise ValueError("cover enumeration limit must be positive")
  results = []
  forbidden = []
  for _index in range(limit):
    result = find_trade_circuit_cover(
      predicate,
      semantic_input_count,
      circuit_input_count,
      project_true_row,
      candidates=candidates,
      forbidden_covers=forbidden,
    )
    if result.status != "sat":
      break
    results.append(result)
    forbidden.append(tuple(
      candidate.column for candidate in result.selected
    ))
  return tuple(results)


def verify_trade_circuit_cover(
  cover: TradeCircuitCover,
) -> tuple[bool, str]:
  """Verify that every projected trade has nonzero selected-column parity."""

  if cover.status != "sat":
    return False, "cover is not SAT"
  missed = []
  for edge_index, edge in enumerate(cover.projected_hyperedges):
    if not any(
      sum((candidate.column >> row) & 1 for row in edge) & 1
      for candidate in cover.selected
    ):
      missed.append(edge_index)
  if missed:
    return False, f"selected circuit columns miss {len(missed)} trades"
  return True, "every coefficient-free trade is broken"
