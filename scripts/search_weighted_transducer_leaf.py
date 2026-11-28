#!/usr/bin/env python3
"""Search bounded-state signed transducer coordinates for max-Q=2 leaves.

Unlike an additive radix, the digit emitted at a bit position may depend on
the running finite state.  A machine reads little-endian code bits and emits

    value(x) = sum_i emit[state_i, x_i] * base**i
               + terminal[state_m] * base**m.

The complete decoder table is deduplicated before any QUBO solve.  This makes
the experiment an exhaustive search over the requested bounded machine class,
not a list of hand-picked Booth/NAF encoders.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dfa_constrained_radix_leaf import (
  qubo_features,
  solve_shared_leaf,
  verify_shared_leaf,
)
from sat_qubo.modular_qubo import qubo_energy


def solve_shared_leaf_benders(
    env,
    features: np.ndarray,
    positive_rows: np.ndarray,
    groups,
    *,
    coefficient_bound: int,
    wall_time: float,
    subproblem_timeout: float,
    integer_subproblem_timeout: float | None,
    seed: int,
):
  """Exact fixed-decoder Benders search over one representative per fiber."""
  import gurobipy as gp
  from gurobipy import GRB
  from scripts.search_joint_transducer_benders import theory_oracle

  master = gp.Model(env=env)
  master.Params.OutputFlag = 0
  master.Params.Threads = 1
  master.Params.Presolve = 2
  master.Params.Seed = seed
  all_rows = sorted({int(row) for group in groups for row in group})
  choose = master.addVars(all_rows, vtype=GRB.BINARY, name="choose")
  for group_index, group in enumerate(groups):
    master.addConstr(
      gp.quicksum(choose[int(row)] for row in group) == 1,
      name=f"one_representative_{group_index}",
    )
  master.setObjective(
    gp.quicksum(((((row ^ seed) * 2654435761) + seed) & 0xffff) * choose[row]
                for row in all_rows),
    GRB.MINIMIZE,
  )
  started = time.monotonic()
  iterations = 0
  try:
    while time.monotonic() - started < wall_time:
      iterations += 1
      master.optimize()
      if master.Status == GRB.INFEASIBLE:
        return "bounded_unsat", None, time.monotonic() - started, iterations
      if not master.SolCount:
        return "timeout", None, time.monotonic() - started, iterations
      forest = tuple(
        int(max(group, key=lambda row: choose[int(row)].X))
        for group in groups
      )
      theory = theory_oracle(
        env, features, positive_rows, forest,
        bound=coefficient_bound, integer=False,
        timeout=subproblem_timeout,
      )
      if theory.status == "feasible":
        theory = theory_oracle(
          env, features, positive_rows, forest,
          bound=coefficient_bound, integer=True,
          timeout=(
            integer_subproblem_timeout
            if integer_subproblem_timeout is not None
            else subproblem_timeout
          ),
        )
      if theory.status == "feasible":
        if not verify_shared_leaf(
            features, positive_rows, groups, theory.coefficients
        ):
          raise RuntimeError("Benders certificate failed exhaustive verification")
        return (
          "sat", theory.coefficients, time.monotonic() - started, iterations
        )
      if theory.status != "infeasible":
        return "timeout", None, time.monotonic() - started, iterations
      core = theory.representative_core
      if not core:
        return (
          "bounded_unsat", None, time.monotonic() - started, iterations
        )
      master.addConstr(
        gp.quicksum(choose[row] for row in core) <= len(core) - 1,
        name=f"core_cut_{iterations}",
      )
    return "timeout", None, time.monotonic() - started, iterations
  finally:
    master.dispose()


def reachable_states(transitions: tuple[int, ...], states: int) -> set[int]:
  reached = {0}
  frontier = [0]
  while frontier:
    state = frontier.pop()
    for bit in (0, 1):
      target = transitions[2 * state + bit]
      if target not in reached:
        reached.add(target)
        frontier.append(target)
  return reached


def decode_word(
    word: int,
    width: int,
    transitions: tuple[int, ...],
    emissions: tuple[int, ...],
    terminal: tuple[int, ...],
    base: int = 2,
    position_weights: tuple[int, ...] | None = None,
    terminal_weight: int | None = None,
) -> int:
  state = 0
  value = 0
  if position_weights is not None and len(position_weights) != width:
    raise ValueError("position-weight count must equal the code width")
  place = 1
  for bit_index in range(width):
    bit = (word >> bit_index) & 1
    weight = (
      position_weights[bit_index]
      if position_weights is not None else place
    )
    value += emissions[2 * state + bit] * weight
    state = transitions[2 * state + bit]
    place *= base
  final_weight = place if terminal_weight is None else terminal_weight
  return value + terminal[state] * final_weight


def enumerate_decoder_tables(
    modulus: int,
    width: int,
    maximum_states: int,
    alphabet: tuple[int, ...],
    base: int = 2,
    position_weights: tuple[int, ...] | None = None,
    terminal_weight: int | None = None,
    constrained_languages: bool = False,
):
  """Yield one simplest machine for every distinct complete residue table."""
  seen: set[tuple[int, ...]] = set()
  units = {
    value for value in range(1, modulus) if math.gcd(value, modulus) == 1
  }
  for states in range(1, maximum_states + 1):
    for transitions in itertools.product(range(states), repeat=2 * states):
      if reachable_states(transitions, states) != set(range(states)):
        continue
      for emissions in itertools.product(alphabet, repeat=2 * states):
        # A transition that ignores its input everywhere cannot provide a
        # useful full-width encoder; this also removes constant machines.
        if all(
            emissions[2 * state] == emissions[2 * state + 1]
            for state in range(states)
        ):
          continue
        terminal_options = (
          ((0,) * states,)
          if terminal_weight == 0
          else itertools.product(alphabet, repeat=states)
        )
        for terminal in terminal_options:
          raw_table = tuple(
            decode_word(
              word, width, transitions, emissions, terminal, base,
              position_weights, terminal_weight,
            ) % modulus
            for word in range(1 << width)
          )
          final_states = []
          for word in range(1 << width):
            state = 0
            for bit_index in range(width):
              bit = (word >> bit_index) & 1
              state = transitions[2 * state + bit]
            final_states.append(state)
          accepting_masks = (
            range(1, 1 << states)
            if constrained_languages else ((1 << states) - 1,)
          )
          for accepting_mask in accepting_masks:
            table = tuple(
              value if (accepting_mask >> state) & 1 else -1
              for value, state in zip(raw_table, final_states)
            )
            accepted = tuple(value for value in table if value >= 0)
            if table in seen or not units <= set(accepted):
              continue
            seen.add(table)
            yield {
              "states": states,
              "transitions": transitions,
              "emissions": emissions,
              "terminal": terminal,
              "accepting_states": tuple(
                state for state in range(states)
                if (accepting_mask >> state) & 1
              ),
              "table": table,
              "accepted_words": len(accepted),
              "multiplicity": len(accepted) - len(set(accepted)),
            }


def enumerate_punctured_affine_tables(
    modulus: int,
    basis: tuple[int, ...],
    offsets: tuple[int, ...] | None = None,
):
  """Enumerate affine offsets with the zero codeword pinned to residue zero.

  The successful two-state p=13 machine exposed precisely this coordinate
  family: away from the all-zero word its decoder is an affine radix, while
  the zero word is punctured back to zero.  Enumerating the offset costs only
  ``modulus`` candidates for a fixed basis and retains every unit semantic.
  """
  units = {
    value for value in range(1, modulus) if math.gcd(value, modulus) == 1
  }
  seen: set[tuple[int, ...]] = set()
  for offset in offsets if offsets is not None else range(modulus):
    table = tuple(
      0 if word == 0 else (
        offset + sum(
          weight * ((word >> bit_index) & 1)
          for bit_index, weight in enumerate(basis)
        )
      ) % modulus
      for word in range(1 << len(basis))
    )
    if table in seen or not units <= set(table):
      continue
    seen.add(table)
    yield {
      "family": "punctured_affine",
      "basis": basis,
      "offset": offset,
      "states": 0,
      "transitions": (),
      "emissions": (),
      "terminal": (),
      "accepting_states": (),
      "table": table,
      "accepted_words": len(table),
      "multiplicity": len(table) - len(set(table)),
    }


def complete_partition_bases(modulus: int, width: int):
  """Yield sorted positive radices whose subset sums cover 0..modulus.

  With total weight ``modulus``, the classical complete-sequence condition
  ``w_i <= 1 + sum(w_0..w_{i-1})`` is necessary and sufficient for interval
  coverage.  This reduces the p=23 width-six universe to only 67 bases.
  """
  def visit(prefix: tuple[int, ...], minimum: int, remaining: int):
    slots = width - len(prefix)
    if slots == 0:
      if remaining == 0:
        yield prefix
      return
    maximum = min(remaining // slots, 1 + sum(prefix))
    for value in range(minimum, maximum + 1):
      yield from visit(prefix + (value,), value, remaining - value)

  yield from visit((), 1, modulus)


def relation_from_tables(
    modulus: int,
    left: tuple[int, ...],
    right: tuple[int, ...],
):
  left_width = (len(left) - 1).bit_length()
  right_width = (len(right) - 1).bit_length()
  units = tuple(
    value for value in range(1, modulus) if math.gcd(value, modulus) == 1
  )
  groups = []
  valid_rows = set()
  for unit in units:
    inverse = pow(unit, -1, modulus)
    rows = tuple(
      left_word | (right_word << left_width)
      for left_word, left_value in enumerate(left)
      if left_value == unit
      for right_word, right_value in enumerate(right)
      if right_value == inverse
    )
    if not rows:
      return None
    groups.append(rows)
    valid_rows.update(rows)
  positive = np.asarray([
    left_word | (right_word << left_width)
    for left_word, left_value in enumerate(left)
    for right_word, right_value in enumerate(right)
    if left_value >= 0 and right_value >= 0
    and (left_word | (right_word << left_width)) not in valid_rows
  ], dtype=np.int64)
  return positive, tuple(groups)


def expand_relation_with_auxiliary(
    positive_rows: np.ndarray,
    groups,
    original_width: int,
    auxiliary_bits: int,
):
  """Lift a semantic relation through free existential state coordinates.

  Invalid original rows must have positive energy for *every* state, while a
  valid semantic needs a zero at only one original/state representative.  The
  construction is exact and does not restrict the auxiliary functions.
  """
  if auxiliary_bits < 0:
    raise ValueError("auxiliary bit count must be nonnegative")
  if auxiliary_bits == 0:
    return np.asarray(positive_rows, dtype=np.int64), tuple(
      tuple(map(int, group)) for group in groups
    )
  states = tuple(range(1 << auxiliary_bits))
  expanded_positive = np.asarray([
    int(row) | (state << original_width)
    for row in positive_rows for state in states
  ], dtype=np.int64)
  expanded_groups = tuple(
    tuple(
      int(row) | (state << original_width)
      for row in group for state in states
    )
    for group in groups
  )
  return expanded_positive, expanded_groups


def flat_to_modular_coefficients(
    coefficients, original_width: int, auxiliary_bits: int,
) -> tuple[int, ...]:
  """Convert ordinary flat QUBO order to ``modular_qubo`` order."""
  total = original_width + auxiliary_bits
  coefficients = tuple(map(int, coefficients))
  expected = total * (total + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} flat coefficients")
  linear = coefficients[:total]
  pair_values = coefficients[total:-1]
  pairs = {}
  cursor = 0
  for first in range(total):
    for second in range(first + 1, total):
      pairs[first, second] = pair_values[cursor]
      cursor += 1
  return (
    *linear[:original_width],
    *(pairs[first, second]
      for first in range(original_width)
      for second in range(first + 1, original_width)),
    *(pairs[original, original_width + auxiliary]
      for auxiliary in range(auxiliary_bits)
      for original in range(original_width)),
    *linear[original_width:],
    *(pairs[original_width + first, original_width + second]
      for first in range(auxiliary_bits)
      for second in range(first + 1, auxiliary_bits)),
    coefficients[-1],
  )


def modular_to_flat_coefficients(
    coefficients, original_width: int, auxiliary_bits: int,
) -> tuple[int, ...]:
  """Convert ``modular_qubo`` coefficient order to ordinary flat order."""
  total = original_width + auxiliary_bits
  coefficients = tuple(map(int, coefficients))
  expected = total * (total + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} modular coefficients")
  cursor = 0
  linear = [0] * total
  pairs = {}
  linear[:original_width] = coefficients[cursor:cursor + original_width]
  cursor += original_width
  for first in range(original_width):
    for second in range(first + 1, original_width):
      pairs[first, second] = coefficients[cursor]
      cursor += 1
  for auxiliary in range(auxiliary_bits):
    for original in range(original_width):
      pairs[original, original_width + auxiliary] = coefficients[cursor]
      cursor += 1
  linear[original_width:] = coefficients[cursor:cursor + auxiliary_bits]
  cursor += auxiliary_bits
  for first in range(auxiliary_bits):
    for second in range(first + 1, auxiliary_bits):
      pairs[original_width + first, original_width + second] = coefficients[cursor]
      cursor += 1
  constant = coefficients[cursor]
  return (
    *linear,
    *(pairs[first, second]
      for first in range(total) for second in range(first + 1, total)),
    constant,
  )


def source_core_fixed_coefficients(
    source_record: dict,
    target_left_width: int,
    target_right_width: int,
    target_auxiliary_bits: int,
    *,
    allow_extra_auxiliary: bool = False,
) -> dict[int, int]:
  """Embed a source QUBO as the core of a one-coordinate-per-side lift."""
  source_left = len(source_record["left_basis"])
  source_right = len(source_record["right_basis"])
  source_original = source_left + source_right
  source_auxiliary = int(source_record.get("auxiliary_count", 0))
  if (
      target_left_width != source_left + 1
      or target_right_width != source_right + 1
      or (
        target_auxiliary_bits < source_auxiliary
        if allow_extra_auxiliary
        else target_auxiliary_bits != source_auxiliary
      )
  ):
    raise ValueError("source-core lift requires one new coordinate per side")
  source_flat = modular_to_flat_coefficients(
    source_record["coefficients"], source_original, source_auxiliary,
  )
  source_total = source_original + source_auxiliary
  target_original = target_left_width + target_right_width
  target_total = target_original + target_auxiliary_bits
  coordinate_map = (
    tuple(range(source_left))
    + tuple(target_left_width + bit for bit in range(source_right))
    + tuple(target_original + bit for bit in range(source_auxiliary))
  )

  def pair_index(total, first, second):
    return total + first * (2 * total - first - 1) // 2 + second - first - 1

  fixed = {
    coordinate_map[index]: source_flat[index]
    for index in range(source_total)
  }
  cursor = source_total
  for first in range(source_total):
    for second in range(first + 1, source_total):
      target_first, target_second = sorted((
        coordinate_map[first], coordinate_map[second]
      ))
      fixed[pair_index(target_total, target_first, target_second)] = (
        source_flat[cursor]
      )
      cursor += 1
  fixed[target_total * (target_total + 1) // 2] = source_flat[-1]
  return fixed


def source_boundary_fixed_coefficients(
    source_record: dict,
    target_left_width: int,
    target_right_width: int,
    target_auxiliary_bits: int,
) -> dict[int, int]:
  """Embed only the source affine hinge boundary in the lifted QUBO."""
  source_left = len(source_record["left_basis"])
  source_right = len(source_record["right_basis"])
  source_original = source_left + source_right
  source_auxiliary = int(source_record.get("auxiliary_count", 0))
  if source_auxiliary != 1 or target_auxiliary_bits != 1:
    raise ValueError("boundary transfer currently supports exactly one state")
  if target_left_width != source_left + 1 or target_right_width != source_right + 1:
    raise ValueError("source-boundary lift requires one new coordinate per side")
  source_flat = modular_to_flat_coefficients(
    source_record["coefficients"], source_original, 1,
  )
  source_total = source_original + 1
  target_original = target_left_width + target_right_width
  target_total = target_original + 1
  coordinate_map = (
    tuple(range(source_left))
    + tuple(target_left_width + bit for bit in range(source_right))
    + (target_original,)
  )

  def pair_index(total, first, second):
    return total + first * (2 * total - first - 1) // 2 + second - first - 1

  source_state = source_total - 1
  target_state = target_total - 1
  fixed = {target_state: source_flat[source_state]}
  for original in range(source_original):
    source_index = pair_index(source_total, original, source_state)
    target_original_index = coordinate_map[original]
    fixed[pair_index(
      target_total, target_original_index, target_state
    )] = source_flat[source_index]
  return fixed


def solve_shared_leaf_fixed_core(
    env, features, positive_rows, groups, *, coefficient_bound: int,
    fixed_coefficients: dict[int, int], relaxation_timeout: float,
    integer_timeout: float, seed: int,
):
  """One-shot exact selector model with a frozen source coefficient core."""
  import gurobipy as gp
  from gurobipy import GRB

  feature_count = features.shape[1]
  lower = np.full(feature_count, -coefficient_bound, dtype=float)
  upper = np.full(feature_count, coefficient_bound, dtype=float)
  for index, value in fixed_coefficients.items():
    lower[index] = upper[index] = value
  started = time.monotonic()
  for integer, timeout in ((False, relaxation_timeout), (True, integer_timeout)):
    model = gp.Model(env=env)
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.Presolve = 2
    model.Params.Seed = seed
    model.Params.TimeLimit = timeout
    if integer:
      model.Params.MIPFocus = 1
      model.Params.IntegralityFocus = 1
      model.Params.SolutionLimit = 1
    q = model.addMVar(
      feature_count, lb=lower, ub=upper,
      vtype=GRB.INTEGER if integer else GRB.CONTINUOUS, name="q",
    )
    model.addMConstr(features, q, GRB.GREATER_EQUAL, np.zeros(len(features)))
    if len(positive_rows):
      model.addMConstr(
        features[positive_rows], q, GRB.GREATER_EQUAL,
        np.ones(len(positive_rows)),
      )
    for group_index, group in enumerate(groups):
      group = np.asarray(group, dtype=np.int64)
      if len(group) == 1:
        model.addConstr(features[int(group[0])] @ q == 0)
      else:
        selectors = model.addMVar(
          len(group), vtype=GRB.BINARY,
          name=f"representative_{group_index}",
        )
        bounds = np.count_nonzero(features[group], axis=1) * coefficient_bound
        model.addConstr(features[group] @ q + bounds * selectors <= bounds)
        model.addConstr(selectors.sum() == 1)
    model.setObjective(0.0)
    model.optimize()
    if model.Status == GRB.INFEASIBLE:
      model.dispose()
      return (
        "bounded_unsat" if integer else "relaxation_unsat",
        None, time.monotonic() - started,
      )
    if integer and model.SolCount:
      candidate = tuple(map(int, np.rint(q.X)))
      model.dispose()
      if verify_shared_leaf(features, positive_rows, groups, candidate):
        return "sat", candidate, time.monotonic() - started
      return "unknown", None, time.monotonic() - started
    model.dispose()
  return "timeout", None, time.monotonic() - started


def choose_seeded_transversal(groups, seed: int):
  """Choose one deterministic, seed-varying raw row from every fiber."""
  return tuple((min(
    map(int, group),
    key=lambda row: (
      (((row ^ seed) * 0x9E3779B1 + seed) & 0xffffffff), row
    ),
  ),) for group in groups)


def choose_source_energy_transversal(
    groups, source_record: dict, target_left_width: int, seed: int,
):
  """Choose lifted rows closest to a source certificate's hinge geometry."""
  source_left_width = len(source_record["left_basis"])
  source_right_width = len(source_record["right_basis"])
  if target_left_width != source_left_width + 1:
    raise ValueError("source-energy transfer expects one new left coordinate")
  coefficients = tuple(map(int, source_record["coefficients"]))
  auxiliary_bits = int(source_record.get(
    "auxiliary_count", source_record.get("auxiliary_bits", 0)
  ))
  left_mask = (1 << source_left_width) - 1
  right_mask = (1 << source_right_width) - 1

  def score(row: int):
    left_word = row & ((1 << target_left_width) - 1)
    right_word = row >> target_left_width
    old_row = (left_word & left_mask) | (
      (right_word & right_mask) << source_left_width
    )
    original = tuple(
      (old_row >> bit) & 1
      for bit in range(source_left_width + source_right_width)
    )
    energy = min(
      qubo_energy(
        coefficients, original,
        tuple((state >> bit) & 1 for bit in range(auxiliary_bits)),
      )
      for state in range(1 << auxiliary_bits)
    )
    tie = (((row ^ seed) * 0x9E3779B1 + seed) & 0xffffffff)
    return energy, tie, row

  return tuple((min(map(int, group), key=score),) for group in groups)


def load_lift_source(
    path: Path,
    source_modulus: int,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
):
  """Load a verified bounded record matching the two basis prefixes."""
  text = path.read_text(encoding="utf-8")
  stripped = text.lstrip()
  if stripped.startswith("{"):
    parsed = json.loads(text)
    candidates = parsed.get("entries", ()) if "entries" in parsed else (parsed,)
  else:
    candidates = (
      json.loads(line) for line in text.splitlines() if line.strip()
    )
  for record in candidates:
    relation = record.get("relation")
    if (
        record.get("modulus") == source_modulus
        and (record.get("mode") == "product" or relation == "fixed_product"
             or "mode" not in record and relation is None)
        and record.get("target") == 1
        and tuple(record.get("left_basis", ())) == left_basis
        and tuple(record.get("right_basis", ())) == right_basis
    ):
      return record
  raise ValueError("no matching bounded lift-source certificate was found")


def lifted_section_groups(
    target_modulus: int,
    source_record: dict,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
):
  """Transfer a source certificate's zero sections through one radix lift.

  Each target basis is the source basis followed by ``target-source``.  A
  target residue therefore has at most two inherited codewords: one without
  the new bit and one representing ``residue-delta`` with it.  Source zero
  rows restrict the unit sections; endpoint residues use their unique exact
  integer representations.  Returned groups are subsets of the full target
  semantic fibers, so a SAT result is globally valid while UNSAT is only a
  restriction result.
  """
  source_modulus = int(source_record["modulus"])
  source_left = tuple(map(int, source_record["left_basis"]))
  source_right = tuple(map(int, source_record["right_basis"]))
  if (
      left_basis[:-1] != source_left or right_basis[:-1] != source_right
      or left_basis[-1] != target_modulus - source_modulus
      or right_basis[-1] != target_modulus - source_modulus
  ):
    raise ValueError("target bases are not the one-coordinate modulus lift")
  left_width, right_width = len(source_left), len(source_right)
  source_total = left_width + right_width
  left_table = tuple(
    sum(weight * ((word >> bit) & 1)
        for bit, weight in enumerate(source_left)) % source_modulus
    for word in range(1 << left_width)
  )
  right_table = tuple(
    sum(weight * ((word >> bit) & 1)
        for bit, weight in enumerate(source_right)) % source_modulus
    for word in range(1 << right_width)
  )
  source_relation = relation_from_tables(
    source_modulus, left_table, right_table
  )
  if source_relation is None:
    raise ValueError("source certificate does not cover every unit")
  _, source_groups = source_relation
  left_sections = {residue: set() for residue in range(source_modulus)}
  right_sections = {residue: set() for residue in range(source_modulus)}
  if source_record.get("zero_witnesses"):
    for witness in source_record["zero_witnesses"]:
      semantic = tuple(map(int, witness["semantic"]))
      original = tuple(map(int, witness["original"]))
      left_word = sum(
        bit << index for index, bit in enumerate(original[:left_width])
      )
      right_word = sum(
        bit << index for index, bit in enumerate(original[left_width:])
      )
      left_sections[semantic[0]].add(left_word)
      right_sections[semantic[1]].add(right_word)
  else:
    row_ids = np.arange(1 << source_total, dtype=np.uint64)
    shifts = np.arange(source_total, dtype=np.uint64)
    bits = ((row_ids[:, None] >> shifts[None, :]) & 1).astype(np.int8)
    source_features = qubo_features(bits)
    source_auxiliary_bits = int(source_record.get(
      "auxiliary_count", source_record.get("auxiliary_bits", 0)
    ))
    if source_auxiliary_bits:
      raise ValueError(
        "stateful lift sources without explicit zero witnesses are unsupported"
      )
    coefficients = np.asarray(modular_to_flat_coefficients(
      source_record["coefficients"], source_total, 0,
    ), dtype=np.int64)
    energies = source_features @ coefficients
    source_units = tuple(
      unit for unit in range(1, source_modulus)
      if math.gcd(unit, source_modulus) == 1
    )
    for unit, group in zip(source_units, source_groups):
      inverse = pow(unit, -1, source_modulus)
      for row in group:
        row = int(row)
        if energies[row] == 0:
          left_sections[unit].add(row & ((1 << left_width) - 1))
          right_sections[inverse].add(row >> left_width)

  def exact_words(basis, integer_value):
    return {
      word for word in range(1 << len(basis))
      if sum(weight * ((word >> bit) & 1)
             for bit, weight in enumerate(basis)) == integer_value
    }

  delta = target_modulus - source_modulus

  def lifted_codes(residue, basis, sections):
    width = len(basis)
    result = set()
    for high_bit in (0, 1):
      integer_value = residue - high_bit * delta
      if not 0 <= integer_value <= source_modulus:
        continue
      candidates = exact_words(basis, integer_value)
      if 0 < integer_value < source_modulus:
        candidates &= sections[integer_value]
      result.update(
        word | (high_bit << width) for word in candidates
      )
    return tuple(sorted(result))

  groups = []
  target_left_width = len(left_basis)
  for unit in range(1, target_modulus):
    if math.gcd(unit, target_modulus) != 1:
      continue
    inverse = pow(unit, -1, target_modulus)
    left_codes = lifted_codes(unit, source_left, left_sections)
    right_codes = lifted_codes(inverse, source_right, right_sections)
    rows = tuple(
      left_word | (right_word << target_left_width)
      for left_word in left_codes for right_word in right_codes
    )
    if not rows:
      return None
    groups.append(rows)
  return tuple(groups)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int)
  parser.add_argument("--left-width", type=int)
  parser.add_argument("--right-width", type=int)
  parser.add_argument("--states", type=int, default=2)
  parser.add_argument("--alphabet", default="-1,0,1")
  parser.add_argument("--base", type=int, default=2)
  parser.add_argument(
    "--left-weights",
    help="comma-separated positional weights; enables state-dependent radix recoding",
  )
  parser.add_argument("--right-weights")
  parser.add_argument(
    "--left-basis",
    help="fixed comma-separated radix for punctured-affine offset enumeration",
  )
  parser.add_argument(
    "--right-basis",
    help="fixed comma-separated radix for punctured-affine offset enumeration",
  )
  parser.add_argument(
    "--punctured-affine", action="store_true",
    help="enumerate every affine offset, pinning only the zero word to zero",
  )
  parser.add_argument(
    "--complete-bases", action="store_true",
    help="enumerate every sorted complete-partition basis at each width",
  )
  parser.add_argument(
    "--punctured-offsets",
    help="optional comma-separated offset subset (default: every residue)",
  )
  parser.add_argument(
    "--terminal-weight", type=int,
    help="terminal-state weight (use 0 for no terminal correction)",
  )
  parser.add_argument(
    "--constrained-languages", action="store_true",
    help="enumerate terminal-state acceptance masks; rejected words are globally illegal",
  )
  parser.add_argument(
    "--pairs", choices=("same", "cartesian"), default="same"
  )
  parser.add_argument("--maximum-decoders", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument(
    "--all-sat", action="store_true",
    help="continue after verified SAT certificates instead of stopping",
  )
  parser.add_argument("--checkpoint-every", type=int, default=100)
  parser.add_argument(
    "--backend", choices=(
      "selector", "benders", "lifted-selector", "lifted-section",
    ),
    default="selector",
  )
  parser.add_argument("--lifted-section-catalog", type=Path)
  parser.add_argument("--lifted-section-modulus", type=int)
  parser.add_argument(
    "--only-pair-indices",
    help="comma-separated global pair indices to run after semantic enumeration",
  )
  parser.add_argument(
    "--decoder-index-pairs",
    help="comma-separated left:right decoder indices; avoids traversing a Cartesian product",
  )
  parser.add_argument("--relaxation-timeout", type=float, default=1.0)
  parser.add_argument("--integer-timeout", type=float, default=2.0)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument(
    "--auxiliary-bits", type=int, default=0,
    help="free existential leaf-state bits (not radix coordinates)",
  )
  parser.add_argument(
    "--fixed-transversal", action="store_true",
    help="choose one seed-dependent raw representative per semantic before solving",
  )
  parser.add_argument(
    "--source-energy-transversal", action="store_true",
    help="choose lifted representatives by the source certificate's projected energy",
  )
  parser.add_argument(
    "--freeze-source-core", action="store_true",
    help="freeze every source coefficient not incident to the two new radix bits",
  )
  parser.add_argument(
    "--freeze-source-boundary", action="store_true",
    help="freeze only the source state's affine energy-difference boundary",
  )
  parser.add_argument(
    "--warm-source-core", action="store_true",
    help=(
      "use the lifted source coefficients as a repairable MIP start; unlike "
      "--freeze-source-core, every target coefficient remains free"
    ),
  )
  parser.add_argument(
    "--benders-integer-timeout", type=float,
    help="integer theory timeout, separately from LP/IIS core extraction",
  )
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  alphabet = tuple(dict.fromkeys(map(int, args.alphabet.split(","))))
  left_width = args.left_width if args.left_width is not None else args.width
  right_width = args.right_width if args.right_width is not None else args.width
  if left_width is None or right_width is None:
    parser.error("supply --width or both --left-width/--right-width")
  if not alphabet or left_width < 1 or right_width < 1 or args.states < 1 or args.base < 2:
    parser.error("nonempty alphabet, positive width/states, and base>=2 required")
  if args.coefficient_bound < 1:
    parser.error("coefficient bound must be positive")
  if args.auxiliary_bits < 0:
    parser.error("auxiliary bit count must be nonnegative")
  if args.fixed_transversal and args.source_energy_transversal:
    parser.error("choose at most one transversal restriction")
  if args.freeze_source_core and args.freeze_source_boundary:
    parser.error("choose at most one source coefficient restriction")
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("require 0 <= shard-index < shard-count")
  only_pair_indices = (
    set(map(int, args.only_pair_indices.split(",")))
    if args.only_pair_indices else None
  )
  decoder_index_pairs = None
  if args.decoder_index_pairs:
    decoder_index_pairs = tuple(
      tuple(map(int, pair.split(":")))
      for pair in args.decoder_index_pairs.split(",")
    )
    if any(len(pair) != 2 for pair in decoder_index_pairs):
      parser.error("decoder index pairs must have form left:right")

  def parse_weights(text, expected_width):
    if text is None:
      return None
    values = tuple(map(int, text.split(",")))
    if len(values) != expected_width:
      parser.error("each positional weight list must match --width")
    return values

  left_weights = parse_weights(args.left_weights, left_width)
  right_weights = parse_weights(args.right_weights, right_width)
  if (left_weights is None) != (right_weights is None):
    parser.error("supply both --left-weights and --right-weights")

  left_basis = parse_weights(args.left_basis, left_width)
  right_basis = parse_weights(args.right_basis, right_width)
  if args.punctured_affine and (left_basis is None or right_basis is None):
    if not args.complete_bases:
      parser.error("--punctured-affine requires fixed bases or --complete-bases")
  if not args.punctured_affine and (left_basis is not None or right_basis is not None):
    parser.error("--left-basis/--right-basis require --punctured-affine")
  if args.complete_bases and not args.punctured_affine:
    parser.error("--complete-bases requires --punctured-affine")
  if args.complete_bases and (left_basis is not None or right_basis is not None):
    parser.error("choose fixed bases or --complete-bases, not both")
  punctured_offsets = (
    tuple(dict.fromkeys(int(value) % args.modulus
                        for value in args.punctured_offsets.split(",")))
    if args.punctured_offsets else None
  )
  lift_source = None
  needs_lift_source = (
    args.backend.startswith("lifted-") or args.source_energy_transversal
    or args.freeze_source_core or args.freeze_source_boundary
    or args.warm_source_core
  )
  if needs_lift_source:
    if (
        args.lifted_section_catalog is None
        or args.lifted_section_modulus is None
        or left_basis is None or right_basis is None
    ):
      parser.error(
        "source transfer requires a source catalog/modulus and fixed bases"
      )
    lift_source = load_lift_source(
      args.lifted_section_catalog, args.lifted_section_modulus,
      left_basis[:-1], right_basis[:-1],
    )

  enumeration_started = time.monotonic()
  if args.punctured_affine:
    left_bases = (
      complete_partition_bases(args.modulus, left_width)
      if args.complete_bases else (left_basis,)
    )
    right_bases = (
      complete_partition_bases(args.modulus, right_width)
      if args.complete_bases else (right_basis,)
    )
    left_decoders = [
      decoder
      for basis in left_bases
      for decoder in enumerate_punctured_affine_tables(
        args.modulus, basis, punctured_offsets,
      )
    ]
    right_decoders = [
      decoder
      for basis in right_bases
      for decoder in enumerate_punctured_affine_tables(
        args.modulus, basis, punctured_offsets,
      )
    ]
  else:
    left_decoders = list(enumerate_decoder_tables(
      args.modulus, left_width, args.states, alphabet, args.base,
      left_weights, args.terminal_weight, args.constrained_languages,
    ))
    right_decoders = list(enumerate_decoder_tables(
      args.modulus, right_width, args.states, alphabet, args.base,
      right_weights, args.terminal_weight, args.constrained_languages,
    ))
  sort_key = lambda item: (
    item["states"], item["multiplicity"], item["table"],
  )
  left_decoders.sort(key=sort_key)
  right_decoders.sort(key=sort_key)
  if args.maximum_decoders:
    left_decoders = left_decoders[:args.maximum_decoders]
    right_decoders = right_decoders[:args.maximum_decoders]
  enumeration_seconds = time.monotonic() - enumeration_started

  if decoder_index_pairs is not None:
    pair_iterator = (
      (left_decoders[left_index], right_decoders[right_index])
      for left_index, right_index in decoder_index_pairs
    )
  else:
    pair_iterator = (
      zip(left_decoders, right_decoders)
      if args.pairs == "same"
      else itertools.product(left_decoders, right_decoders)
    )
  original_width = left_width + right_width
  total_width = original_width + args.auxiliary_bits
  row_ids = np.arange(1 << total_width, dtype=np.uint64)
  shifts = np.arange(total_width, dtype=np.uint64)
  bits = ((row_ids[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.start()
  records = []

  def write_payload(status: str) -> None:
    payload = {
      "format": "cryptoqubo.weighted-transducer-leaf.v1",
      "status": status,
      "modulus": args.modulus,
      "target": 1,
      "width": args.width,
      "left_width": left_width,
      "right_width": right_width,
      "maximum_states": args.states,
      "alphabet": alphabet,
      "base": args.base,
      "left_position_weights": left_weights,
      "right_position_weights": right_weights,
      "terminal_weight": args.terminal_weight,
      "punctured_affine": args.punctured_affine,
      "complete_bases": args.complete_bases,
      "punctured_offsets": punctured_offsets,
      "left_basis": left_basis,
      "right_basis": right_basis,
      "constrained_languages": args.constrained_languages,
      "pair_mode": args.pairs,
      "shard_count": args.shard_count,
      "shard_index": args.shard_index,
      "all_sat": args.all_sat,
      "backend": args.backend,
      "coefficient_bound": args.coefficient_bound,
      "radix_variables": original_width,
      "auxiliary_bits": args.auxiliary_bits,
      "total_variables": total_width,
      "fixed_transversal": args.fixed_transversal,
      "source_energy_transversal": args.source_energy_transversal,
      "freeze_source_core": args.freeze_source_core,
      "freeze_source_boundary": args.freeze_source_boundary,
      "only_pair_indices": sorted(only_pair_indices or ()),
      "decoder_index_pairs": decoder_index_pairs or (),
      "left_decoder_count": len(left_decoders),
      "right_decoder_count": len(right_decoders),
      "enumeration_seconds": enumeration_seconds,
      "records": records,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)

  try:
    for index, (left, right) in enumerate(pair_iterator):
      if index % args.shard_count != args.shard_index:
        continue
      if only_pair_indices is not None and index not in only_pair_indices:
        continue
      relation = relation_from_tables(
        args.modulus, left["table"], right["table"]
      )
      if relation is None:
        continue
      positive, groups = relation
      solve_groups = groups
      if args.backend.startswith("lifted-"):
        if left.get("offset") != 0 or right.get("offset") != 0:
          continue
        solve_groups = lifted_section_groups(
          args.modulus, lift_source,
          tuple(left["basis"]), tuple(right["basis"]),
        )
        if solve_groups is None:
          continue
      if args.fixed_transversal:
        solve_groups = choose_seeded_transversal(
          solve_groups, args.seed + index,
        )
      elif args.source_energy_transversal:
        if lift_source is None:
          raise ValueError("source-energy transversal requires a lift source")
        solve_groups = choose_source_energy_transversal(
          solve_groups, lift_source, left_width, args.seed + index,
        )
      full_positive, full_groups = expand_relation_with_auxiliary(
        positive, groups, original_width, args.auxiliary_bits,
      )
      solve_positive, solve_groups = expand_relation_with_auxiliary(
        positive, solve_groups, original_width, args.auxiliary_bits,
      )
      fixed_core = None
      if args.freeze_source_core:
        if lift_source is None:
          raise ValueError("frozen source core requires a lift source")
        fixed_core = source_core_fixed_coefficients(
          lift_source, left_width, right_width, args.auxiliary_bits,
        )
      elif args.freeze_source_boundary:
        if lift_source is None:
          raise ValueError("frozen source boundary requires a lift source")
        fixed_core = source_boundary_fixed_coefficients(
          lift_source, left_width, right_width, args.auxiliary_bits,
        )
      warm_core = None
      if args.warm_source_core:
        if lift_source is None:
          raise ValueError("warm source core requires a lift source")
        warm_core = source_core_fixed_coefficients(
          lift_source, left_width, right_width, args.auxiliary_bits,
          allow_extra_auxiliary=True,
        )
      if fixed_core is not None:
        status, coefficients, seconds = solve_shared_leaf_fixed_core(
          env, features, solve_positive, solve_groups,
          coefficient_bound=args.coefficient_bound,
          fixed_coefficients=fixed_core,
          relaxation_timeout=args.relaxation_timeout,
          integer_timeout=args.integer_timeout,
          seed=args.seed + index,
        )
        iterations = None
      elif args.backend in ("benders", "lifted-section"):
        status, coefficients, seconds, iterations = solve_shared_leaf_benders(
          env, features, solve_positive, solve_groups,
          coefficient_bound=args.coefficient_bound,
          wall_time=args.integer_timeout,
          subproblem_timeout=args.relaxation_timeout,
          integer_subproblem_timeout=args.benders_integer_timeout,
          seed=args.seed + index,
        )
      else:
        status, coefficients, seconds = solve_shared_leaf(
          env, features, solve_positive, solve_groups,
          args.relaxation_timeout, args.integer_timeout, args.seed + index,
          args.coefficient_bound,
          warm_core,
        )
        iterations = None
      if args.backend.startswith("lifted-") and status != "sat":
        status = f"section_{status}"
      record = {
        "pair_index": index,
        "status": status,
        "seconds": seconds,
        "left_decoder": left,
        "right_decoder": right,
        "coefficients": list(coefficients or ()),
        "modular_coefficients": (
          list(flat_to_modular_coefficients(
            coefficients, original_width, args.auxiliary_bits,
          )) if coefficients is not None else []
        ),
        "benders_iterations": iterations,
        "restricted_group_sizes": (
          [len(group) for group in solve_groups]
          if args.backend.startswith("lifted-") else []
        ),
      }
      # Tuples are JSON serializable, but keeping the emitted format explicit
      # makes downstream certificate readers simpler.
      records.append(record)
      if args.checkpoint_every and len(records) % args.checkpoint_every == 0:
        write_payload("running")
      if status == "sat":
        assert coefficients is not None
        assert verify_shared_leaf(
          features, full_positive, full_groups, coefficients
        )
        energies = features @ np.asarray(coefficients, dtype=np.int64)
        record["zero_witnesses"] = []
        for semantic_index, group in enumerate(full_groups):
          row = next(int(row) for row in group if energies[int(row)] == 0)
          original = row & ((1 << original_width) - 1)
          auxiliary = row >> original_width
          unit = tuple(
            value for value in range(1, args.modulus)
            if math.gcd(value, args.modulus) == 1
          )[semantic_index]
          record["zero_witnesses"].append({
            "semantic": [unit, pow(unit, -1, args.modulus)],
            "original": [
              (original >> bit) & 1 for bit in range(original_width)
            ],
            "auxiliary": [
              (auxiliary >> bit) & 1
              for bit in range(args.auxiliary_bits)
            ],
          })
        if not args.all_sat:
          break
  finally:
    env.dispose()

  write_payload("complete")
  counts = {}
  for record in records:
    counts[record["status"]] = counts.get(record["status"], 0) + 1
  print(json.dumps({
    "modulus": args.modulus,
    "left_decoders": len(left_decoders),
    "right_decoders": len(right_decoders),
    "records": len(records),
    "statuses": counts,
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
