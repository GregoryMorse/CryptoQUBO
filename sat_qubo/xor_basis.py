"""Fast Pareto optimization of equivalent affine GF(2) row bases."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass

from .cnf_tools import MULTIXNOR, MULTIXOR


def bit_positions(value):
  while value:
    bit = value & -value
    yield bit.bit_length() - 1
    value ^= bit


def direct_xor_auxiliaries(weight):
  return 0 if weight <= 1 else (weight - 1).bit_length() - 1


def xor_partition_widths(weight, partition_limit=None):
  if partition_limit is None:
    return (weight,)
  widths = []
  while weight > partition_limit:
    widths.append(partition_limit)
    weight = weight - partition_limit + 2
  widths.append(weight)
  return tuple(widths)


def xor_auxiliaries(weight, partition_limit=None):
  widths = xor_partition_widths(weight, partition_limit)
  return (
    sum(direct_xor_auxiliaries(width) for width in widths)
    + len(widths) - 1
  )


def direct_xor_proxy(weight):
  auxiliaries = direct_xor_auxiliaries(weight)
  return (
    weight * (weight + 1) // 2
    + weight * auxiliaries
    + auxiliaries * (auxiliaries + 1) // 2
  )


def xor_proxy(weight, partition_limit=None):
  return sum(
    direct_xor_proxy(width)
    for width in xor_partition_widths(weight, partition_limit)
  )


def xor_auxiliary_quadratic_terms(weight, partition_limit=None):
  if partition_limit is None:
    auxiliaries = direct_xor_auxiliaries(weight)
    return weight * auxiliaries + auxiliaries * (auxiliaries - 1) // 2
  internal_terms = 0
  original_flags = [True] * weight
  while len(original_flags) > partition_limit:
    encoded = [False] + original_flags[:partition_limit - 1]
    width = len(encoded)
    auxiliaries = direct_xor_auxiliaries(width)
    original_count = sum(encoded)
    internal_terms += (
      width * (width - 1) // 2
      + width * auxiliaries
      + auxiliaries * (auxiliaries - 1) // 2
      - original_count * (original_count - 1) // 2
    )
    original_flags = original_flags[partition_limit - 1:] + [False]
  width = len(original_flags)
  auxiliaries = direct_xor_auxiliaries(width)
  original_count = sum(original_flags)
  internal_terms += (
    width * (width - 1) // 2
    + width * auxiliaries
    + auxiliaries * (auxiliaries - 1) // 2
    - original_count * (original_count - 1) // 2
  )
  return internal_terms


@dataclass(frozen=True, order=True)
class ProxyCost:
  auxiliaries: int
  terms: int
  weight: int


@dataclass(frozen=True, order=True)
class ExactCost:
  auxiliaries: int
  quadratic_terms: int
  weight: int


@dataclass
class ComponentResult:
  best_cost: ExactCost
  best_rows: list
  best_parities: list
  unconstrained_cost: ExactCost
  unconstrained_rows: list
  unconstrained_parities: list


def proxy_cost(rows, partition_limit=None):
  weights = [row.bit_count() for row in rows]
  return ProxyCost(
    sum(xor_auxiliaries(weight, partition_limit) for weight in weights),
    sum(xor_proxy(weight, partition_limit) for weight in weights),
    sum(weights),
  )


def row_components(rows, variable_count):
  parents = list(range(len(rows)))
  sizes = [1] * len(rows)

  def find(index):
    while parents[index] != index:
      parents[index] = parents[parents[index]]
      index = parents[index]
    return index

  def union(left, right):
    left, right = find(left), find(right)
    if left == right:
      return
    if sizes[left] < sizes[right]:
      left, right = right, left
    parents[right] = left
    sizes[left] += sizes[right]

  first_row = [-1] * variable_count
  for row_index, row in enumerate(rows):
    for position in bit_positions(row):
      if first_row[position] < 0:
        first_row[position] = row_index
      else:
        union(row_index, first_row[position])
  components = {}
  for row_index in range(len(rows)):
    components.setdefault(find(row_index), []).append(row_index)
  return sorted(components.values(), key=len, reverse=True)


def row_variable_bqm(
  row,
  parity,
  preferred_output,
  labels,
  partition_limit=None,
):
  output_position = (
    preferred_output
    if row & (1 << preferred_output)
    else next(bit_positions(row))
  )
  output = labels[output_position]
  inputs = [
    position
    for position in bit_positions(row)
    if position != output_position
  ]
  ordered_positions = inputs + [output_position]
  quadratic = {}

  def add_original_pairs(positions):
    originals = [position for position in positions if position is not None]
    for left_index, left_position in enumerate(originals):
      left = labels[left_position]
      for right_position in originals[left_index + 1:]:
        right = labels[right_position]
        key = (right, left) if left > right else (left, right)
        coefficient = (
          2 if parity else -2
        ) if output_position in (left_position, right_position) else 2
        quadratic[key] = coefficient

  if partition_limit is None:
    add_original_pairs(ordered_positions)
  else:
    positions = ordered_positions
    while len(positions) > partition_limit:
      add_original_pairs(positions[:partition_limit - 1])
      positions = positions[partition_limit - 1:] + [None]
    add_original_pairs(positions)
  return quadratic


def merge_bqm(target, contribution, sign=1):
  for key, coefficient in contribution.items():
    updated = target.get(key, 0) + sign * coefficient
    if updated:
      target[key] = updated
    else:
      target.pop(key, None)


def quadratic_delta(aggregate, old, new):
  delta = 0
  for key in old.keys() | new.keys():
    before = aggregate.get(key, 0)
    after = before - old.get(key, 0) + new.get(key, 0)
    delta += int(after != 0) - int(before != 0)
  return delta


def random_bit_position(value, rng):
  selected = rng.randrange(value.bit_count())
  for index, position in enumerate(bit_positions(value)):
    if index == selected:
      return position
  raise AssertionError("nonempty row had no bit")


def search_component(
  starting_rows,
  starting_parities,
  preferred_outputs,
  labels,
  background,
  *,
  iterations,
  seed,
  candidates=16,
  tabu_tenure=31,
  auxiliary_barrier=2,
  partition_limit=None,
):
  rng = random.Random(seed)
  rows = starting_rows.copy()
  parities = starting_parities.copy()
  incidence = [set() for _ in range(max(row.bit_length() for row in rows))]
  for row_index, row in enumerate(rows):
    for position in bit_positions(row):
      incidence[position].add(row_index)
  contributions = [
    row_variable_bqm(
      row,
      parity,
      preferred_outputs[index],
      labels,
      partition_limit,
    )
    for index, (row, parity) in enumerate(zip(rows, parities))
  ]
  aggregate = background.copy()
  for contribution in contributions:
    merge_bqm(aggregate, contribution)
  current = ExactCost(
    sum(xor_auxiliaries(row.bit_count(), partition_limit) for row in rows),
    len(aggregate) + sum(
      xor_auxiliary_quadratic_terms(row.bit_count(), partition_limit)
      for row in rows
    ),
    sum(row.bit_count() for row in rows),
  )
  starting = current
  current_proxy = proxy_cost(rows, partition_limit)
  best_proxy = current_proxy
  best = current
  best_rows, best_parities = rows.copy(), parities.copy()
  unconstrained = current
  unconstrained_rows = rows.copy()
  unconstrained_parities = parities.copy()
  maximum_weight = max(row.bit_count() for row in rows) * 2
  tabu_until = {}

  for iteration in range(iterations):
    progress = iteration / max(1, iterations - 1)
    secondary_temperature = 2500.0 * math.pow(1.0 / 2500.0, progress)
    auxiliary_temperature = 0.5 * math.pow(0.02, progress)
    target = rng.randrange(len(rows))
    sources = set()
    attempts = 0
    while len(sources) < candidates and attempts < candidates * 8:
      attempts += 1
      sharing = incidence[random_bit_position(rows[target], rng)]
      if len(sharing) > 1:
        source = rng.choice(tuple(sharing))
        if source != target:
          sources.add(source)
    old_row = rows[target]
    old_weight = old_row.bit_count()
    old_auxiliaries = xor_auxiliaries(old_weight, partition_limit)
    old_proxy_terms = xor_proxy(old_weight, partition_limit)
    proposals = []
    for source in sources:
      new_row = old_row ^ rows[source]
      new_weight = new_row.bit_count()
      if not new_row or new_weight > maximum_weight:
        continue
      proposed_proxy = ProxyCost(
        current_proxy.auxiliaries
        + xor_auxiliaries(new_weight, partition_limit) - old_auxiliaries,
        current_proxy.terms
        + xor_proxy(new_weight, partition_limit) - old_proxy_terms,
        current_proxy.weight + new_weight - old_weight,
      )
      is_tabu = tabu_until.get((target, source), -1) > iteration
      if is_tabu and not proposed_proxy < best_proxy:
        continue
      proposals.append((proposed_proxy, source, new_row))
    if not proposals:
      continue
    proposed_proxy, source, new_row = min(proposals)
    auxiliary_delta = proposed_proxy.auxiliaries - current_proxy.auxiliaries
    secondary_delta = proposed_proxy.terms - current_proxy.terms
    if proposed_proxy < current_proxy:
      accept = True
    elif proposed_proxy.auxiliaries > best_proxy.auxiliaries + auxiliary_barrier:
      accept = False
    elif auxiliary_delta > 0:
      probability = math.exp(-auxiliary_delta / auxiliary_temperature)
      if secondary_delta > 0:
        probability *= math.exp(-secondary_delta / secondary_temperature)
      accept = rng.random() < probability
    else:
      if secondary_delta == 0:
        secondary_delta = proposed_proxy.weight - current_proxy.weight
      accept = secondary_delta <= 0 or rng.random() < math.exp(
        -secondary_delta / secondary_temperature
      )
    if not accept:
      continue

    new_parity = parities[target] ^ parities[source]
    new_contribution = row_variable_bqm(
      new_row,
      new_parity,
      preferred_outputs[target],
      labels,
      partition_limit,
    )
    new_weight = new_row.bit_count()
    proposed = ExactCost(
      current.auxiliaries
      + xor_auxiliaries(new_weight, partition_limit) - old_auxiliaries,
      current.quadratic_terms
      + quadratic_delta(aggregate, contributions[target], new_contribution)
      + xor_auxiliary_quadratic_terms(new_weight, partition_limit)
      - xor_auxiliary_quadratic_terms(old_weight, partition_limit),
      current.weight + new_weight - old_weight,
    )
    merge_bqm(aggregate, contributions[target], -1)
    merge_bqm(aggregate, new_contribution)
    contributions[target] = new_contribution
    for position in bit_positions(rows[source]):
      if target in incidence[position]:
        incidence[position].remove(target)
      else:
        incidence[position].add(target)
    rows[target] = new_row
    parities[target] = new_parity
    current, current_proxy = proposed, proposed_proxy
    tabu_until[(target, source)] = iteration + tabu_tenure
    if current_proxy < best_proxy:
      best_proxy = current_proxy
    if current < unconstrained:
      unconstrained = current
      unconstrained_rows = rows.copy()
      unconstrained_parities = parities.copy()
    if current.quadratic_terms <= starting.quadratic_terms and current < best:
      best = current
      best_rows = rows.copy()
      best_parities = parities.copy()
  return ComponentResult(
    best, best_rows, best_parities,
    unconstrained, unconstrained_rows, unconstrained_parities,
  )


def optimize_xor_submap(
  submap,
  background_bqm,
  *,
  iterations,
  seed,
  partition_limit=None,
):
  relations = [
    relation for relation in submap
    if relation[1][0] in (MULTIXOR, MULTIXNOR)
  ]
  if iterations <= 0 or len(relations) < 2:
    return submap
  row_sets = [
    set(relation[1][1][1]) | {relation[0][0]}
    for relation in relations
  ]
  labels = sorted(
    {variable for row in row_sets for variable in row},
    key=lambda variable: (type(variable).__name__, repr(variable)),
  )
  positions = {variable: index for index, variable in enumerate(labels)}
  rows = [
    sum(1 << positions[variable] for variable in row)
    for row in row_sets
  ]
  parities = [
    relation[1][0] == MULTIXNOR
    for relation in relations
  ]
  outputs = [positions[relation[0][0]] for relation in relations]
  components = row_components(rows, len(labels))
  nontrivial_components = [
    component for component in components if len(component) > 1
  ]
  distributed_budget = len(nontrivial_components) > 2
  nontrivial_rows = sum(map(len, nontrivial_components))
  component_choices = []
  baseline_total = ExactCost(0, 0, 0)
  best_total = ExactCost(0, 0, 0)
  unconstrained_total = ExactCost(0, 0, 0)

  for component_number, component in enumerate(components, start=1):
    component_rows = [rows[index] for index in component]
    component_parities = [parities[index] for index in component]
    component_outputs = [outputs[index] for index in component]
    component_variables = {
      labels[position]
      for row in component_rows
      for position in bit_positions(row)
    }
    background = {
      key: coefficient
      for key, coefficient in background_bqm.items()
      if key[0] != key[1]
      and key[0] in component_variables
      and key[1] in component_variables
    }
    result = search_component(
      component_rows,
      component_parities,
      component_outputs,
      labels,
      background,
      iterations=(
        max(100, iterations * len(component) // nontrivial_rows)
        if distributed_budget and len(component) > 1
        else iterations if len(component) > 1
        else 0
      ),
      seed=seed + component_number * 100,
      partition_limit=partition_limit,
    )
    baseline = search_component(
      component_rows,
      component_parities,
      component_outputs,
      labels,
      background,
      iterations=0,
      seed=0,
      partition_limit=partition_limit,
    ).best_cost
    component_choices.append((component, result))
    baseline_total = ExactCost(
      baseline_total.auxiliaries + baseline.auxiliaries,
      baseline_total.quadratic_terms + baseline.quadratic_terms,
      baseline_total.weight + baseline.weight,
    )
    best_total = ExactCost(
      best_total.auxiliaries + result.best_cost.auxiliaries,
      best_total.quadratic_terms + result.best_cost.quadratic_terms,
      best_total.weight + result.best_cost.weight,
    )
    unconstrained_total = ExactCost(
      unconstrained_total.auxiliaries + result.unconstrained_cost.auxiliaries,
      unconstrained_total.quadratic_terms
      + result.unconstrained_cost.quadratic_terms,
      unconstrained_total.weight + result.unconstrained_cost.weight,
    )

  use_unconstrained = (
    unconstrained_total.quadratic_terms <= baseline_total.quadratic_terms
    and unconstrained_total < best_total
  )
  optimized_rows, optimized_parities = rows.copy(), parities.copy()
  for component, result in component_choices:
    selected_rows = (
      result.unconstrained_rows if use_unconstrained else result.best_rows
    )
    selected_parities = (
      result.unconstrained_parities
      if use_unconstrained else result.best_parities
    )
    for local_index, relation_index in enumerate(component):
      optimized_rows[relation_index] = selected_rows[local_index]
      optimized_parities[relation_index] = selected_parities[local_index]

  optimized = list(submap)
  relation_index = 0
  for submap_index, relation in enumerate(optimized):
    if relation[1][0] not in (MULTIXOR, MULTIXNOR):
      continue
    row = optimized_rows[relation_index]
    output = relation[0][0]
    if not row & (1 << positions[output]):
      output = labels[next(bit_positions(row))]
    inputs = tuple(
      labels[position]
      for position in bit_positions(row)
      if labels[position] != output
    )
    marker = MULTIXNOR if optimized_parities[relation_index] else MULTIXOR
    optimized[submap_index] = (
      (output,),
      (marker, (relation[1][1][0], inputs)),
    )
    relation_index += 1
  return optimized
