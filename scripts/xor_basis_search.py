"""Bounded tabu/annealing search over equivalent sparse XOR bases.

Each move ``row[i] ^= row[j]`` is an invertible GF(2) row operation, so the
affine solution space is preserved automatically.  The default search
minimizes auxiliaries, an unmerged QUBO-term proxy, and total row weight.  The
aggregate modes can instead count merged quadratic terms, including
cancellation against the fixed non-XOR part of the AES BQM.
"""

from __future__ import annotations

import argparse
import importlib
import math
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

aes_qubo = importlib.import_module("sat_qubo.aes_qubo")

from sat_qubo.cnf_tools import (  # noqa: E402
    MULTIXNOR,
    MULTIXOR,
    QUBOLOGICMARKER,
    all_,
    binary_apply,
    equal_,
    multi_input_reduce,
    unary_apply,
    var_to_bits,
    wff_to_cnf,
)
from sat_qubo.qubo_encoding import nf_to_bqm  # noqa: E402


def xor_auxiliaries(row_weight: int) -> int:
    return 0 if row_weight <= 1 else (row_weight - 1).bit_length() - 1


def xor_term_proxy(row_weight: int) -> int:
    auxiliaries = xor_auxiliaries(row_weight)
    return (
        row_weight * (row_weight + 1) // 2
        + row_weight * auxiliaries
        + auxiliaries * (auxiliaries + 1) // 2
    )


def xor_auxiliary_quadratic_terms(row_weight: int) -> int:
    auxiliaries = xor_auxiliaries(row_weight)
    return (
        row_weight * auxiliaries
        + auxiliaries * (auxiliaries - 1) // 2
    )


def bit_positions(value: int):
    while value:
        bit = value & -value
        yield bit.bit_length() - 1
        value ^= bit


def random_bit_position(value: int, rng: random.Random) -> int:
    selected = rng.randrange(value.bit_count())
    for index, position in enumerate(bit_positions(value)):
        if index == selected:
            return position
    raise AssertionError("nonempty row had no bit")


@dataclass(frozen=True, order=True)
class BasisCost:
    auxiliaries: int
    term_proxy: int
    row_weight: int


@dataclass
class SearchResult:
    cost: BasisCost
    rows: list[int]
    parities: list[bool]
    unconstrained_cost: BasisCost
    unconstrained_rows: list[int]
    unconstrained_parities: list[bool]
    accepted_moves: int
    elapsed_seconds: float


@dataclass
class SubmapSearchResult:
    submap: list
    baseline_cost: BasisCost
    best_cost: BasisCost
    component_results: list[SearchResult]


@dataclass(frozen=True, order=True)
class AggregateCost:
    auxiliaries: int
    quadratic_terms: int
    row_weight: int


@dataclass
class AggregateSearchResult:
    cost: AggregateCost
    rows: list[int]
    parities: list[bool]
    unconstrained_cost: AggregateCost
    accepted_moves: int
    elapsed_seconds: float


def basis_cost(rows: list[int]) -> BasisCost:
    weights = [row.bit_count() for row in rows]
    return BasisCost(
        sum(xor_auxiliaries(weight) for weight in weights),
        sum(xor_term_proxy(weight) for weight in weights),
        sum(weights),
    )


def build_reduced_xor_system(
    keysize: int,
    is_encryption: bool,
    *,
    include_base_bqm: bool = False,
):
    key = var_to_bits("k", keysize)
    data = var_to_bits("m", 128)
    rounds = aes_qubo.AES_set_encrypt_key_qubo(key, keysize)
    output = (
        aes_qubo.AES_encrypt_no_tab(data, rounds)
        if is_encryption
        else aes_qubo.AES_decrypt_no_tab(data, rounds)
    )
    result = var_to_bits("r", 128)
    wff = multi_input_reduce(
        all_(
            unary_apply(
                multi_input_reduce,
                binary_apply(equal_, output, result),
            )
        )
    )
    _cnf, _varmap, submap, _formmaps = wff_to_cnf(wff)
    qubo_maps = [
        relation
        for relation in submap
        if len(relation[1]) == 2
        and relation[1][0]
        in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)
    ]
    base_bqm = None
    if include_base_bqm:
        ksat_qubo = importlib.import_module("sat_qubo.ksat_qubo")
        ksat_qubo.simplify_xor_system = aes_qubo.simplify_xor_system
        non_xor_maps = [
            relation
            for relation in qubo_maps
            if relation[1][0] == QUBOLOGICMARKER
        ]
        base_bqm, _constant, _qubo_varmap, _qubo_submap = (
            ksat_qubo.max_ksat_to_qubo(
                {frozenset(clause) for clause in _cnf},
                {_varmap[symbol]: symbol for symbol in _varmap},
                False,
                _formmaps,
                non_xor_maps,
            )
        )
    reduced = aes_qubo.simplify_xor_system(qubo_maps)
    relations = [
        relation
        for relation in reduced
        if relation[1][0] in (MULTIXOR, MULTIXNOR)
    ]
    row_sets = [
        set(relation[1][1][1]) | {relation[0][0]}
        for relation in relations
    ]
    variables = sorted(
        {variable for row in row_sets for variable in row},
        key=lambda variable: (type(variable).__name__, repr(variable)),
    )
    positions = {variable: index for index, variable in enumerate(variables)}
    rows = [
        sum(1 << positions[variable] for variable in row)
        for row in row_sets
    ]
    parities = [
        relation[1][0] == MULTIXNOR
        for relation in relations
    ]
    preferred_outputs = [
        positions[relation[0][0]]
        for relation in relations
    ]
    return rows, parities, variables, preferred_outputs, base_bqm


def row_components(rows: list[int], variable_count: int) -> list[list[int]]:
    parents = list(range(len(rows)))
    sizes = [1] * len(rows)

    def find(index: int) -> int:
        while parents[index] != index:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    def union(left: int, right: int) -> None:
        left_root, right_root = find(left), find(right)
        if left_root == right_root:
            return
        if sizes[left_root] < sizes[right_root]:
            left_root, right_root = right_root, left_root
        parents[right_root] = left_root
        sizes[left_root] += sizes[right_root]

    first_row = [-1] * variable_count
    for row_index, row in enumerate(rows):
        for position in bit_positions(row):
            if first_row[position] < 0:
                first_row[position] = row_index
            else:
                union(row_index, first_row[position])

    components: dict[int, list[int]] = {}
    for row_index in range(len(rows)):
        components.setdefault(find(row_index), []).append(row_index)
    return sorted(components.values(), key=len, reverse=True)


def search_component(
    starting_rows: list[int],
    starting_parities: list[bool],
    *,
    iterations: int,
    seed: int,
    candidates: int = 16,
    tabu_tenure: int = 31,
    auxiliary_barrier: int = 2,
    report_every: int = 0,
) -> SearchResult:
    rng = random.Random(seed)
    rows = starting_rows.copy()
    parities = starting_parities.copy()
    variable_count = max(row.bit_length() for row in rows)
    incidence = [set() for _ in range(variable_count)]
    for row_index, row in enumerate(rows):
        for position in bit_positions(row):
            incidence[position].add(row_index)

    starting_cost = basis_cost(rows)
    current = starting_cost
    unconstrained_best = current
    unconstrained_best_rows = rows.copy()
    unconstrained_best_parities = parities.copy()
    best = current
    best_rows = rows.copy()
    best_parities = parities.copy()
    maximum_row_weight = max(row.bit_count() for row in rows) * 2
    tabu_until: dict[tuple[int, int], int] = {}
    accepted = 0
    started = time.perf_counter()

    for iteration in range(iterations):
        progress = iteration / max(1, iterations - 1)
        secondary_temperature = 2500.0 * math.pow(1.0 / 2500.0, progress)
        auxiliary_temperature = 0.5 * math.pow(0.02, progress)

        target = rng.randrange(len(rows))
        source_candidates = set()
        attempts = 0
        while len(source_candidates) < candidates and attempts < candidates * 8:
            attempts += 1
            position = random_bit_position(rows[target], rng)
            sharing = incidence[position]
            if len(sharing) <= 1:
                continue
            source = rng.choice(tuple(sharing))
            if source != target:
                source_candidates.add(source)
        if not source_candidates:
            continue

        old_row = rows[target]
        old_weight = old_row.bit_count()
        old_auxiliaries = xor_auxiliaries(old_weight)
        old_proxy = xor_term_proxy(old_weight)
        proposals = []
        for source in source_candidates:
            new_row = old_row ^ rows[source]
            new_weight = new_row.bit_count()
            if not new_row or new_weight > maximum_row_weight:
                continue
            new_auxiliaries = xor_auxiliaries(new_weight)
            new_proxy = xor_term_proxy(new_weight)
            new_cost = BasisCost(
                current.auxiliaries + new_auxiliaries - old_auxiliaries,
                current.term_proxy + new_proxy - old_proxy,
                current.row_weight + new_weight - old_weight,
            )
            is_tabu = tabu_until.get((target, source), -1) > iteration
            if is_tabu and not new_cost < unconstrained_best:
                continue
            proposals.append((new_cost, source, new_row))
        if not proposals:
            continue

        proposed, source, new_row = min(proposals)
        auxiliary_delta = proposed.auxiliaries - current.auxiliaries
        proxy_delta = proposed.term_proxy - current.term_proxy
        if proposed < current:
            accept = True
        elif (
            proposed.auxiliaries
            > unconstrained_best.auxiliaries + auxiliary_barrier
        ):
            accept = False
        elif auxiliary_delta > 0:
            probability = math.exp(-auxiliary_delta / auxiliary_temperature)
            if proxy_delta > 0:
                probability *= math.exp(
                    -proxy_delta / secondary_temperature
                )
            accept = rng.random() < probability
        else:
            secondary_delta = proxy_delta
            if secondary_delta == 0:
                secondary_delta = proposed.row_weight - current.row_weight
            accept = (
                secondary_delta <= 0
                or rng.random()
                < math.exp(-secondary_delta / secondary_temperature)
            )
        if not accept:
            continue

        for position in bit_positions(rows[source]):
            if target in incidence[position]:
                incidence[position].remove(target)
            else:
                incidence[position].add(target)
        rows[target] = new_row
        parities[target] ^= parities[source]
        current = proposed
        accepted += 1
        tabu_until[(target, source)] = iteration + tabu_tenure
        if current < unconstrained_best:
            unconstrained_best = current
            unconstrained_best_rows = rows.copy()
            unconstrained_best_parities = parities.copy()
        if (
            current.term_proxy <= starting_cost.term_proxy
            and current < best
        ):
            best = current
            best_rows = rows.copy()
            best_parities = parities.copy()

        if report_every and (iteration + 1) % report_every == 0:
            elapsed = time.perf_counter() - started
            print(
                f"  iter={iteration + 1} current={current} "
                f"best={best} unconstrained={unconstrained_best} "
                f"accepted={accepted} time={elapsed:.2f}s",
                flush=True,
            )

    return SearchResult(
        best,
        best_rows,
        best_parities,
        unconstrained_best,
        unconstrained_best_rows,
        unconstrained_best_parities,
        accepted,
        time.perf_counter() - started,
    )


def _xor_row_variables(
    row: int,
    preferred_output: int,
    variable_labels: list | None = None,
):
    output = (
        preferred_output
        if row & (1 << preferred_output)
        else next(bit_positions(row))
    )
    variables = [
        (
            variable_labels[position]
            if variable_labels is not None
            else f"v{position}"
        )
        for position in bit_positions(row)
        if position != output
    ]
    variables.append(
        variable_labels[output]
        if variable_labels is not None
        else f"v{output}"
    )
    return variables


def _xor_row_bqm_via_nf(
    row: int,
    parity: bool,
    preferred_output: int,
    row_identifier: int,
    variable_labels: list | None = None,
):
    variables = _xor_row_variables(
        row,
        preferred_output,
        variable_labels,
    )
    literals = [(False, variable) for variable in variables[:-1]]
    literals.append((not parity, variables[-1]))
    bqm, _constant, _submap, _next_index = nf_to_bqm(
        {},
        0,
        {},
        10_000_000 + row_identifier * 16,
        literals,
        is_anf=True,
    )
    return {
        key: coefficient
        for key, coefficient in bqm.items()
        if key[0] != key[1]
    }


def xor_row_bqm(
    row: int,
    parity: bool,
    preferred_output: int,
    row_identifier: int,
    variable_labels: list | None = None,
):
    """Return the XOR row's quadratic terms without general NF construction."""
    variables = _xor_row_variables(
        row,
        preferred_output,
        variable_labels,
    )
    quadratic = xor_row_variable_bqm(
        row,
        parity,
        preferred_output,
        variable_labels,
    )
    output = variables[-1]
    inputs = variables[:-1]
    variable_count = len(variables)
    auxiliary_count = xor_auxiliaries(variable_count)
    auxiliary_coefficients = (
        [4 << index for index in range(auxiliary_count - 1)]
        + (
            [
                (
                    variable_count
                    + 1
                    - (1 << auxiliary_count)
                )
                // 2
                * 4
            ]
            if auxiliary_count
            else []
        )
    )
    auxiliaries = [
        f"a{10_000_000 + row_identifier * 16 + index}"
        for index in range(auxiliary_count)
    ]

    def add(left, right, coefficient):
        key = (right, left) if left > right else (left, right)
        quadratic[key] = coefficient

    for left in inputs:
        for auxiliary, coefficient in zip(
            auxiliaries,
            auxiliary_coefficients,
        ):
            add(left, auxiliary, coefficient)
    for auxiliary, coefficient in zip(
        auxiliaries,
        auxiliary_coefficients,
    ):
        add(output, auxiliary, coefficient if parity else -coefficient)
    for left_index, left in enumerate(auxiliaries):
        for right_index in range(left_index + 1, len(auxiliaries)):
            add(
                left,
                auxiliaries[right_index],
                auxiliary_coefficients[left_index]
                * auxiliary_coefficients[right_index]
                // 2,
            )
    return quadratic


def xor_row_variable_bqm(
    row: int,
    parity: bool,
    preferred_output: int,
    variable_labels: list | None = None,
):
    """Return only terms between the XOR row's non-auxiliary variables."""
    variables = _xor_row_variables(
        row,
        preferred_output,
        variable_labels,
    )
    output = variables[-1]
    inputs = variables[:-1]
    quadratic = {}
    for left_index, left in enumerate(inputs):
        for right in inputs[left_index + 1 :]:
            key = (right, left) if left > right else (left, right)
            quadratic[key] = 2
        key = (output, left) if left > output else (left, output)
        quadratic[key] = 2 if parity else -2
    return quadratic


def merge_bqm(target: dict, contribution: dict, sign: int = 1) -> None:
    for key, coefficient in contribution.items():
        updated = target.get(key, 0) + sign * coefficient
        if updated:
            target[key] = updated
        else:
            target.pop(key, None)


def quadratic_delta(
    aggregate: dict,
    old_contribution: dict,
    new_contribution: dict,
) -> int:
    delta = 0
    for key in old_contribution.keys() | new_contribution.keys():
        if key[0] == key[1]:
            continue
        before = aggregate.get(key, 0)
        after = (
            before
            - old_contribution.get(key, 0)
            + new_contribution.get(key, 0)
        )
        delta += int(after != 0) - int(before != 0)
    return delta


def search_component_aggregate(
    starting_rows: list[int],
    starting_parities: list[bool],
    preferred_outputs: list[int],
    *,
    iterations: int,
    seed: int,
    candidates: int = 12,
    exact_candidates: int = 4,
    tabu_tenure: int = 31,
    auxiliary_barrier: int = 2,
    row_identifier_offset: int = 0,
    report_every: int = 0,
    variable_labels: list | None = None,
    background_bqm: dict | None = None,
    proxy_trajectory: bool = False,
) -> AggregateSearchResult:
    rng = random.Random(seed)
    rows = starting_rows.copy()
    parities = starting_parities.copy()
    variable_count = max(row.bit_length() for row in rows)
    incidence = [set() for _ in range(variable_count)]
    for row_index, row in enumerate(rows):
        for position in bit_positions(row):
            incidence[position].add(row_index)

    contributions = [
        xor_row_variable_bqm(
            row,
            parity,
            preferred_outputs[index],
            variable_labels,
        )
        for index, (row, parity) in enumerate(zip(rows, parities))
    ]
    aggregate = {} if background_bqm is None else background_bqm.copy()
    for contribution in contributions:
        merge_bqm(aggregate, contribution)
    starting_cost = AggregateCost(
        sum(xor_auxiliaries(row.bit_count()) for row in rows),
        len(aggregate)
        + sum(
            xor_auxiliary_quadratic_terms(row.bit_count())
            for row in rows
        ),
        sum(row.bit_count() for row in rows),
    )
    current = starting_cost
    proxy_current = basis_cost(rows)
    proxy_best = proxy_current
    unconstrained_best = current
    best = current
    best_rows = rows.copy()
    best_parities = parities.copy()
    maximum_row_weight = max(row.bit_count() for row in rows) * 2
    tabu_until: dict[tuple[int, int], int] = {}
    accepted = 0
    started = time.perf_counter()

    for iteration in range(iterations):
        progress = iteration / max(1, iterations - 1)
        quadratic_temperature = 2500.0 * math.pow(1.0 / 2500.0, progress)
        auxiliary_temperature = 0.5 * math.pow(0.02, progress)
        target = rng.randrange(len(rows))
        source_candidates = set()
        attempts = 0
        while len(source_candidates) < candidates and attempts < candidates * 8:
            attempts += 1
            position = random_bit_position(rows[target], rng)
            sharing = incidence[position]
            if len(sharing) <= 1:
                continue
            source = rng.choice(tuple(sharing))
            if source != target:
                source_candidates.add(source)
        if not source_candidates:
            continue

        old_row = rows[target]
        old_weight = old_row.bit_count()
        old_auxiliaries = xor_auxiliaries(old_weight)
        old_proxy = xor_term_proxy(old_weight)
        local_proposals = []
        for source in source_candidates:
            new_row = old_row ^ rows[source]
            new_weight = new_row.bit_count()
            if not new_row or new_weight > maximum_row_weight:
                continue
            local_proposals.append(
                (
                    xor_auxiliaries(new_weight),
                    xor_term_proxy(new_weight),
                    new_weight,
                    source,
                    new_row,
                )
            )
        local_proposals.sort()
        proposals = []
        for (
            new_auxiliaries,
            _new_proxy,
            new_weight,
            source,
            new_row,
        ) in local_proposals[:exact_candidates]:
            new_parity = parities[target] ^ parities[source]
            proposed_proxy = BasisCost(
                proxy_current.auxiliaries
                + new_auxiliaries
                - old_auxiliaries,
                proxy_current.term_proxy
                + _new_proxy
                - old_proxy,
                proxy_current.row_weight + new_weight - old_weight,
            )
            if proxy_trajectory:
                new_contribution = None
                proposed = None
            else:
                new_contribution = xor_row_variable_bqm(
                    new_row,
                    new_parity,
                    preferred_outputs[target],
                    variable_labels,
                )
                proposed = AggregateCost(
                    current.auxiliaries
                    + new_auxiliaries
                    - old_auxiliaries,
                    current.quadratic_terms
                    + quadratic_delta(
                        aggregate,
                        contributions[target],
                        new_contribution,
                    )
                    + xor_auxiliary_quadratic_terms(new_weight)
                    - xor_auxiliary_quadratic_terms(old_weight),
                    current.row_weight + new_weight - old_weight,
                )
            is_tabu = tabu_until.get((target, source), -1) > iteration
            aspiration = (
                proposed_proxy < proxy_best
                if proxy_trajectory
                else proposed < unconstrained_best
            )
            if is_tabu and not aspiration:
                continue
            proposals.append(
                (
                    proposed_proxy if proxy_trajectory else proposed,
                    proposed,
                    proposed_proxy,
                    source,
                    new_row,
                    new_parity,
                    new_contribution,
                )
            )
        if not proposals:
            continue

        (
            _selection,
            proposed,
            proposed_proxy,
            source,
            new_row,
            new_parity,
            new_contribution,
        ) = min(proposals)
        acceptance_current = proxy_current if proxy_trajectory else current
        acceptance_proposed = (
            proposed_proxy if proxy_trajectory else proposed
        )
        auxiliary_delta = (
            acceptance_proposed.auxiliaries
            - acceptance_current.auxiliaries
        )
        secondary_change = (
            acceptance_proposed.term_proxy
            - acceptance_current.term_proxy
            if proxy_trajectory
            else proposed.quadratic_terms - current.quadratic_terms
        )
        acceptance_best_auxiliaries = (
            proxy_best.auxiliaries
            if proxy_trajectory
            else unconstrained_best.auxiliaries
        )
        if acceptance_proposed < acceptance_current:
            accept = True
        elif (
            acceptance_proposed.auxiliaries
            > acceptance_best_auxiliaries + auxiliary_barrier
        ):
            accept = False
        elif auxiliary_delta > 0:
            probability = math.exp(-auxiliary_delta / auxiliary_temperature)
            if secondary_change > 0:
                probability *= math.exp(
                    -secondary_change / quadratic_temperature
                )
            accept = rng.random() < probability
        else:
            secondary_delta = secondary_change
            if secondary_delta == 0:
                secondary_delta = (
                    acceptance_proposed.row_weight
                    - acceptance_current.row_weight
                )
            accept = (
                secondary_delta <= 0
                or rng.random()
                < math.exp(-secondary_delta / quadratic_temperature)
            )
        if not accept:
            continue

        if proxy_trajectory:
            new_contribution = xor_row_variable_bqm(
                new_row,
                new_parity,
                preferred_outputs[target],
                variable_labels,
            )
            proposed = AggregateCost(
                current.auxiliaries
                + xor_auxiliaries(new_row.bit_count())
                - old_auxiliaries,
                current.quadratic_terms
                + quadratic_delta(
                    aggregate,
                    contributions[target],
                    new_contribution,
                )
                + xor_auxiliary_quadratic_terms(new_row.bit_count())
                - xor_auxiliary_quadratic_terms(old_weight),
                current.row_weight
                + new_row.bit_count()
                - old_weight,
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
        current = proposed
        proxy_current = proposed_proxy
        accepted += 1
        tabu_until[(target, source)] = iteration + tabu_tenure
        if current < unconstrained_best:
            unconstrained_best = current
        if proxy_current < proxy_best:
            proxy_best = proxy_current
        if (
            current.quadratic_terms <= starting_cost.quadratic_terms
            and current < best
        ):
            best = current
            best_rows = rows.copy()
            best_parities = parities.copy()

        if report_every and (iteration + 1) % report_every == 0:
            elapsed = time.perf_counter() - started
            print(
                f"  iter={iteration + 1} current={current} "
                f"best={best} unconstrained={unconstrained_best} "
                f"proxy={proxy_current} "
                f"accepted={accepted} time={elapsed:.2f}s",
                flush=True,
            )

    return AggregateSearchResult(
        best,
        best_rows,
        best_parities,
        unconstrained_best,
        accepted,
        time.perf_counter() - started,
    )


def optimize_reduced_xor_system(
    reduced_submap,
    *,
    iterations: int,
    seeds: list[int],
    candidates: int = 16,
    tabu_tenure: int = 31,
    auxiliary_barrier: int = 2,
    report_every: int = 0,
    allow_proxy_increase: bool = False,
) -> SubmapSearchResult:
    relation_indices = [
        index
        for index, relation in enumerate(reduced_submap)
        if relation[1][0] in (MULTIXOR, MULTIXNOR)
    ]
    relations = [reduced_submap[index] for index in relation_indices]
    row_sets = [
        set(relation[1][1][1]) | {relation[0][0]}
        for relation in relations
    ]
    variables = sorted(
        {variable for row in row_sets for variable in row},
        key=lambda variable: (type(variable).__name__, repr(variable)),
    )
    positions = {variable: index for index, variable in enumerate(variables)}
    rows = [
        sum(1 << positions[variable] for variable in row)
        for row in row_sets
    ]
    parities = [
        relation[1][0] == MULTIXNOR
        for relation in relations
    ]
    baseline = basis_cost(rows)
    components = row_components(rows, len(variables))
    component_results = []

    for component_number, component in enumerate(components):
        if len(component) <= 1:
            continue
        starting_rows = [rows[index] for index in component]
        starting_parities = [parities[index] for index in component]
        best_result = SearchResult(
            basis_cost(starting_rows),
            starting_rows,
            starting_parities,
            basis_cost(starting_rows),
            starting_rows,
            starting_parities,
            0,
            0.0,
        )
        for seed in seeds:
            result = search_component(
                starting_rows,
                starting_parities,
                iterations=iterations,
                seed=seed + component_number * 100,
                candidates=candidates,
                tabu_tenure=tabu_tenure,
                auxiliary_barrier=auxiliary_barrier,
                report_every=report_every,
            )
            candidate_cost = (
                result.unconstrained_cost
                if allow_proxy_increase
                else result.cost
            )
            candidate_rows = (
                result.unconstrained_rows
                if allow_proxy_increase
                else result.rows
            )
            candidate_parities = (
                result.unconstrained_parities
                if allow_proxy_increase
                else result.parities
            )
            if candidate_cost < best_result.cost:
                best_result = SearchResult(
                    candidate_cost,
                    candidate_rows,
                    candidate_parities,
                    result.unconstrained_cost,
                    result.unconstrained_rows,
                    result.unconstrained_parities,
                    result.accepted_moves,
                    result.elapsed_seconds,
                )
        component_results.append(best_result)
        for local_index, global_index in enumerate(component):
            rows[global_index] = best_result.rows[local_index]
            parities[global_index] = best_result.parities[local_index]

    optimized = list(reduced_submap)
    for relation_number, submap_index in enumerate(relation_indices):
        original = relations[relation_number]
        row = rows[relation_number]
        preferred_output = original[0][0]
        if row & (1 << positions[preferred_output]):
            output = preferred_output
        else:
            output_position = next(bit_positions(row))
            output = variables[output_position]
        inputs = [
            variables[position]
            for position in bit_positions(row)
            if variables[position] != output
        ]
        marker = MULTIXNOR if parities[relation_number] else MULTIXOR
        optimized[submap_index] = (
            (output,),
            (
                marker,
                (
                    original[1][1][0],
                    aes_qubo.canonical_xor_vars(inputs),
                ),
            ),
        )

    return SubmapSearchResult(
        optimized,
        baseline,
        basis_cost(rows),
        component_results,
    )


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--keysize", type=int, choices=(128, 192, 256), required=True)
    parser.add_argument("--mode", choices=("enc", "dec"), required=True)
    parser.add_argument("--iterations", type=int, default=250_000)
    parser.add_argument("--seeds", type=int, default=3)
    parser.add_argument("--candidates", type=int, default=16)
    parser.add_argument("--exact-candidates", type=int, default=1)
    parser.add_argument("--tabu-tenure", type=int, default=31)
    parser.add_argument("--auxiliary-barrier", type=int, default=2)
    parser.add_argument("--report-every", type=int, default=50_000)
    parser.add_argument("--allow-proxy-increase", action="store_true")
    parser.add_argument("--aggregate-quadratic", action="store_true")
    parser.add_argument("--full-bqm-quadratic", action="store_true")
    parser.add_argument("--proxy-trajectory", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    rows, parities, variables, preferred_outputs, base_bqm = (
        build_reduced_xor_system(
            args.keysize,
            args.mode == "enc",
            include_base_bqm=args.full_bqm_quadratic,
        )
    )
    components = row_components(rows, len(variables))
    nontrivial = [component for component in components if len(component) > 1]
    baseline = basis_cost(rows)
    print(
        f"AES{args.keysize}-{args.mode}: rows={len(rows)} "
        f"variables={len(variables)} components={list(map(len, nontrivial))} "
        f"baseline={baseline}",
        flush=True,
    )

    if args.aggregate_quadratic or args.full_bqm_quadratic:
        total_baseline = AggregateCost(0, 0, 0)
        total_best = AggregateCost(0, 0, 0)
        total_unconstrained = AggregateCost(0, 0, 0)
        for component_number, component in enumerate(components, start=1):
            component_rows = [rows[index] for index in component]
            component_parities = [parities[index] for index in component]
            component_outputs = [
                preferred_outputs[index] for index in component
            ]
            component_background = None
            component_labels = None
            if args.full_bqm_quadratic:
                component_labels = variables
                component_variables = {
                    variables[position]
                    for row in component_rows
                    for position in bit_positions(row)
                }
                component_background = {
                    key: coefficient
                    for key, coefficient in base_bqm.items()
                    if key[0] != key[1]
                    and key[0] in component_variables
                    and key[1] in component_variables
                }
            baseline_result = search_component_aggregate(
                component_rows,
                component_parities,
                component_outputs,
                iterations=0,
                seed=0,
                row_identifier_offset=component_number * 10_000,
                variable_labels=component_labels,
                background_bqm=component_background,
            )
            component_baseline = baseline_result.cost
            component_best = component_baseline
            component_unconstrained = component_baseline
            if len(component) > 1:
                print(
                    f"component {component_number}/{len(components)} "
                    f"rows={len(component)} baseline={component_baseline}",
                    flush=True,
                )
                for seed_offset in range(args.seeds):
                    seed = (
                        args.keysize * 10_000
                        + (0 if args.mode == "enc" else 1_000)
                        + component_number * 100
                        + seed_offset
                    )
                    result = search_component_aggregate(
                        component_rows,
                        component_parities,
                        component_outputs,
                        iterations=args.iterations,
                        seed=seed,
                        candidates=args.candidates,
                        exact_candidates=args.exact_candidates,
                        tabu_tenure=args.tabu_tenure,
                        auxiliary_barrier=args.auxiliary_barrier,
                        row_identifier_offset=component_number * 10_000,
                        report_every=args.report_every,
                        variable_labels=component_labels,
                        background_bqm=component_background,
                        proxy_trajectory=args.proxy_trajectory,
                    )
                    print(
                        f" seed={seed} best={result.cost} "
                        f"unconstrained={result.unconstrained_cost} "
                        f"accepted={result.accepted_moves} "
                        f"time={result.elapsed_seconds:.2f}s",
                        flush=True,
                    )
                    if result.cost < component_best:
                        component_best = result.cost
                    if result.unconstrained_cost < component_unconstrained:
                        component_unconstrained = result.unconstrained_cost
            total_baseline = AggregateCost(
                total_baseline.auxiliaries
                + component_baseline.auxiliaries,
                total_baseline.quadratic_terms
                + component_baseline.quadratic_terms,
                total_baseline.row_weight + component_baseline.row_weight,
            )
            total_best = AggregateCost(
                total_best.auxiliaries + component_best.auxiliaries,
                total_best.quadratic_terms
                + component_best.quadratic_terms,
                total_best.row_weight + component_best.row_weight,
            )
            total_unconstrained = AggregateCost(
                total_unconstrained.auxiliaries
                + component_unconstrained.auxiliaries,
                total_unconstrained.quadratic_terms
                + component_unconstrained.quadratic_terms,
                total_unconstrained.row_weight
                + component_unconstrained.row_weight,
            )
        print(
            f"FINAL aggregate baseline={total_baseline} "
            f"componentwise_best={total_best} "
            f"combined_unconstrained={total_unconstrained}",
            flush=True,
        )
        return 0

    total_best = baseline
    for component_number, component in enumerate(nontrivial, start=1):
        component_rows = [rows[index] for index in component]
        component_parities = [parities[index] for index in component]
        component_baseline = basis_cost(component_rows)
        component_best = component_baseline
        print(
            f"component {component_number}/{len(nontrivial)} "
            f"rows={len(component)} baseline={component_baseline}",
            flush=True,
        )
        for seed_offset in range(args.seeds):
            seed = (
                args.keysize * 10_000
                + (0 if args.mode == "enc" else 1_000)
                + component_number * 100
                + seed_offset
            )
            result = search_component(
                component_rows,
                component_parities,
                iterations=args.iterations,
                seed=seed,
                candidates=args.candidates,
                tabu_tenure=args.tabu_tenure,
                auxiliary_barrier=args.auxiliary_barrier,
                report_every=args.report_every,
            )
            print(
                f" seed={seed} best={result.cost} "
                f"unconstrained={result.unconstrained_cost} "
                f"accepted={result.accepted_moves} "
                f"time={result.elapsed_seconds:.2f}s",
                flush=True,
            )
            candidate_cost = (
                result.unconstrained_cost
                if args.allow_proxy_increase
                else result.cost
            )
            if candidate_cost < component_best:
                component_best = candidate_cost
        total_best = BasisCost(
            total_best.auxiliaries
            + component_best.auxiliaries
            - component_baseline.auxiliaries,
            total_best.term_proxy
            + component_best.term_proxy
            - component_baseline.term_proxy,
            total_best.row_weight
            + component_best.row_weight
            - component_baseline.row_weight,
        )
    print(f"FINAL baseline={baseline} best={total_best}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
