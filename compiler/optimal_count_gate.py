"""Exact variable-cost synthesis of one gate on arbitrary new count states.

Unlike the bounded two-correction scout,this uses an exact BFS over the
ENTIRE count syndrome space. Every corrective-count cardinality is included.
Gate input count states are free for decoder XORs because already paid.
Old integer-affine BOOLEAN inputs are reused without a physical state.
This is a finite technology-family optimum,NOT a global QUBO optimum.
"""
from itertools import combinations, combinations_with_replacement
import time
import numpy as np
from compiler.current_care_technology import pack
from compiler.integer_count_range import prepare
from compiler.count_cell_mixed_cover import count_distances
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def search(B, target, forms, *, seconds=60, all_three_input_cells=False):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or not 3 <= len(forms) <= 128 or not .1 <= seconds <= 120):
        raise ValueError('bounded complete-care one-gate count-synthesis instance required')
    problem = prepare(B)
    A, N, D = problem['A'], problem['numerator'], problem['denominator']
    canon = {}
    for raw in forms:
        if len(raw) != A.shape[1] or any(type(v) is not int for v in raw) or sum(map(abs, raw)) >= 2**20:
            raise ValueError('bounded literal count primitive required')
        f = min(tuple(raw), (3-raw[0], *[-v for v in raw[1:]]))
        value = A @ np.asarray(f, dtype=np.int64)
        if np.any((value < 0) | (value > 3)):
            raise ValueError('count primitive lost full-care range')
        canon[f] = value//2
    forms = sorted(canon)
    high = [canon[f] for f in forms]
    cols = list(map(pack, high))
    physical = [(1 << len(B))-1, *map(pack, B.T)]
    basis_cols = list(physical)
    span = BinarySpan(tuple(basis_cols))
    if len(span.basis) != len(physical):
        raise ValueError('full physical-affine rank required')
    for col in cols:
        if span.reduce(col)[0]:
            basis_cols.append(col)
            span = BinarySpan(tuple(basis_cols))
    d, r = len(physical), len(basis_cols)-len(physical)
    if r > 18:
        return dict(status='count_syndrome_BFS_guard_NOT_infeasibility', point=None, complete_iterator=False,
                    count_syndrome_rank=r)
    coords = [span.reduce(c)[1] for c in cols]
    codes = [c >> d for c in coords]
    target_rem, target_coord = span.reduce(target)
    free = []
    for value, code in zip(high, codes):
        f = None
        if not code:
            numerator = N @ value[np.asarray(problem['minor_rows'])]
            if not np.any(numerator % D):
                candidate = numerator//D
                if np.array_equal(A @ candidate, value):
                    f = list(map(int, candidate))
        free.append(f)
    representatives = {}
    for i, code in enumerate(codes):
        if code:
            score = lambda j: (max(map(abs, forms[j])), sum(map(abs, forms[j])), forms[j])
            if code not in representatives or score(i) < score(representatives[code]):
                representatives[code] = i
    generators = sorted(representatives)
    if len(generators) > 64:
        return dict(status='count_generator_BFS_guard_NOT_infeasibility', point=None,
                    count_syndrome_rank=r, complete_iterator=False)
    if r >= 2:
        distances, words = count_distances(generators, r)
    else:
        distances = np.arange(1 << r, dtype=np.uint8)
        words = np.arange(1 << r, dtype=np.uint64)
    report = dict(status='optimal_one_count_gate_budget_NOT_infeasibility', point=None,
                  count_forms=[list(f) for f in forms], count_syndrome_rank=r,
                  distinct_nonzero_count_generators=len(generators), exact_BFS_states=len(distances),
                  target_outside_linear_count_span=bool(target_rem),
                  minimum_linear_count_cost=None if target_rem else int(distances[target_coord >> d]),
                  free_integer_Boolean_inputs=sum(f is not None for f in free),
                  all_corrective_count_cardinalities_included=True,
                  all_three_input_parity_cells=all_three_input_cells,
                  gates_tested={'AND': 0, 'MAJ': 0}, best_cost_by_kind={}, outside_coset_matches=0,
                  complete_iterator=False, solver_calls=0,
                  scope='One AND2/MAJ3 onTHIS count bank,ALL corrective count subsets,ANY old phase, '
                        'and exact old-integer-Boolean input reuse. No additional relative-prefix readout reuse;not all circuits.')
    size = len(forms)
    rems, qcoords = [[0]*size for _ in range(size)], [[0]*size for _ in range(size)]
    started = time.monotonic()
    for i, j in combinations_with_replacement(range(size), 2):
        actual = cols[i] & cols[j]
        rem, cod = span.reduce(actual)
        value = rem
        for k, c in enumerate(basis_cols):
            if cod >> k & 1:
                value ^= c
        if value != actual:
            raise ValueError('count-product exact quotient replay failed')
        rems[i][j] = rems[j][i] = rem
        qcoords[i][j] = qcoords[j][i] = cod
    best = None
    if all_three_input_cells:
        from compiler.three_input_parity_cells import compile_truth, truth_from_anf, verify
        cells = {(q, c): compile_truth(truth_from_anf(q, c)) for c in (0, 1) for q in range(8)}
        for cell in cells.values():
            verify(cell)
        if not target_rem:
            word = int(words[target_coord >> d])
            selected = [representatives[generators[j]] for j in range(len(generators)) if word >> j & 1]
            phase_coordinate = target_coord
            for i in selected:
                phase_coordinate ^= coords[i]
            if phase_coordinate >> d:
                raise ValueError('linear technology baseline lost count syndrome')
            cost = len(selected)
            best = (cost, max((abs(v) for i in selected for v in forms[i]), default=0),
                    sum(abs(v) for i in selected for v in forms[i]), tuple(selected), 'AFFINE', (), 0)
            report['point'] = dict(count_forms=[list(forms[i]) for i in selected],
                technology_cell=cells[0, 0], technology_inputs=[], count_output_mask=[1]*len(selected),
                phase=[phase_coordinate >> j & 1 for j in range(d)], physical_output_cost=cost,
                original_care_carry_identity_verified=True,
                minimum_cost_in_declared_finite_technology_family=True, coefficient_ties_NOT_optimally_polished=True)
        report['scope'] = ('ALL16three-input Boolean affine parity cosets,at mosttwo technology states,ALL corrective '
                           'count subsets,old integer-Boolean input reuse,andANY old-affine phase. '
                           'Finite known-count technology optimum,not all QUBOs or relative-prefix readout reuse.')
    def consider(inputs, kind, rem, cod, cell=None):
        nonlocal best
        report['gates_tested'][kind] = report['gates_tested'].get(kind, 0)+1
        if rem != target_rem:
            return
        report['outside_coset_matches'] += 1
        alternatives = []
        for mask in range(1 << len(inputs)):
            wanted = (target_coord ^ cod) >> d
            for j, i in enumerate(inputs):
                if mask >> j & 1:
                    wanted ^= codes[i]
            alternatives.append((int(distances[wanted]), mask, wanted))
        minimum = min(a[0] for a in alternatives)
        paid_truths = {cols[i]: i for i in inputs if free[i] is None}
        cell_cost = 1 if cell is None else cell['physical_state_cost']
        cost = len(paid_truths)+minimum+cell_cost
        report['best_cost_by_kind'][kind] = min(cost, report['best_cost_by_kind'].get(kind, 10000))
        if best is not None and cost > best[0]:
            return
        for distance, mask, wanted in alternatives:
            if distance != minimum:
                continue
            word = int(words[wanted])
            correction = [representatives[generators[j]] for j in range(len(generators)) if word >> j & 1]
            selected = sorted({*paid_truths.values(), *correction})
            if len(selected)+cell_cost != cost:
                raise ValueError('minimum decoder-coset correction overlaps an already-paid input')
            score = (cost, max((abs(v) for i in selected for v in forms[i]), default=0),
                     sum(abs(v) for i in selected for v in forms[i]), tuple(selected), kind, tuple(inputs), mask)
            if best is not None and score >= best:
                continue
            total_coordinate = target_coord ^ cod
            active = set(correction)
            for j, i in enumerate(inputs):
                if mask >> j & 1:
                    total_coordinate ^= coords[i]
            for i in correction:
                total_coordinate ^= coords[i]
            if total_coordinate >> d:
                raise ValueError('BFS correction lost exact count syndrome')
            decoder_mask = mask ^ (0 if cell is None else cell['decoder_input_mask'])
            for j, i in enumerate(inputs):
                if decoder_mask >> j & 1:
                    if free[i] is not None:
                        total_coordinate ^= coords[i]
                        continue
                    same = paid_truths[cols[i]]
                    if same in active:
                        active.remove(same)
                    else:
                        active.add(same)
            if cell is not None and cell['decoder_constant']:
                total_coordinate ^= 1
            phase = [total_coordinate >> j & 1 for j in range(d)]
            gate_parts = [cols[i] for i in inputs]
            if cell is None:
                value = gate_parts[0]&gate_parts[1] if kind == 'AND' else ((gate_parts[0]&gate_parts[1])^(gate_parts[0]&gate_parts[2])^(gate_parts[1]&gate_parts[2]))
            else:
                full = physical[0]
                wires = [*gate_parts, *([0]*(3-len(gate_parts)))]
                for gate in cell['gates']:
                    incoming = [wires[i] ^ (full if flip else 0) for i, flip in zip(gate['inputs'], gate['phases'])]
                    output = incoming[0]&incoming[1] if len(incoming) == 2 else ((incoming[0]&incoming[1])^(incoming[0]&incoming[2])^(incoming[1]&incoming[2]))
                    wires.append(output ^ (full if gate['output_phase'] else 0))
                value = 0
                for flag, col in zip(cell['decoder_output_mask'], wires[3:]):
                    if flag:
                        value ^= col
            for i in active:
                value ^= cols[i]
            for j, col in enumerate(physical):
                if phase[j]:
                    value ^= col
            if value != target:
                raise ValueError('optimal count-gate full original-care replay failed')
            gate_inputs = []
            for i in inputs:
                if free[i] is not None:
                    gate_inputs.append(dict(kind='old_integer_Boolean', form=free[i]))
                else:
                    gate_inputs.append(dict(kind='count_state', index=selected.index(paid_truths[cols[i]])))
            report['point'] = dict(count_forms=[list(forms[i]) for i in selected],
                count_output_mask=[int(i in active) for i in selected],
                phase=phase, physical_output_cost=cost,
                original_care_carry_identity_verified=True,
                old_integer_Boolean_inputs_replayed=True,
                coefficient_ties_NOT_optimally_polished=True)
            if cell is None:
                report['point']['gate'] = dict(kind=kind, inputs=gate_inputs)
                report['point']['minimum_cost_in_declared_finite_one_gate_family'] = True
            else:
                while len(gate_inputs) < 3:
                    gate_inputs.append(dict(kind='old_integer_Boolean', form=[0]*A.shape[1]))
                report['point'].update(technology_cell=cell, technology_inputs=gate_inputs,
                    minimum_cost_in_declared_finite_technology_family=True)
            best = score
    for i, j in combinations(range(size), 2):
        consider((i, j), 'AND', rems[i][j], qcoords[i][j], cells[1, 0] if all_three_input_cells else None)
    for iteration, (i, j, k) in enumerate(combinations(range(size), 3)):
        if iteration % 2048 == 0 and time.monotonic()-started >= seconds:
            break
        if not all_three_input_cells:
            consider((i, j, k), 'MAJ', rems[i][j]^rems[i][k]^rems[j][k],
                     qcoords[i][j]^qcoords[i][k]^qcoords[j][k])
            continue
        pair_rems = (rems[i][j], rems[i][k], rems[j][k])
        pair_coords = (qcoords[i][j], qcoords[i][k], qcoords[j][k])
        cubic_rem, cubic_coord = span.reduce(cols[i]&cols[j]&cols[k])
        actual = cubic_rem
        for bit, col in enumerate(basis_cols):
            if cubic_coord >> bit & 1:
                actual ^= col
        if actual != cols[i]&cols[j]&cols[k]:
            raise ValueError('cubic count-product quotient replay failed')
        for c, qs in ((0, (3, 5, 6, 7)), (1, range(8))):
            for q in qs:
                rem, cod = (cubic_rem, cubic_coord) if c else (0, 0)
                for bit in range(3):
                    if q >> bit & 1:
                        rem ^= pair_rems[bit]
                        cod ^= pair_coords[bit]
                consider((i, j, k), 'RELATION', rem, cod, cells[q, c])
    else:
        report['complete_iterator'] = True
    report['status'] = (('exact_finite_count_technology_minimum' if all_three_input_cells else 'exact_finite_one_count_gate_minimum')
                        if report['complete_iterator'] else 'count_technology_budget_NOT_optimality')
    if report['point'] is not None and not report['complete_iterator']:
        report['point']['minimum_cost_in_declared_finite_one_gate_family'] = False
        report['point']['minimum_cost_in_declared_finite_technology_family'] = False
    report['seconds'] = time.monotonic()-started
    return report
