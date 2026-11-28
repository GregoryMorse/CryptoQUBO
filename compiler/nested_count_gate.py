"""Exact small circuits on NEW count states,not only existing free readouts.

Expose selected S_i//2 states for known integer-affine S_i in0..3,then
one AND2/MAJ3 gate. Decode its output plus a subset of the gate inputs and
up to TWO corrective count states,moduloANY old physical affine phase.
All states are charged. Roots P(S_i-2u_i),P(sum(gate inputs)-2g) give a
solver-free globally nonnegative circuit;portable catalog composition
remains a separate admission obligation.
"""
from itertools import combinations, combinations_with_replacement
import time
import numpy as np
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def search(B, target, forms, *, maximum_counts=5, seconds=60):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or not 3 <= len(forms) <= 128 or not 2 <= maximum_counts <= 5 or not .1 <= seconds <= 120):
        raise ValueError('bounded complete care and nested count-gate budget required')
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    counts = {}
    for raw in forms:
        if len(raw) != A.shape[1] or any(type(v) is not int for v in raw) or sum(map(abs, raw)) >= 2**20:
            raise ValueError('bounded exact integer count forms required')
        f = min(tuple(raw), (3-raw[0], *[-v for v in raw[1:]]))
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('count primitive failed full original-care range')
        counts[f] = pack(values//2)
    forms = sorted(counts)
    columns = [counts[f] for f in forms]
    physical = [(1 << len(B))-1, *map(pack, B.T)]
    basis_columns = list(physical)
    base = BinarySpan(tuple(basis_columns))
    if len(base.basis) != len(physical):
        raise ValueError('independent source physical-affine frame required')
    for col in columns:
        if base.reduce(col)[0]:
            basis_columns.append(col)
            base = BinarySpan(tuple(basis_columns))
    d = len(physical)
    coordinates = []
    for col in columns:
        rem, coordinate = base.reduce(col)
        if rem:
            raise ValueError('count left its exact augmented span')
        coordinates.append(coordinate)
    target_remainder, target_coordinate = base.reduce(target)
    codes = [c >> d for c in coordinates]
    corrections = {0: [()]}
    for i, code in enumerate(codes):
        if code:
            corrections.setdefault(code, []).append((i,))
    for i, j in combinations(range(len(forms)), 2):
        code = codes[i] ^ codes[j]
        if code:
            corrections.setdefault(code, []).append((i, j))
    size = len(forms)
    remainder = [[0]*size for _ in range(size)]
    coordinate = [[0]*size for _ in range(size)]
    started = time.monotonic()
    report = dict(status='nested_count_gate_budget_NOT_infeasibility', point=None,
                  count_forms=[list(f) for f in forms], count_syndrome_rank=len(basis_columns)-d,
                  target_outside_linear_count_span=bool(target_remainder), maximum_count_states=maximum_counts,
                  pair_products_verified=0, gates_tested={'AND': 0, 'MAJ': 0},
                  outside_coset_matches=0, syndrome_matches=0, complete_iterator=False,
                  solver_calls=0, physical_helpers_are_fully_charged=True,
                  scope='One AND2/MAJ3 on NEW count states,arbitrary input-output XOR mask,up toTWO '
                        'corrective count states,andANY old-affine phase. Not all circuits.')
    for i, j in combinations_with_replacement(range(size), 2):
        actual = columns[i] & columns[j]
        rem, cod = base.reduce(actual)
        replay = rem
        for k, col in enumerate(basis_columns):
            if cod >> k & 1:
                replay ^= col
        if replay != actual:
            raise ValueError('new-count product quotient failed complete original-care replay')
        remainder[i][j] = remainder[j][i] = rem
        coordinate[i][j] = coordinate[j][i] = cod
        report['pair_products_verified'] += 1
    best = None
    def consider(inputs, kind, rem, cod):
        nonlocal best
        report['gates_tested'][kind] += 1
        if rem != target_remainder:
            return
        report['outside_coset_matches'] += 1
        for mask in range(1 << len(inputs)):
            active = set(inputs[j] for j in range(len(inputs)) if mask >> j & 1)
            wanted = (target_coordinate ^ cod) >> d
            for j in active:
                wanted ^= codes[j]
            for correction in corrections.get(wanted, ()):
                report['syndrome_matches'] += 1
                selected = sorted(set(inputs) | set(correction))
                if len(selected) > maximum_counts:
                    continue
                readout = active.symmetric_difference(correction)
                total_coordinate = target_coordinate ^ cod
                for j in readout:
                    total_coordinate ^= coordinates[j]
                if total_coordinate >> d:
                    raise ValueError('decoder correction did not eliminate count syndrome')
                phase = [total_coordinate >> j & 1 for j in range(d)]
                part = [columns[j] for j in inputs]
                gate = (part[0] & part[1]) if kind == 'AND' else ((part[0]&part[1])^(part[0]&part[2])^(part[1]&part[2]))
                value = gate
                for j in readout:
                    value ^= columns[j]
                for j, col in enumerate(physical):
                    if phase[j]:
                        value ^= col
                if value != target:
                    raise ValueError('nested count gate failed independent full carry identity')
                score = (len(selected)+1, max(abs(v) for j in selected for v in forms[j]),
                         sum(abs(v) for j in selected for v in forms[j]), tuple(selected), kind, tuple(inputs), tuple(sorted(readout)))
                if best is None or score < best:
                    best = score
                    report['point'] = dict(count_forms=[list(forms[j]) for j in selected],
                        source_count_indices=selected, gate=dict(kind=kind, count_inputs=[selected.index(j) for j in inputs]),
                        count_output_mask=[int(j in readout) for j in selected], phase=phase,
                        physical_output_cost=len(selected)+1, circuit_intermediate_count_outputs=sum(j not in readout for j in selected),
                        complete_original_care_carry_verified=True,
                        each_count_and_gate_has_unique_integer_root_output=True,
                        coefficient_optimality_NOT_claimed=True)
    for i, j in combinations(range(size), 2):
        consider((i, j), 'AND', remainder[i][j], coordinate[i][j])
    for i, j, k in combinations(range(size), 3):
        if report['gates_tested']['MAJ'] % 4096 == 0 and time.monotonic()-started >= seconds:
            break
        consider((i, j, k), 'MAJ', remainder[i][j]^remainder[i][k]^remainder[j][k],
                 coordinate[i][j]^coordinate[i][k]^coordinate[j][k])
    else:
        report['complete_iterator'] = True
    report['status'] = ('exact_FULL_CARE_nested_count_gate_circuit_NEEDS_portable_composition' if report['point'] else
                        'finite_nested_count_gate_family_complete_NO_match' if report['complete_iterator'] else
                        'nested_count_gate_budget_NOT_infeasibility')
    report['seconds'] = time.monotonic()-started
    return report
