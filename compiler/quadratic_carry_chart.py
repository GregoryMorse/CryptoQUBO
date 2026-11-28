"""Exact quadratic-carry membership and formal symplectic factor audit.

An outside-span result has a replayed dual row-parity certificate. A
particular in-span polynomial may have high polar rank even though a
different representative is better. XOR factors are NOT free QUBO wires
unless their literal integer-affine Boolean readouts are recovered.
"""
from itertools import combinations
import numpy as np
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.integer_count_range import prepare


def prepare_full_care(B):
    """Use a small exact minor but keep EVERY large-chart height row.

    No legacy8192-row fitting guard is raised. The minor is selected across
    the whole chart,including a late free high-orbit coordinate.
    """
    B = np.asarray(B, dtype=np.int64)
    if len(B) <= 8192:
        return prepare(B)
    if len(B) > 16384 or not 1 <= B.shape[1] <= 44:
        raise ValueError('bounded independent full-care audit required')
    basis = {}; chosen = []
    for i, row in enumerate(B):
        word = 1 | sum(int(v) << (j+1) for j, v in enumerate(row))
        while word:
            pivot = word.bit_length()-1
            if pivot not in basis:
                basis[pivot] = word; chosen.append(i); break
            word ^= basis[pivot]
        if len(chosen) == B.shape[1]+1:
            break
    if len(chosen) != B.shape[1]+1:
        raise ValueError('full-chart physical-affine rank is deficient')
    small = prepare(B[chosen]); A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    original = [chosen[j] for j in small['minor_rows']]
    return dict(A=A, numerator=small['numerator'], denominator=small['denominator'],
        minor_rows=original, C=A@small['numerator'], bounded_minor_full_care=True)


def find_anchor(problem, B, a, b, *, seconds=1):
    """Synthesize z,z^a,z^b as THREE separate integer-affine Boolean wires.

    All three minor-value vectors are affine in the SAME Boolean unknowns.
    Lazy integer height inequalities need no guessed coefficient bound.
    Native UNSAT is NOT a certified exclusion; positives are fully replayed.
    """
    from threading import Timer
    import sys
    import time
    from pysat.solvers import Solver
    from compiler.weighted_range_cnf import WeightedRangeCNF
    from compiler.ternary_readout_geometry import add_integer_interval
    if not .1 <= seconds <= 5:
        raise ValueError('bounded targeted anchor budget required')
    result = dict(status='targeted_anchor_budget_NOT_infeasibility', input_forms=None,
                  search_variables=problem['A'].shape[1], height_rows=0,
                  minor_denominator=problem['denominator'], integer_divisibility_nogoods=0)
    D = problem['denominator']
    started = time.monotonic(); d = problem['A'].shape[1]; C = problem['C']; shifts = [np.zeros(d, dtype=np.int64)]
    truth_shifts = []
    for mask in (a, b):
        truth = np.zeros(len(B), dtype=np.int64)
        for j in range(B.shape[1]):
            if mask >> j & 1:
                truth ^= B[:, j]
        truth_shifts.append(truth); shifts.append(truth[problem['minor_rows']])
    cnf = WeightedRangeCNF(d, maximum_variables=100000); literals = list(range(1, d+1)); used = set()
    backend = 'g4' if sys.platform != 'win32' else 'm22'
    with Solver(name=backend, bootstrap_with=cnf.clauses) as solver:
        cursor = len(cnf.clauses)
        for iteration in range(256):
            left = seconds-(time.monotonic()-started)
            if left < .01:
                break
            timer = Timer(left, solver.interrupt); timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel(); solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                result['status'] = 'anchor_native_UNSAT_NOT_independently_certified'; break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            bits = np.asarray([assignment.get(j+1, 0) for j in range(d)], dtype=np.int64)
            views = [C @ (bits ^ shift) for shift in shifts]
            bad = [(v, int(i)) for v, values in enumerate(views)
                   for i in np.flatnonzero((values != 0) & (values != D))[:24] if (v, int(i)) not in used]
            if not any(np.any((v != 0) & (v != D)) for v in views):
                numerators = [problem['numerator'] @ (bits ^ shift) for shift in shifts]
                if any(np.any(v % D) for v in numerators):
                    # Exclude only this EXACT minor assignment. Rational
                    # Boolean readouts are not integer-radix coordinates.
                    cnf.add([-(j+1) if bit else j+1 for j, bit in enumerate(bits)])
                    for clause in cnf.clauses[cursor:]:
                        solver.add_clause(clause)
                    cursor = len(cnf.clauses); result['integer_divisibility_nogoods'] += 1
                    continue
                forms = [v//D for v in numerators]; actual = [v//D for v in views]
                if any(np.any(problem['A'] @ f != v) for f, v in zip(forms, actual)) or any(
                        np.any((actual[0] ^ actual[j+1]) != target) for j, target in enumerate(truth_shifts)):
                    raise ValueError('targeted anchor positive failed independent integer and XOR replay')
                result.update(status='exact_full_care_three_readout_anchor',
                    input_forms=[list(map(int, f)) for f in forms],
                    all_individual_integer_Boolean_heights_verified=True)
                break
            if not bad:
                raise ValueError('targeted anchor violates already encoded heights')
            try:
                for view, i in bad:
                    shift = shifts[view]; row = C[i]*(1-2*shift); offset = int(C[i] @ shift)
                    if D == 1:
                        add_integer_interval(cnf, literals, row, -offset, 1-offset)
                    else:
                        # Exact numerator membership{0,D},not the weaker
                        # interval0..D. This bit belongs to the SEARCH SAT
                        # model,not the constructed QUBO.
                        height = cnf.allocate()
                        add_integer_interval(cnf, [*literals, height], [*map(int, row), -D], -offset, -offset)
                    used.add((view, i))
                if len(cnf.clauses) > 400000 or len(used) > 1024:
                    raise ValueError('anchor CNF guard reached')
            except ValueError as error:
                if 'guard' not in str(error):
                    raise
                result.update(status='anchor_CNF_guard_NOT_infeasibility', encoding_error=str(error)); break
            for clause in cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(cnf.clauses)
        result.update(height_rows=len(used), CNF_variables=cnf.top, CNF_clauses=len(cnf.clauses),
                      seconds=time.monotonic()-started)
    return result


def pack(values):
    return sum(int(v) << i for i, v in enumerate(values))


def factor_quadratic(rows, linear):
    rows = list(rows); n = len(rows)
    if (not 1 <= n <= 44 or any(type(r) is not int or not 0 <= r < 1 << n for r in rows)
            or any(rows[i] >> i & 1 for i in range(n))
            or any((rows[i] >> j & 1) != (rows[j] >> i & 1) for i, j in combinations(range(n), 2))):
        raise ValueError('bounded alternating GF2 polar matrix required')
    rank = len(BinarySpan(tuple(rows)).basis); factors = []
    while any(rows):
        i = next(j for j, row in enumerate(rows) if row); j = (rows[i] & -rows[i]).bit_length()-1
        a, b = rows[j], rows[i]; factors.append((a, b)); linear ^= a & b
        for axis in range(n):
            rows[axis] ^= (b if a >> axis & 1 else 0) ^ (a if b >> axis & 1 else 0)
    if rank != 2*len(factors):
        raise ValueError('formal symplectic rank did not drop by two')
    return factors, linear, rank


def analyze(B, carry, *, anchor_seconds=0):
    B = np.asarray(B)
    if (B.ndim != 2 or not 1 <= B.shape[1] <= 44 or not 1 <= len(B) <= 16384
            or np.any((B != 0) & (B != 1)) or type(carry) is not int
            or carry < 0 or carry.bit_length() > len(B)):
        raise ValueError('bounded exact complete-care bits and literal carry required')
    n, size = B.shape[1], len(B); full = (1 << size)-1
    physical = list(map(pack, B.T)); pairs = list(combinations(range(n), 2))
    columns = [full, *physical, *(physical[i] & physical[j] for i, j in pairs)]
    span = BinarySpan(tuple(columns)); residual, coordinate = span.reduce(carry)
    report = dict(status='quadratic_carry_audit', rows=size, physical_variables=n,
        affine_rank=len(BinarySpan(tuple([full, *physical])).basis), quadratic_care_rank=len(span.basis),
        formal_quadratic_columns=len(columns), carry_is_physical_affine=not BinarySpan(tuple([full, *physical])).reduce(carry)[0],
        carry_in_quadratic_span=not residual, uniform_compiler_proved=False,
        scope='Exact supplied complete care. Quadratic membership is not a bound for arbitrary multi-stage cells or QUBOs.')
    if residual:
        pivot = residual.bit_length()-1; dual = 1 << pivot
        # Pull the final coordinate functional backwards through elimination.
        for p in sorted(span.basis):
            row, _ = span.basis[p]
            if (dual & row).bit_count() & 1:
                dual ^= 1 << p
        if any((dual & col).bit_count() & 1 for col in columns) or (dual & carry).bit_count() % 2 != 1:
            raise ValueError('quadratic nonmembership dual failed independent full-column replay')
        return dict(report, status='exact_carry_OUTSIDE_quadratic_span_on_THIS_chart',
            dual_rows=[i for i in range(size) if dual >> i & 1],
            dual_annihilates_every_affine_and_quadratic_column=True, dual_carry_parity=1)
    replay = 0
    for j, col in enumerate(columns):
        if coordinate >> j & 1:
            replay ^= col
    if replay != carry:
        raise ValueError('quadratic carry polynomial failed full-care replay')
    matrix = [0]*n; edges = []
    for k, (i, j) in enumerate(pairs):
        if coordinate >> (n+1+k) & 1:
            matrix[i] ^= 1 << j; matrix[j] ^= 1 << i; edges.append([i, j])
    constant = coordinate & 1; linear = coordinate >> 1 & ((1 << n)-1)
    factors, phase, rank = factor_quadratic(matrix, linear)
    def value(word):
        original = constant ^ ((linear & word).bit_count() & 1)
        for i, j in edges:
            original ^= (word >> i & 1) & (word >> j & 1)
        factored = constant ^ ((phase & word).bit_count() & 1)
        for a, b in factors:
            factored ^= ((a & word).bit_count() & 1)*((b & word).bit_count() & 1)
        return original, factored
    points = [0, *(1 << i for i in range(n)), *((1 << i) | (1 << j) for i, j in pairs)]
    if any(a != b for a, b in map(value, points)):
        raise ValueError('formal symplectic factorization failed every quadratic basis point')
    report.update(status='exact_carry_IN_quadratic_span_on_THIS_chart',
        representative=dict(constant=constant, linear_mask=linear, edges=edges),
        formal_polar_rank=rank, formal_AND_factor_count=len(factors),
        factored_phase=[constant, *[phase >> i & 1 for i in range(n)]],
        formal_basis_points_verified=len(points),
        NOT_a_minimum_rank_over_all_care_equivalent_polynomials=True,
        NOT_a_QUBO_auxiliary_lower_bound=True, factors=[])
    if report['affine_rank'] != n+1:
        report['factor_readout_status'] = 'rank_deficient_chart_requires_separate_readout_fit_NOT_infeasibility'
        return report
    problem = prepare_full_care(B); report['minor_denominator'] = problem['denominator']
    report['bounded_minor_full_care'] = problem.get('bounded_minor_full_care', False)
    all_free = True; parity_cache = {}; form_cache = {}
    def parity_truth(mask):
        if mask not in parity_cache:
            truth = np.zeros(size, dtype=np.int64)
            for i in range(n):
                if mask >> i & 1:
                    truth ^= B[:, i].astype(np.int64)
            parity_cache[mask] = truth
        return parity_cache[mask]
    def recover(mask):
        if mask not in form_cache:
            truth = parity_truth(mask)
            numerator = problem['numerator'] @ truth[problem['minor_rows']]; D = problem['denominator']
            integer = not np.any(numerator % D); form = numerator//D
            matches = integer and not np.any(problem['A'] @ form != truth)
            form_cache[mask] = list(map(int, form)) if matches else None
        return form_cache[mask]
    anchored_forms = []; anchored_phase = phase; anchored_constant = constant; all_anchored = True
    for a, b in factors:
        item = dict(linear_masks=[a, b], readouts=[])
        for mask in (a, b):
            form = recover(mask); all_free &= form is not None
            item['readouts'].append(dict(free_integer_affine_Boolean=form is not None,
                form=form,
                full_care_literal_height_replay=True))
        # ab = z XOR MAJ(z,z XOR a,z XOR b). The virtual even XORs
        # need not be free when the THREE anchored odd coordinates are.
        item['anchored_MAJ'] = None
        for anchor in (0, *(1 << i for i in range(n))):
            forms = [recover(mask) for mask in (anchor, anchor ^ a, anchor ^ b)]
            if all(f is not None for f in forms):
                total = [sum(f[i] for f in forms) for i in range(n+1)]
                item['anchored_MAJ'] = dict(anchor_mask=anchor, input_forms=forms, count_form=total)
                anchored_forms.append(total); anchored_phase ^= anchor
                break
        if item['anchored_MAJ'] is None and anchor_seconds:
            targeted = find_anchor(problem, B, a, b, seconds=anchor_seconds)
            item['targeted_anchor'] = targeted
            if targeted['input_forms'] is not None:
                forms = targeted['input_forms']; total = [sum(f[i] for f in forms) for i in range(n+1)]
                item['anchored_MAJ'] = dict(anchor_form=forms[0], input_forms=forms, count_form=total,
                                            source='targeted_joint_height_synthesis')
                anchored_forms.append(total)
                anchored_constant ^= forms[0][0] % 2
                anchored_phase ^= sum((v % 2) << i for i, v in enumerate(forms[0][1:]))
        if item['anchored_MAJ'] is None:
            all_anchored = False
        report['factors'].append(item)
    report['all_formal_AND_factors_have_free_integer_Boolean_inputs'] = all_free
    report['factor_readout_status'] = 'all_free' if all_free else 'some_virtual_XORs_are_NOT_free_integer_affine_Boolean'
    report['anchored_MAJ_mapping_all_factors_free'] = all_anchored
    if all_anchored:
        new_phase = [anchored_constant, *[anchored_phase >> i & 1 for i in range(n)]]
        values = problem['A'] @ np.asarray(new_phase, dtype=np.int64) % 2
        for form in anchored_forms:
            S = problem['A'] @ np.asarray(form, dtype=np.int64)
            if np.any((S < 0) | (S > 3)):
                raise ValueError('anchored majority count failed full-care range')
            values ^= S//2
        if pack(values) != carry:
            raise ValueError('anchored majority technology map failed full carry identity')
        report.update(anchored_count_forms=anchored_forms, anchored_lift_phase=new_phase,
                      anchored_full_care_carry_identity_verified=True)
    report['distinct_parity_readouts_checked'] = len(form_cache)
    return report
