"""Synthesize ANY affine Boolean readout for a fixed gated parity G^D*w.

G,D may be nonlinear truths of earlier counter ports. The unknown w is an
integer-affine expression of the original physical parent coordinates.
Phase elimination is linear on a unimodular minor. Boolean INTEGER heights
remain mandatory; a parity solution is not a physical circuit.
"""
from itertools import combinations
from threading import Timer
import sys
import time
import numpy as np
from compiler.three_count_wire_completion import linear_space
from compiler.weighted_count_wire_completion import word_with_wire_minor
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.ternary_readout_geometry import add_integer_interval


def geometry(ctx, G, D, *, minimum_retired=4):
    rows = len(ctx['rows'])
    if (any(type(v) is not int or v < 0 or v.bit_length() > rows for v in (G, D))
            or not 3 <= minimum_retired <= ctx['k']):
        raise ValueError('exact bounded gate columns and valid retirement threshold required')
    gm = sum((G >> i & 1) << j for j, i in enumerate(ctx['minor']))
    dm = sum((D >> i & 1) << j for j, i in enumerate(ctx['minor']))
    equations = [(ctx['center_row'], 1)]; source = [-1]
    order = ctx['weighted_row_order']
    for checked, i in enumerate(order, 1):
        row = ctx['rows'][i]
        wire = (row if D >> i & 1 else 0) ^ (row & dm)
        equations.append((wire | (ctx['delta'][i] << ctx['d']), (G >> i & 1) ^ ((row & gm).bit_count() & 1)))
        source.append(i)
        if checked % 64 and checked != rows:
            continue
        result = linear_space(equations, ctx['d']+ctx['k'])
        if result['status'] == 'exact_GF2_contradiction':
            result['proof_source_rows'] = [source[j] for j in result['proof_equation_indices']]
            break
        subsets = {result['particular'] >> ctx['d']}
        for vector in result['nullspace']:
            v = vector >> ctx['d']
            if v:
                subsets |= {s ^ v for s in tuple(subsets)}
        result['possible_old_subsets'] = sorted(subsets)
        result['productive_old_subsets'] = [s for s in sorted(subsets) if s.bit_count() >= minimum_retired]
        if not result['productive_old_subsets']:
            result['status'] = 'exact_no_productive_old_subset_in_prefix'; break
    result.update(source_rows_checked=checked, equations=len(equations), minimum_retired=minimum_retired,
        scope='THIS fixed G/D truth pair; ANY centered INTEGER-affine Boolean readout,free physical phase and old subset. Integer heights deferred.')
    if result['status'] == 'exact_GF2_affine_space' and checked != rows:
        raise ValueError('surviving gated space did not check every source row')
    return result


def witness(ctx, G, D, word, *, minimum_retired=4):
    d, k = ctx['d'], ctx['k']; p = ctx['problem']
    if type(word) is not int or not 0 <= word < 1 << (d+k):
        raise ValueError('literal aligned gated completion word required')
    selected = [j for j in range(k) if word >> (d+j) & 1]
    if len(selected) < minimum_retired:
        return None
    minor = np.asarray([word >> j & 1 for j in range(d)], dtype=np.int64)
    values = p['C'] @ minor
    if np.any((values != 0) & (values != 1)):
        return None
    form = p['numerator'] @ minor
    if 2*form[0]+sum(form[1:]) != 1:
        return None
    output = np.asarray([(G >> i & 1) ^ ((D >> i & 1)*int(v)) for i, v in enumerate(values)], dtype=np.int64)
    target = ctx['old'][:, selected].sum(axis=1) % 2
    phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
    if np.any(output ^ target ^ (p['A'] @ phase % 2)):
        return None
    return dict(wire_form=list(map(int, form)), selected=selected, affine_delta=list(map(int, phase)),
        full_care_integer_Boolean_range_and_center_verified=True)


def fit(ctx, G, D, space, *, seeds=(), seconds=2, minimum_retired=4):
    """Known valid readout seeds,then small exhaustive spaces or lazy SAT.

    Native SAT-UNSAT is deliberately NOT a certified negative. Full small
    height spaces may be excluded by literal exhaustive integer replay.
    Search auxiliaries never become physical output QUBO variables.
    """
    from pysat.solvers import Solver
    if space['status'] != 'exact_GF2_affine_space' or not .1 <= seconds <= 10:
        raise ValueError('full bounded gated space and finite height budget required')
    started = time.monotonic(); deadline = started+seconds
    result = dict(status='gated_Boolean_height_budget_NOT_infeasibility', witness=None,
        free_parameters=space['nullity'], seed_words_checked=0, height_words_checked=0)
    tried = set()
    for minor in seeds:
        if time.monotonic() >= deadline:
            break
        word = word_with_wire_minor(space, minor, ctx['d'])
        if word is None or word in tried or (word >> ctx['d']).bit_count() < minimum_retired:
            continue
        tried.add(word); result['seed_words_checked'] += 1
        found = witness(ctx, G, D, word, minimum_retired=minimum_retired)
        if found is not None:
            return dict(result, status='exact_full_care_gated_Boolean_readout_found', witness=found,
                        completion_word=word, seconds=time.monotonic()-started)
    if space['nullity'] <= 6:
        candidates = [space['particular']]
        for vector in space['nullspace']:
            candidates += [w ^ vector for w in tuple(candidates)]
        for word in candidates:
            if time.monotonic() >= deadline:
                break
            if word in tried:
                continue
            result['height_words_checked'] += 1
            found = witness(ctx, G, D, word, minimum_retired=minimum_retired)
            if found is not None:
                return dict(result, status='exact_full_care_gated_Boolean_readout_found', witness=found,
                            completion_word=word, seconds=time.monotonic()-started)
        else:
            result['status'] = 'exact_no_Boolean_height_in_THIS_small_gated_space'
        return dict(result, seconds=time.monotonic()-started)
    cnf = WeightedRangeCNF(space['nullity'], maximum_variables=100000); literals = []
    for i in range(ctx['d']+ctx['k']):
        literal = cnf.truth if space['particular'] >> i & 1 else -cnf.truth
        for j, vector in enumerate(space['nullspace']):
            if vector >> i & 1:
                literal = cnf.xor(literal, j+1)
        literals.append(literal)
    b = literals[:ctx['d']]; selectors = literals[ctx['d']:]
    for omitted in combinations(range(ctx['k']), minimum_retired-1):
        cnf.add([s for j, s in enumerate(selectors) if j not in omitted])
    p = ctx['problem']; center = 2*p['numerator'][0]+p['numerator'][1:].sum(axis=0)
    add_integer_interval(cnf, b, center, 1, 1)
    used = set(); result['encoded_height_rows'] = []
    backend = 'g4' if sys.platform != 'win32' else 'm22'
    with Solver(name=backend, bootstrap_with=cnf.clauses) as solver:
        cursor = len(cnf.clauses)
        for iteration in range(256):
            left = deadline-time.monotonic()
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
                result['status'] = 'gated_height_native_UNSAT_NOT_independently_certified'; break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            word = space['particular']
            for j, vector in enumerate(space['nullspace']):
                if assignment.get(j+1, 0):
                    word ^= vector
            minor = np.asarray([word >> j & 1 for j in range(ctx['d'])], dtype=np.int64)
            values = p['C'] @ minor; bad = np.flatnonzero((values != 0) & (values != 1))
            if not len(bad):
                found = witness(ctx, G, D, word, minimum_retired=minimum_retired)
                if found is None:
                    raise ValueError('gated Boolean-height SAT assignment failed full phase/center replay')
                result.update(status='exact_full_care_gated_Boolean_readout_found', witness=found, completion_word=word)
                break
            added = [int(i) for i in bad if int(i) not in used][:32]
            if not added:
                raise ValueError('SAT violated an encoded gated readout height row')
            try:
                for i in added:
                    add_integer_interval(cnf, b, p['C'][i], 0, 1)
                    used.add(i); result['encoded_height_rows'].append(i)
                if len(cnf.clauses) > 400000 or len(used) > 1024:
                    raise ValueError('gated readout CNF guard reached')
            except ValueError as error:
                if 'guard' not in str(error):
                    raise
                result.update(status='gated_height_CNF_guard_NOT_infeasibility', encoding_error=str(error)); break
            for clause in cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(cnf.clauses)
        result.update(SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses), SAT_backend=backend)
    return dict(result, seconds=time.monotonic()-started)
