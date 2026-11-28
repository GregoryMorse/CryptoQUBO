"""Quadratic-bit relaxation for an arbitrary affine count T in{0,1,2}.

Tminor=a+2b on an exact integer-unimodular minor. Bit1(C*a) is quadratic
in a even for SIGNED integer C. Lift a_j*a_k to independent search bits,
eliminate the physical affine output phase, and solve the resulting GF2
system. Inconsistent systems are exact restricted negatives. Consistent
lifted systems are NOT counts until products, one-hot bits, complete integer
heights and center are checked.

An accepted T is consumed DIRECTLY as an integer-affine form by the root.
It need not be decomposed into two Boolean readouts; no hidden QUBO variables
are introduced by these search parameters.
"""
from itertools import combinations
from threading import Timer
import hashlib
import json
import sys
import time
import numpy as np
from compiler.three_count_wire_completion import context as wire_context
from compiler.non_dyadic_count_packets import zero_codes
from compiler.weighted_count_wire_completion import two_readout_root_weights


def half_masks(coefficients):
    coefficients = tuple(coefficients); d = len(coefficients)
    if (not 1 <= d <= 49 or any(type(v) is not int for v in coefficients)
            or sum(map(abs, coefficients)) >= 2**48):
        raise ValueError('bounded exact signed half-bit coefficients required')
    low = sum((v & 1) << j for j, v in enumerate(coefficients))
    linear = sum(((v//2) & 1) << j for j, v in enumerate(coefficients))
    pairs = sum(((coefficients[j] & 1)*(coefficients[k] & 1)) << i
                for i, (j, k) in enumerate(combinations(range(d), 2)))
    return low, linear, pairs


def binary_space(equations, variables, selectors, *, minimum_selected=3):
    """Bounded exact XOR elimination, selectors in the LOW bit positions.

    High-pivot elimination gives all projected selector constraints directly
    as the rows with selector-only pivots. Prefix exclusions are independently
    XOR-replayed. Full surviving spaces check every original equation using
    bit-parallel parameter columns, not exponential assignment enumeration.
    """
    if (type(variables) is not int or not 1 <= variables <= 1300
            or not 1 <= selectors <= min(8, variables) or not 1 <= minimum_selected <= selectors
            or not 1 <= len(equations) <= 32768):
        raise ValueError('bounded lifted XOR system required')
    basis = {}; selector_mask = (1 << selectors)-1
    def replay(proof, expected):
        indices = [j for j in range(proof.bit_length()) if proof >> j & 1]
        mask = rhs = 0
        for j in indices:
            mask ^= equations[j][0]; rhs ^= equations[j][1]
        if (mask, rhs) != expected:
            raise ValueError('lifted XOR certificate failed independent replay')
        return indices
    def projected():
        rows = [(m, r, p) for pivot, (m, r, p) in basis.items() if pivot < selectors]
        values = [s for s in range(1 << selectors)
                  if all(((m & s).bit_count() & 1) == r for m, r, _p in rows)]
        return rows, values
    for index, (mask, rhs) in enumerate(equations):
        if (type(mask) is not int or not 0 <= mask < 1 << variables
                or type(rhs) is not int or rhs not in (0, 1)):
            raise ValueError('literal exact lifted XOR row required')
        proof = 1 << index
        while mask:
            pivot = mask.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (mask, rhs, proof); break
            row, value, prior = basis[pivot]
            mask ^= row; rhs ^= value; proof ^= prior
        if not mask and rhs:
            return dict(status='exact_GF2_contradiction', checked_equations=index+1,
                proof_equation_indices=replay(proof, (0, 1)), exact_equation_xor=[0, 1],
                rank=len(basis), nullity=None)
        if (index+1) % 64 == 0 or index+1 == len(equations):
            rows, values = projected()
            if not any(v.bit_count() >= minimum_selected for v in values):
                return dict(status='exact_no_productive_old_projection', checked_equations=index+1,
                    possible_old_subsets=values, rank=len(basis), nullity=None,
                    selector_constraints=[dict(mask=m, rhs=r,
                        proof_equation_indices=replay(p, (m, r))) for m, r, p in rows])
    free = [j for j in range(variables) if j not in basis]
    def finish(value, homogeneous):
        for pivot in sorted(basis):
            row, rhs, _proof = basis[pivot]
            bit = ((row & value).bit_count() & 1) ^ (0 if homogeneous else rhs)
            value |= bit << pivot
        return value
    particular = finish(0, False)
    nullspace = [finish(1 << j, True) for j in free]
    parameter_columns = [0]*variables
    for j, vector in enumerate(nullspace):
        bits = vector
        while bits:
            low = bits & -bits; bits ^= low
            parameter_columns[low.bit_length()-1] |= 1 << j
    for mask, rhs in equations:
        if ((mask & particular).bit_count() & 1) != rhs:
            raise ValueError('lifted particular word violates an original equation')
        parity = 0; bits = mask
        while bits:
            low = bits & -bits; bits ^= low
            parity ^= parameter_columns[low.bit_length()-1]
        if parity:
            raise ValueError('lifted nullspace violates an original equation')
    _rows, values = projected()
    return dict(status='exact_GF2_affine_space', checked_equations=len(equations),
        rank=len(basis), nullity=len(free), particular=particular, nullspace=nullspace,
        parameter_columns=parameter_columns, possible_old_subsets=values,
        productive_old_subsets=[v for v in values if v.bit_count() >= minimum_selected],
        every_original_equation_checked=True)


def context(problem, old):
    ctx = wire_context(problem, old); d, k = ctx['d'], ctx['k']
    pairs = list(combinations(range(d), 2))
    ctx.update(a_offset=k, b_offset=k+d, pair_offset=k+2*d, pairs=pairs,
               lifted_variables=k+2*d+len(pairs))
    def masks(row):
        low, linear, pair = half_masks(tuple(map(int, row)))
        return low << k, (linear << k) | (low << (k+d)) | (pair << (k+2*d))
    ctx['digit_masks'] = [masks(row) for row in problem['C']]
    center = 2*problem['numerator'][0]+problem['numerator'][1:].sum(axis=0)
    ctx['center_masks'] = masks(center)
    ctx['row_order'] = tuple(dict.fromkeys((*ctx['minor'],
        *range(0, len(ctx['rows']), max(1, len(ctx['rows'])//128)), *range(len(ctx['rows'])))))
    return ctx


def equations(ctx, U, weights):
    U = np.asarray(U)
    if (tuple(weights) not in two_readout_root_weights() or U.dtype.kind not in 'iu'
            or U.shape != (len(ctx['rows']),) or np.any((U < 0) | (U > 6))):
        raise ValueError('exact two-count total and reviewed centered two-output root required')
    shift = (sum(weights)-7)//2; profiles = {}
    for value in np.flatnonzero(np.bincount(U.astype(np.int64, copy=False), minlength=7)):
        u = int(value); h = [0, 0, 0]; allowed = []
        for t in range(3):
            codes = zero_codes(u+t+shift, weights)
            if not codes:
                continue
            parity = {code.bit_count() & 1 for code in codes}
            if len(parity) != 1:
                raise ValueError('ternary root has conflicting zero parities')
            allowed.append(t); h[t] = next(iter(parity))
        if not allowed:
            return None, None, dict(status='exact_no_ternary_domain_at_source_row',
                row=int(np.flatnonzero(U == u)[0]), U=u, weights=list(weights), shift=shift)
        profiles[u] = (h[0], h[0] ^ h[1], h[0] ^ h[2], tuple(allowed))
    Gminor = sum(profiles[int(U[i])][0] << j for j, i in enumerate(ctx['minor']))
    Aminor = sum(profiles[int(U[i])][1] << j for j, i in enumerate(ctx['minor']))
    Bminor = sum(profiles[int(U[i])][2] << j for j, i in enumerate(ctx['minor']))
    result = [(ctx['center_masks'][0], 0), (ctx['center_masks'][1], 1)]
    sources = [dict(kind='center_low_parity'), dict(kind='center_high_parity')]
    for i in ctx['row_order']:
        g, alpha, beta, allowed = profiles[int(U[i])]
        low, high = ctx['digit_masks'][i]; row = ctx['rows'][i]
        phase = ((row & Aminor) << ctx['a_offset']) | ((row & Bminor) << ctx['b_offset'])
        mask = (low if alpha else 0) ^ (high if beta else 0) ^ phase ^ ctx['delta'][i]
        rhs = g ^ ((row & Gminor).bit_count() & 1)
        result.append((mask, rhs)); sources.append(dict(kind='output_phase_eliminated', row=i))
        domain = []
        if len(allowed) == 1:
            domain = [(low, allowed[0] & 1), (high, allowed[0] >> 1)]
        elif allowed == (0, 1):
            domain = [(high, 0)]
        elif allowed == (0, 2):
            domain = [(low, 0)]
        elif allowed == (1, 2):
            domain = [(low ^ high, 1)]
        for mask, rhs in domain:
            result.append((mask, rhs)); sources.append(dict(kind='ternary_domain', row=i))
    if len(result) > 32768:
        raise ValueError('ternary geometry equation allocation guard reached')
    return result, sources, None


def geometry(ctx, U, weights):
    rows, sources, failure = equations(ctx, U, weights)
    if failure is not None:
        return failure
    result = binary_space(rows, ctx['lifted_variables'], ctx['k'])
    result.update(weights=list(weights), shift=(sum(weights)-7)//2,
        lifted_search_variables=ctx['lifted_variables'], equations=len(rows),
        integer_heights_NOT_yet_verified=True,
        scope='Necessary lifted quadratic-bit relaxation for THIS two-count total and ANY centered affine ternary readout; free phase and3+ old retirement.')
    if result['status'] == 'exact_GF2_contradiction':
        result['proof_sources'] = [sources[i] for i in result['proof_equation_indices']]
    return result


def lifted_word(ctx, minor_values, selected):
    if (len(minor_values) != ctx['d'] or any(type(v) is not int or v not in (0, 1, 2) for v in minor_values)
            or type(selected) is not int or not 0 <= selected < 1 << ctx['k']):
        raise ValueError('literal ternary minor and old-selector word required')
    a = sum((v & 1) << j for j, v in enumerate(minor_values))
    b = sum((v >> 1) << j for j, v in enumerate(minor_values))
    pairs = sum(((a >> j & 1)*(a >> k & 1)) << i for i, (j, k) in enumerate(ctx['pairs']))
    return selected | (a << ctx['a_offset']) | (b << ctx['b_offset']) | (pairs << ctx['pair_offset'])


def witness(ctx, U, weights, word):
    if type(word) is not int or not 0 <= word < 1 << ctx['lifted_variables']:
        raise ValueError('bounded literal lifted assignment required')
    d = ctx['d']; mask = (1 << d)-1
    a = word >> ctx['a_offset'] & mask; b = word >> ctx['b_offset'] & mask
    if a & b:
        return None
    minor = [((a >> j) & 1)+2*((b >> j) & 1) for j in range(d)]
    selectors = word & ((1 << ctx['k'])-1)
    if selectors.bit_count() < 3 or lifted_word(ctx, minor, selectors) != word:
        return None
    problem = ctx['problem']; values = problem['C'] @ np.asarray(minor, dtype=np.int64)
    if np.any((values < 0) | (values > 2)):
        return None
    form = problem['numerator'] @ np.asarray(minor, dtype=np.int64)
    if 2*form[0]+sum(form[1:]) != 2:
        return None
    S = np.asarray(U, dtype=np.int64)+values+(sum(weights)-7)//2
    codes = [zero_codes(int(s), weights) for s in S]
    if not all(codes):
        return None
    output = np.asarray([c[0].bit_count() & 1 for c in codes], dtype=np.int64)
    selected = [j for j in range(ctx['k']) if selectors >> j & 1]
    target = ctx['old'][:, selected].sum(axis=1) % 2
    phase = problem['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
    if np.any(output ^ target ^ (problem['A'] @ phase % 2)):
        return None
    return dict(ternary_form=list(map(int, form)), selected=selected, affine_delta=list(map(int, phase)),
                full_integer_range_and_center_verified=True,
                Boolean_decomposition_NOT_required_for_direct_integer_root=True)


def consistency_cnf(ctx, space):
    """Parameterize the FULL lifted space; enforce actual product meanings."""
    from compiler.weighted_range_cnf import WeightedRangeCNF
    if space['status'] != 'exact_GF2_affine_space' or space['nullity'] > 1300:
        raise ValueError('complete bounded lifted affine space required')
    cnf = WeightedRangeCNF(space['nullity'], maximum_variables=120000)
    literals = []
    for i, column in enumerate(space['parameter_columns']):
        value = -cnf.truth; bits = column
        while bits:
            low = bits & -bits; bits ^= low
            value = cnf.xor(value, low.bit_length())
        if space['particular'] >> i & 1:
            value = -value
        literals.append(value)
    a = literals[ctx['a_offset']:ctx['a_offset']+ctx['d']]
    b = literals[ctx['b_offset']:ctx['b_offset']+ctx['d']]
    for first, second in zip(a, b):
        cnf.add([-first, -second])
    for i, (j, k) in enumerate(ctx['pairs']):
        actual = cnf.conjunction(a[j], a[k]); represented = literals[ctx['pair_offset']+i]
        cnf.add([-actual, represented]); cnf.add([actual, -represented])
    for pair in combinations(range(ctx['k']), 2):
        cnf.add([s for j, s in enumerate(literals[:ctx['k']]) if j not in pair])
    return cnf, literals


def add_integer_interval(cnf, literals, coefficients, lower, upper):
    """Signed/aliased/constant literal affine sum; preserve all offsets."""
    if len(literals) != len(coefficients):
        raise ValueError('aligned signed integer literal expression required')
    offset = 0; terms = {}
    for literal, coefficient in zip(literals, map(int, coefficients)):
        if literal == cnf.truth:
            offset += coefficient
        elif literal != -cnf.truth:
            if literal < 0:
                offset += coefficient
            variable = abs(literal)
            terms[variable] = terms.get(variable, 0)+(coefficient if literal > 0 else -coefficient)
    cnf.add([cnf.encode(tuple(sorted((v, w) for v, w in terms.items() if w)), lower-offset, upper-offset)])


def model_fingerprint(ctx, U, weights):
    digest = hashlib.sha256()
    digest.update(str((ctx['problem']['A'].shape, ctx['old'].shape, tuple(weights), ctx['minor'])).encode('ascii'))
    for array in (ctx['problem']['A'], ctx['problem']['C'], ctx['problem']['numerator'],
                  ctx['old'], np.asarray(U)):
        digest.update(np.asarray(array, dtype='<i8').tobytes())
    return digest.hexdigest()


def cnf_fingerprint(cnf):
    return hashlib.sha256(json.dumps([cnf.top, cnf.clauses], separators=(',', ':')).encode('ascii')).hexdigest()


def replay_exclusion(ctx, U, weights, record):
    """Rebuild geometry, parameterization and height rows BEFORE RUP replay."""
    from scripts.certify_affine_root_enumeration import replay_rup
    if (record.get('status') != 'exact_ternary_consistency_excluded'
            or record.get('model_fingerprint') != model_fingerprint(ctx, U, weights)
            or not isinstance(record.get('proof_lines'), list)):
        raise ValueError('source-bound exact ternary consistency proof required')
    space = geometry(ctx, U, weights)
    if space['status'] != 'exact_GF2_affine_space':
        raise ValueError('proof source no longer has the specified full lifted space')
    cnf, literals = consistency_cnf(ctx, space)
    d = ctx['d']; ab = [*literals[ctx['a_offset']:ctx['a_offset']+d],
                         *literals[ctx['b_offset']:ctx['b_offset']+d]]
    problem = ctx['problem']; center = 2*problem['numerator'][0]+problem['numerator'][1:].sum(axis=0)
    add_integer_interval(cnf, ab, [*center, *(2*center)], 2, 2)
    indices = record['encoded_height_rows']
    if (len(indices) != len(set(indices)) or len(indices) > 1024
            or any(type(i) is not int or not 0 <= i < len(problem['C']) for i in indices)):
        raise ValueError('distinct bounded replayed ternary height rows required')
    for i in indices:
        row = problem['C'][i]
        add_integer_interval(cnf, ab, [*row, *(2*row)], 0, 2)
    if (cnf.top != record['SAT_variables'] or len(cnf.clauses) != record['SAT_clauses']
            or cnf_fingerprint(cnf) != record['source_CNF_sha256']
            or cnf.top > 25000 or len(cnf.clauses) > 100000
            or len(record['proof_lines']) > 10000
            or sum(map(len, record['proof_lines'])) > 2**21):
        raise ValueError('source-exact bounded ternary consistency CNF/proof required')
    return replay_rup(cnf.clauses, record['proof_lines'], cnf.top)


def fit(ctx, U, weights, space, *, seconds=3, certify_unsat=False):
    """Try consistent products and complete integer heights after relaxation.

    All successes replay complete source care. SAT timeouts/encoding guards
    stay unknown. Native UNSAT is not promoted to an exact exclusion without
    a separately replayed proof (deliberately not a certificate in this scout).
    """
    from pysat.solvers import Solver
    if not .1 <= seconds <= 15 or type(certify_unsat) is not bool:
        raise ValueError('finite ternary consistency budget required')
    started = time.monotonic(); deadline = started+seconds
    report = dict(status='ternary_consistency_budget_NOT_infeasibility', witness=None,
        free_parameters=space['nullity'], encoded_height_rows=[], iterations=0,
        SAT_variables=None, SAT_clauses=None, SAT_reported_UNSAT_independently_certified=False,
        model_fingerprint=model_fingerprint(ctx, U, weights))
    try:
        cnf, literals = consistency_cnf(ctx, space)
        a = literals[ctx['a_offset']:ctx['a_offset']+ctx['d']]
        b = literals[ctx['b_offset']:ctx['b_offset']+ctx['d']]
        ab = [*a, *b]; problem = ctx['problem']
        center = 2*problem['numerator'][0]+problem['numerator'][1:].sum(axis=0)
        add_integer_interval(cnf, ab, [*center, *(2*center)], 2, 2)
    except (ValueError, MemoryError) as error:
        return dict(report, status='ternary_consistency_encoding_guard_NOT_infeasibility',
                    encoding_error=str(error), seconds=time.monotonic()-started)
    backend = 'g4' if sys.platform != 'win32' else 'm22'
    used = set()
    use_proof = certify_unsat and backend == 'g4'
    with Solver(name=backend, bootstrap_with=cnf.clauses, with_proof=use_proof) as solver:
        cursor = len(cnf.clauses)
        for iteration in range(256):
            report['iterations'] = iteration+1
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
                report['status'] = 'ternary_SAT_reported_UNSAT_NOT_independently_certified'
                if use_proof and cnf.top <= 25000 and len(cnf.clauses) <= 100000:
                    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
                    lines = explicit_empty_step(solver.get_proof())
                    if len(lines) <= 10000 and sum(map(len, lines)) <= 2**21:
                        try:
                            proof = replay_rup(cnf.clauses, lines, cnf.top)
                        except ValueError as error:
                            report['proof_replay_error'] = str(error)
                        else:
                            report.update(status='exact_ternary_consistency_excluded', independent_RUP=proof,
                                proof_lines=lines, source_CNF_sha256=cnf_fingerprint(cnf),
                                SAT_reported_UNSAT_independently_certified=True)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            word = space['particular']
            for j, vector in enumerate(space['nullspace']):
                if assignment.get(j+1, 0):
                    word ^= vector
            d = ctx['d']; mask = (1 << d)-1
            low = word >> ctx['a_offset'] & mask; high = word >> ctx['b_offset'] & mask
            if low & high:
                raise ValueError('SAT ternary minor one-hot constraint failed')
            minor = [((low >> j) & 1)+2*((high >> j) & 1) for j in range(d)]
            selected = word & ((1 << ctx['k'])-1)
            if selected.bit_count() < 3 or lifted_word(ctx, minor, selected) != word:
                raise ValueError('SAT lifted-product or old-selector consistency failed')
            heights = problem['C'] @ np.asarray(minor, dtype=np.int64)
            bad = np.flatnonzero((heights < 0) | (heights > 2))
            if not len(bad):
                found = witness(ctx, U, weights, word)
                if found is None:
                    raise ValueError('SAT consistent full integer heights failed root/phase replay')
                report.update(status='exact_full_care_affine_ternary_count_found', witness=found,
                              lifted_word=word, direct_root_requires_no_new_readout_ports=True)
                break
            added = [int(i) for i in bad if int(i) not in used][:32]
            if not added:
                raise ValueError('SAT assignment violates already encoded integer-height rows')
            try:
                for i in added:
                    row = problem['C'][i]
                    add_integer_interval(cnf, ab, [*row, *(2*row)], 0, 2)
                    used.add(i); report['encoded_height_rows'].append(i)
                if len(cnf.clauses) > 500000 or len(used) > 1024:
                    raise ValueError('bounded ternary consistency CNF/row guard reached')
            except (ValueError, MemoryError) as error:
                report.update(status='ternary_consistency_encoding_guard_NOT_infeasibility', encoding_error=str(error))
                break
            for clause in cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(cnf.clauses)
        report.update(SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses), SAT_backend=backend)
    report['seconds'] = time.monotonic()-started
    return report
