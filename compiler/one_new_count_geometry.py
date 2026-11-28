"""Quadratic-signature-first discovery of one NEW usable count output.

For integer f=c+sum(a_i*x_i), bit1(f) modulo physical affine parity is
the clique sum_{i<j}(a_i mod2)(a_j mod2)*x_i*x_j. Thus a small geometry
master chooses coefficient parities and retained counts BEFORE the full
integer0..3range fit. Positive outputs have a linear parity decoder and
are directly composable,unlike arbitrary truth-table feature matches.
"""
from itertools import combinations
from threading import Timer
import sys
import time
import numpy as np
from compiler.current_care_technology import pack
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.integer_count_range import fit
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def complement_taxonomy(g):
    """Check the actual chart assumptions of the three-mask norm split.

    Delta_complementQ(a) has linear part (|a|+1)*a.x. Constant target
    delta and odd old masks therefore force XOR(even NEW masks)=0.
    Three distinct nonzero masks:allodd,orallevenwithaXORbXORc=0.
    Zero masks are dominated outputs,not a missing compact family.
    """
    B, n = g['B'], g['n']
    words = list(map(int, B.astype(np.uint64) @ (np.uint64(1) << np.arange(n, dtype=np.uint64))))
    index = {w: i for i, w in enumerate(words)}
    full = (1 << n)-1
    if len(index) != len(words) or any(w ^ full not in index for w in words):
        raise ValueError('complete care must be invariant under simultaneous physical complement')
    delta = {((g['target'] >> i) ^ (g['target'] >> index[w ^ full])) & 1 for i, w in enumerate(words)}
    if len(delta) != 1 or any((sum(f[1:]) & 1) != 1 for f in g['forms']):
        raise ValueError('constant target complement delta and odd oldcount masks required')
    return dict(complement_pairs_verified=len(words)//2, constant_target_delta=delta.pop(),
        old_masks_all_odd=True, affine_source_rank=n+1,
        necessary_condition='XORofallEVENnewmasks=0',
        three_distinct_nonzero_branches=['all_odd', 'all_even_XORzero'],
        zero_masks_are_dominated_parallel_outputs=True)


def geometry(B, target, forms, retained, *, new_outputs=1, native_equations=False, at_most=False,
             mask_mode='unrestricted'):
    return _geometry(B, target, forms, retained, new_outputs=new_outputs,
                     native_equations=native_equations, at_most=at_most, mask_mode=mask_mode,
                     maximum_rows=8192, maximum_inputs=40)


def _geometry(B, target, forms, retained, *, new_outputs=1, native_equations=False, at_most=False,
              mask_mode='unrestricted', maximum_rows, maximum_inputs):
    from pysat.card import CardEnc, EncType
    B = np.asarray(B, dtype=np.int64)
    if ((maximum_rows, maximum_inputs) not in ((8192, 40), (16384, 48))
            or B.ndim != 2 or not 1 <= len(B) <= maximum_rows or not 1 <= B.shape[1] <= maximum_inputs
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or type(retained) is not int or not (0 if at_most else 1) <= retained <= 6
            or not (1 if at_most else max(1, retained)) <= len(forms) <= 128
            or type(new_outputs) is not int or not 1 <= new_outputs <= (5 if maximum_rows == 8192 else 8)
            or mask_mode not in ('unrestricted', 'odd', 'even_zero_sum')
            or (mask_mode == 'even_zero_sum' and new_outputs != 3)):
        raise ValueError('bounded exact one-new-count geometry required')
    n = B.shape[1]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    physical = [(1 << len(B))-1, *map(pack, B.T)]
    affine = BinarySpan(tuple(physical))
    if len(affine.basis) != n+1:
        raise ValueError('independent full-care physical affine frame required')
    fs = set()
    for f in forms:
        if len(f) != n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('bounded literal oldcount forms required')
        fs.add(min(tuple(f), (3-f[0], *[-v for v in f[1:]])))
    fs = sorted(fs)
    S = A @ np.asarray(fs, dtype=np.int64).T
    if (not at_most and len(fs) < retained) or np.any((S < 0) | (S > 3)):
        raise ValueError('enough distinct full-care oldcounts required')
    high = list(map(pack, (S//2).T))
    pairs = list(combinations(range(n), 2))
    q = [affine.reduce(physical[i+1]&physical[j+1])[0] for i, j in pairs]
    old = [affine.reduce(c)[0] for c in high]
    wanted = affine.reduce(target)[0]
    space = BinarySpan(tuple(q))
    if any(space.reduce(c)[0] for c in old):
        raise ValueError('old count high bit lost its quadratic clique identity')
    if space.reduce(wanted)[0]:
        return dict(status='target_outside_quadratic_care_span_NOT_general_QUBO_exclusion',
                    B=B, retained=retained, new_outputs=new_outputs, at_most=at_most, mask_mode=mask_mode)
    pivots = sorted(space.basis)
    compact = lambda c: sum((c >> p & 1) << i for i, p in enumerate(pivots))
    if len(BinarySpan(tuple(compact(v[0]) for v in space.basis.values())).basis) != len(pivots):
        raise ValueError('quadratic care projection not injective')
    q, old, wanted = list(map(compact, q)), list(map(compact, old)), compact(wanted)
    cnf = WeightedRangeCNF(new_outputs*n+len(fs), maximum_variables=180000)
    selectors = list(range(new_outputs*n+1, new_outputs*n+len(fs)+1))
    cardinality = CardEnc.atmost if at_most else CardEnc.equals
    bound = min(retained, len(selectors)) if at_most else retained
    card = cardinality(lits=selectors, bound=bound, top_id=cnf.top, encoding=EncType.seqcounter)
    # A tautological at-most bound may return nv=0. Never recycle primary
    # input/truth IDs merely because the cardinality encoder added no clauses.
    cnf.top = max(cnf.top, card.nv)
    for clause in card.clauses:
        cnf.add(clause)
    clique = [cnf.conjunction(out*n+i+1, out*n+j+1) for out in range(new_outputs) for i, j in pairs]
    for out in range(new_outputs-1):
        equal = cnf.truth
        for i in reversed(range(n)):
            a, b = out*n+i+1, (out+1)*n+i+1
            cnf.add([-equal, -a, b])
            equal = cnf.conjunction(equal, -cnf.xor(a, b))
        cnf.add([-equal])
    equations = []
    for bit in range(len(pivots)):
        signal = -cnf.truth
        terms = []
        for literal, column in zip([*clique, *selectors], [*(q*new_outputs), *old]):
            if column >> bit & 1:
                if native_equations:
                    terms.append(literal)
                else:
                    signal = cnf.xor(signal, literal)
        if native_equations:
            equations.append((terms, bool(wanted >> bit & 1)))
        else:
            cnf.add([signal if wanted >> bit & 1 else -signal])
    g = dict(status='one_new_count_quadratic_signature_prepared', cnf=cnf, n=n, B=B, A=A,
        affine=affine, high=high, forms=fs, q=q, old=old, target=target, wanted=wanted,
        pairs=pairs, quadratic_care_rank=len(pivots), retained=retained, new_outputs=new_outputs,
        native_xor_equations=equations, at_most=at_most, mask_mode=mask_mode)
    if mask_mode != 'unrestricted':
        g['complement_taxonomy'] = complement_taxonomy(g)
        extra = [([out*n+i+1 for i in range(n)], mask_mode == 'odd') for out in range(new_outputs)]
        if mask_mode == 'even_zero_sum':
            extra += [([out*n+i+1 for out in range(3)], False) for i in range(n)]
        for literals, rhs in extra:
            if native_equations:
                equations.append((literals, rhs))
            else:
                signal = -cnf.truth
                for v in literals:
                    signal = cnf.xor(signal, v)
                cnf.add([signal if rhs else -signal])
    return g


def solve(problem, B, target, forms, environment=None, *, retained=3, seconds=20, range_seconds=1.2,
          new_outputs=1, backend='cnf', native_package=None, flatten_native_equations=False, at_most=False,
          mask_mode='unrestricted', range_oracle=None):
    g = geometry(B, target, forms, retained, new_outputs=new_outputs,
                 native_equations=flatten_native_equations, at_most=at_most, mask_mode=mask_mode)
    return _solve_prepared(problem, g, environment, seconds=seconds, range_seconds=range_seconds,
        backend=backend, native_package=native_package, flatten_native_equations=flatten_native_equations,
        range_oracle=range_oracle)


def _solve_prepared(problem, g, environment=None, *, seconds=20, range_seconds=1.2,
                    backend='cnf', native_package=None, flatten_native_equations=False, range_oracle=None,
                    _model=None):
    from pysat.solvers import Solver
    if (not .2 <= seconds <= 120 or not .2 <= range_seconds <= 4 or backend not in ('cnf', 'native_xor')
            or (flatten_native_equations and backend != 'native_xor')):
        raise ValueError('bounded quadratic-geometry/range pilot required')
    started = time.monotonic()
    B = g['B']
    retained, new_outputs, at_most, mask_mode = (g[k] for k in ('retained', 'new_outputs', 'at_most', 'mask_mode'))
    report = dict(status='one_new_count_geometry_budget_NOT_infeasibility', point=None, attempts=[],
        reusable_range_core_blocks=0, independently_verified_range_core_blocks=0, heuristic_range_blocks=0,
        retained_old_counts=retained, retained_count_limit_is_at_most=at_most,
        physical_count_outputs=retained+new_outputs, physical_output_bound_NOT_exact=at_most, new_outputs=new_outputs,
        unknown_new_coefficient_parities=new_outputs*len(np.asarray(B).T), all_old_affine_phases_allowed=True,
        arbitrary_coefficient_cap_used=False,
        scope=f'{new_outputs}NEW0..3count highbits XORretainedoldhighbits+ANYoldphase;THISparent,notalllocaltruth-tablecells. '
              'Newmasksaredistinct:equalmaskswouldcancelmodoldphaseandwastetwostates.')
    if g['status'] != 'one_new_count_quadratic_signature_prepared':
        return dict(report, status=g['status'], seconds=time.monotonic()-started)
    c, n = (_model['cnf'] if _model is not None else g['cnf']), g['n']
    equations = _model['equations'] if _model is not None else g['native_xor_equations']
    mask_literals = (_model['masks'] if _model is not None else
                     [[out*n+i+1 for i in range(n)] for out in range(new_outputs)])
    selector_literals = (_model['selectors'] if _model is not None else
                         [new_outputs*n+i+1 for i in range(len(g['forms']))])
    if (len(mask_literals) != new_outputs or any(len(row) != n for row in mask_literals)
            or len(selector_literals) != len(g['forms'])
            or any(type(x) is not int or not 0 < abs(x) <= c.top
                   for row in [*mask_literals,selector_literals] for x in row)):
        raise ValueError('aligned bounded physical-mask and old-selector literals required')
    if _model is not None:
        report['conditioned_model'] = _model.get('description')
    report.update(quadratic_care_rank=g['quadratic_care_rank'], CNF_variables=c.top, CNF_clauses=len(c.clauses),
                  known_count_forms=[list(f) for f in g['forms']],
                  flattened_native_equations=flatten_native_equations, direct_native_equations=len(equations),
                  mask_mode=mask_mode, complement_taxonomy=g.get('complement_taxonomy'))
    cache = {}
    if backend == 'native_xor':
        from compiler.quadratic_native_xor import NativeXorSolver
        engine = NativeXorSolver(c, native_package, equations=equations)
    else:
        engine = Solver(name='g4' if sys.platform != 'win32' else 'm22', bootstrap_with=c.clauses)
    report['SAT_backend'] = backend
    with engine as solver:
        for iteration in range(128):
            remaining = seconds-(time.monotonic()-started)
            if remaining < .1:
                break
            t = time.monotonic()
            if backend == 'native_xor':
                answer = solver.solve_for(remaining)
            else:
                timer = Timer(remaining, solver.interrupt)
                timer.start()
                try:
                    answer = solver.solve_limited(expect_interrupt=True)
                finally:
                    timer.cancel()
                    solver.clear_interrupt()
            geometry_seconds = time.monotonic()-t
            if answer is None:
                break
            if answer is False:
                report['status'] = ('initial_geometry_native_UNSAT_NEEDS_independent_proof' if not report['attempts'] else
                                    'geometry_exhausted_after_bounded_range_blocks_NOT_global_exclusion')
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            value = lambda literal: assignment.get(abs(literal),0)^int(literal < 0)
            masks = [tuple(value(x) for x in row) for row in mask_literals]
            if ((mask_mode == 'odd' and any(sum(a) % 2 != 1 for a in masks)) or
                    (mask_mode == 'even_zero_sum' and (any(sum(a) % 2 for a in masks)
                     or any(sum(a[i] for a in masks) % 2 for i in range(n))))):
                raise ValueError('native model violated the declared exact mask-norm branch')
            selected = [i for i,x in enumerate(selector_literals) if value(x)]
            signature = 0
            for mask in masks:
                for (i, j), col in zip(g['pairs'], g['q']):
                    if mask[i] and mask[j]:
                        signature ^= col
            for i in selected:
                signature ^= g['old'][i]
            if ((len(selected) > retained if at_most else len(selected) != retained) or signature != g['wanted']):
                raise ValueError('quadratic geometry model lost exact care signature')
            remaining = seconds-(time.monotonic()-started)
            if remaining < .05:
                break
            fitted, results, failed = [], [], None
            for mask in masks:
                remaining = seconds-(time.monotonic()-started)
                if remaining < .05:
                    break
                if mask not in cache:
                    cache[mask] = (range_oracle.solve(mask, seconds=max(.1, min(range_seconds, remaining)), proof_seconds=.5)
                                   if range_oracle is not None else
                                   fit(problem, mask, environment, seconds=max(.05, min(range_seconds, remaining))))
                result = cache[mask]
                results.append(result)
                if result['form'] is None:
                    failed = mask
                    break
                fitted.append(result['form'])
            report['attempts'].append(dict(parity_mask=list(masks[0]), parity_masks=[list(m) for m in masks],
                selected_old_indices=selected, geometry_solve_seconds=geometry_seconds,
                range_result=results[0] if results else None, range_results=results))
            if len(fitted) == new_outputs:
                output = 0
                for f in fitted:
                    S = g['A'] @ np.asarray(f, dtype=np.int64)
                    if np.any((S < 0) | (S > 3)):
                        raise ValueError('new primitive lost full integer count range')
                    output ^= pack(S//2)
                for i in selected:
                    output ^= g['high'][i]
                remainder, phase = g['affine'].reduce(g['target'] ^ output)
                if remainder:
                    raise ValueError('new primitive lost full integer count/carry replay')
                report.update(status='FULL_CARE_one_NEW_count_XOR_lift' if new_outputs == 1 else
                    'FULL_CARE_TWO_NEW_global_count_XOR_lift' if new_outputs == 2 else
                    'FULL_CARE_THREE_NEW_global_count_XOR_lift' if new_outputs == 3 else
                    f'FULL_CARE_{new_outputs}_NEW_global_count_XOR_lift', point=dict(
                    new_count_form=fitted[0], new_count_forms=fitted,
                    count_forms=[*[list(g['forms'][i]) for i in selected], *fitted],
                    selected_old_indices=selected, phase=[phase >> i & 1 for i in range(n+1)],
                    physical_count_outputs=len(selected)+new_outputs, full_integer_range_and_carry_verified=True))
                break
            # Range is a property of the mask,not the particular old selector.
            # Unresolved blocks are HEURISTIC search exclusions,not proofs.
            if failed is None:
                break
            core = cache[failed].get('core')
            if core:
                if (len(set(map(abs, core))) != len(core)
                        or any(not 0 < abs(x) <= n or failed[abs(x)-1] != int(x > 0) for x in core)):
                    raise ValueError('range core lost binding to actual count coefficient parities')
                for out in range(new_outputs):
                    solver.add_clause([-mask_literals[out][abs(x)-1] if x > 0 else mask_literals[out][abs(x)-1] for x in core])
                report['reusable_range_core_blocks'] += 1
                if cache[failed]['status'] == 'independently_certified_symbolic_range_core':
                    report['independently_verified_range_core_blocks'] += 1
            else:
                for out in range(new_outputs):
                    solver.add_clause([-x if bit else x for x,bit in zip(mask_literals[out],failed)])
                report['heuristic_range_blocks'] += 1
        report['SAT_accumulated_stats'] = solver.accum_stats()
    report['seconds'] = time.monotonic()-started
    report['distinct_range_masks_tested'] = len(cache)
    report['individually_verified_count_forms'] = [dict(mask=sum(b << i for i, b in enumerate(mask)), form=r['form'])
        for mask, r in cache.items() if r['form'] is not None]
    return report
