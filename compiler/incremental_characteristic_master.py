"""Symbolic even direction with persistent assumption-guided learning.

The formula contains ALL odd s and even u/v from the outset. Fixed-u
queries are temporary assumptions,not permanent guessed restrictions.
Final unrestricted queries reuse the same solver and learned clauses.
No timeout is blocked,and native negatives are not proof certificates.
"""
import time
import numpy as np
from pysat.card import CardEnc, EncType
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.two_count_clique_linearization import clique
from compiler.integer_count_range import fit
from compiler.current_care_technology import pack


def build(g):
    n, m = g['n'], len(g['forms'])
    c = WeightedRangeCNF(3*n+m, maximum_variables=60000)
    s = list(range(1, n+1)); u = list(range(n+1, 2*n+1)); v = list(range(2*n+1, 3*n+1))
    selectors = list(range(3*n+1, 3*n+m+1))
    cardinality = CardEnc.atmost if g['at_most'] else CardEnc.equals
    bound = min(g['retained'], m) if g['at_most'] else g['retained']
    card = cardinality(lits=selectors, bound=bound, top_id=c.top, encoding=EncType.seqcounter)
    c.top = max(c.top, card.nv)
    for clause in card.clauses:
        c.add(clause)
    terms = []
    for i, j in g['pairs']:
        terms.append([c.conjunction(s[i], s[j]), c.conjunction(u[i], v[j]), c.conjunction(u[j], v[i])])
    a = [c.xor(x, y) for x, y in zip(s, v)]
    b = [c.xor(x, y) for x, y in zip(s, u)]
    third = [c.xor(x, y) for x, y in zip(a, u)]
    masks = [a, b, third]
    for left, right in zip(masks, masks[1:]):
        equal = c.truth
        for i in reversed(range(n)):
            c.add([-equal, -left[i], right[i]])
            equal = c.conjunction(equal, -c.xor(left[i], right[i]))
        c.add([-equal])
    equations = []
    for bit in range(g['quadratic_care_rank']):
        lits = [x for block, q in zip(terms, g['q']) if q >> bit & 1 for x in block]
        lits += [x for x, q in zip(selectors, g['old']) if q >> bit & 1]
        equations.append((lits, bool(g['wanted'] >> bit & 1)))
    equations.extend(((s, True), (u, False), (v, False)))
    return dict(cnf=c, equations=equations, s=s, u=u, v=v, masks=masks, selectors=selectors)


def decode(g, model, values):
    value = lambda x: values.get(abs(x), 0) ^ int(x < 0)
    word = lambda lits: sum(value(x) << i for i, x in enumerate(lits))
    s, u, v = word(model['s']), word(model['u']), word(model['v'])
    masks = [word(parts) for parts in model['masks']]
    selected = [i for i, x in enumerate(model['selectors']) if value(x)]
    if (s.bit_count() % 2 != 1 or u.bit_count() % 2 or v.bit_count() % 2
            or masks != [s ^ v, s ^ u, s ^ u ^ v] or not masks[0] < masks[1] < masks[2]
            or any(a.bit_count() % 2 != 1 for a in masks)
            or (len(selected) > g['retained'] if g['at_most'] else len(selected) != g['retained'])):
        raise ValueError('incremental characteristic model violated exact coordinate/cardinality semantics')
    total = 0
    for a in masks:
        total ^= clique(g['pair_rows'], a)
    for i in selected:
        total ^= g['old'][i]
    if total != g['wanted']:
        raise ValueError('incremental characteristic master lost original full-care quadratic identity')
    return s, u, v, masks, selected


def search(g, problem, package, environment=None, *, seconds=90, directions=(),
           forced_direction=None, range_seconds=.8, range_oracle=None):
    if not .5 <= seconds <= 150 or not .2 <= range_seconds <= 4:
        raise ValueError('bounded persistent characteristic master required')
    n = g['n']
    if forced_direction is not None and (type(forced_direction) is not int or not 0 < forced_direction < 1 << n
                                         or forced_direction.bit_count() % 2):
        raise ValueError('conditional control requires a literal nonzero even direction')
    model = build(g)
    report = dict(status='incremental_characteristic_budget_NOT_exclusion', point=None,
        CNF_variables=model['cnf'].top, CNF_clauses=len(model['cnf'].clauses), native_equations=len(model['equations']),
        query_records=[], heuristic_range_mask_blocks=0, conditional_control_direction=forced_direction,
        reusable_range_core_blocks=0, independently_verified_range_core_blocks=0,
        all_directions_symbolic_in_master=True, persistent_solver_across_queries=True,
        scope='ANYoddcharacteristicandEVENdirection/wing. CubesareTEMPORARYassumptions. '
              'No timeout cut. Range-unresolved masks may be heuristically skipped,NOT exactnegative proofs.')
    cache = {}
    started = time.monotonic(); deadline = started+seconds
    pool = list(directions)
    cursor = 0
    initial = True
    with NativeXorSolver(model['cnf'], package, equations=model['equations']) as solver:
        while time.monotonic() < deadline-.1 and len(report['query_records']) < 4096:
            elapsed = time.monotonic()-started
            if forced_direction is not None:
                direction, origin = forced_direction, 'explicit_conditional_control'
                budget = deadline-time.monotonic()
            elif initial:
                direction, origin = None, 'initial_unrestricted'
                budget = min(8, seconds/4)
                initial = False
            elif cursor < len(pool) and elapsed < seconds*.72:
                direction, origin = pool[cursor]
                cursor += 1
                budget = min(.3, seconds*.72-elapsed)
            else:
                direction, origin = None, 'final_unrestricted_with_learned_clauses'
                budget = deadline-time.monotonic()
            assumptions = [] if direction is None else [x if direction >> i & 1 else -x for i, x in enumerate(model['u'])]
            if direction is not None and (not 0 < direction < 1 << n or direction.bit_count() % 2):
                raise ValueError('finite cube grammar contains an invalid even direction')
            t = time.monotonic()
            answer = solver.solve_for(max(.01, min(budget, deadline-time.monotonic())), assumptions)
            record = dict(direction=direction, origin=origin, geometry_seconds=time.monotonic()-t,
                answer='SAT' if answer is True else 'native_UNSAT' if answer is False else 'timeout',
                range_blocks_already_present=report['heuristic_range_mask_blocks'])
            report['query_records'].append(record)
            if answer is None:
                if forced_direction is not None or origin.startswith('final_'):
                    break
                continue
            if answer is False:
                if direction is None:
                    report['status'] = ('global_characteristic_native_UNSAT_NEEDS_independent_proof'
                        if not report['heuristic_range_mask_blocks'] else
                        'master_exhausted_after_heuristic_range_blocks_NOT_global_exclusion')
                    break
                if forced_direction is not None:
                    report['status'] = 'conditional_characteristic_native_UNSAT_NEEDS_proof'
                    break
                continue
            values = {abs(v): int(v > 0) for v in solver.get_model()}
            s, actual_u, v, masks, selected = decode(g, model, values)
            if direction is not None and actual_u != direction:
                raise ValueError('native solver ignored its temporary direction assumptions')
            record.update(characteristic=s, actual_direction=actual_u, linear_wing=v, masks=masks,
                          selected_old_indices=selected, fits=[])
            fitted, failed = [], None
            for a in masks:
                remaining = deadline-time.monotonic()
                if remaining < .1:
                    break
                if a not in cache:
                    parity = tuple(a >> i & 1 for i in range(n))
                    cache[a] = (range_oracle.solve(parity, seconds=min(range_seconds, remaining), proof_seconds=.5)
                                if range_oracle is not None else
                                fit(problem, parity, environment, seconds=min(range_seconds, remaining)))
                result = cache[a]
                record['fits'].append(result)
                if result['form'] is None:
                    failed = a
                    break
                if any((b & 1) != (a >> i & 1) for i, b in enumerate(result['form'][1:])):
                    raise ValueError('range-cache parity metadata changed')
                fitted.append(result['form'])
            if len(fitted) == 3:
                forms = [*[list(g['forms'][i]) for i in selected], *fitted]
                out = 0
                for f in forms:
                    S = g['A'] @ np.asarray(f, dtype=np.int64)
                    if np.any((S < 0) | (S > 3)):
                        raise ValueError('incremental count failed original integer height replay')
                    out ^= pack(S//2)
                rem, phase = g['affine'].reduce(g['target'] ^ out)
                if rem:
                    raise ValueError('incremental count failed complete original carry replay')
                report.update(status='FULL_CARE_incremental_characteristic_lift', point=dict(
                    count_forms=forms, phase=[phase >> i & 1 for i in range(n+1)], masks=masks,
                    characteristic=s, direction=actual_u, wing=v, physical_count_outputs=len(forms),
                    full_range_and_carry_verified=True))
                break
            if failed is None:
                break
            core = cache[failed].get('core')
            if core:
                if (len(set(map(abs, core))) != len(core)
                        or any(not 0 < abs(x) <= n or ((failed >> (abs(x)-1)) & 1) != int(x > 0) for x in core)):
                    raise ValueError('range core is not a consistent subset of the actual parity assumptions')
                for parts in model['masks']:
                    solver.add_clause([-parts[abs(x)-1] if x > 0 else parts[abs(x)-1] for x in core])
                report['reusable_range_core_blocks'] += 1
                if cache[failed]['status'] == 'independently_certified_symbolic_range_core':
                    report['independently_verified_range_core_blocks'] += 1
            else:
                for parts in model['masks']:
                    solver.add_clause([-x if failed >> i & 1 else x for i, x in enumerate(parts)])
                report['heuristic_range_mask_blocks'] += 1
        report['native_stats'] = solver.accum_stats()
    report.update(seconds=time.monotonic()-started, cube_directions_queried=cursor, range_masks_tested=len(cache),
                  individually_verified_count_forms=[dict(mask=a, form=r['form']) for a, r in cache.items() if r['form'] is not None])
    return report
