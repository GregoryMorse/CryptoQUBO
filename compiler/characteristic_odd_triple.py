"""Three odd count masks via one quadratic characteristic plus a linear wing.

s=a^b^c,u=a^c,v=b^c gives Qa^Qb^Qc=Qs+cross(u,v).
Fix ONLY the even nonzero direction u. Then s is the only nonlinear mask;
v enters every signature equation linearly. The three actual masks are
a=s^v,b=s^u,c=s^u^v. Neither s,u,norv is a physical output or a free wire.
Integer range fits and all three count outputs remain mandatory.
"""
import copy
import time
import numpy as np
from compiler.one_new_count_geometry import geometry
from compiler.two_count_clique_linearization import pair_rows, cross_columns, clique
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.integer_count_range import fit
from compiler.current_care_technology import pack


def prepare(B, target, forms, *, retained=3, at_most=True, collapse_old=True):
    g = geometry(B, target, forms, retained, new_outputs=1, native_equations=True,
                 at_most=at_most, mask_mode='odd')
    if g['status'] != 'one_new_count_quadratic_signature_prepared':
        raise ValueError('target in actual physical quadratic span required')
    if collapse_old:
        if not at_most:
            raise ValueError('old-syndrome merging requires an AT-MOST bound,not exact cardinality')
        classes = {}
        for i, code in enumerate(g['old']):
            if code:
                classes.setdefault(code, []).append(i)
        if not classes:
            raise ValueError('this conditioned planner requires a nonzero old count syndrome')
        score = lambda i: (max(map(abs, g['forms'][i])), sum(map(abs, g['forms'][i])), g['forms'][i])
        representatives = [min(indices, key=score) for indices in classes.values()]
        records = []
        for indices in classes.values():
            representative = min(indices, key=score)
            variants = []
            for i in indices:
                rem, phase = g['affine'].reduce(g['high'][i] ^ g['high'][representative])
                if rem:
                    raise ValueError('old count class merging lost its FULL-care affine phase')
                variants.append(dict(form=list(g['forms'][i]),
                    phase=[phase >> j & 1 for j in range(g['n']+1)]))
            records.append(dict(representative_form=list(g['forms'][representative]), variants=variants))
        original = [list(f) for f in g['forms']]
        reduced = geometry(B, target, [list(g['forms'][i]) for i in representatives], retained,
            new_outputs=1, native_equations=True, at_most=True, mask_mode='odd')
        if set(reduced['old']) != set(classes):
            raise ValueError('old syndrome representative set changed under rebuilding')
        reduced['old_class_quotient'] = dict(original_forms=len(original),
            nonzero_classes=len(classes), zero_class_removed=sum(code == 0 for code in g['old']),
            complete_care_class_phases_verified=True, at_most_feasibility_preserved=True,
            coefficient_variants_retained_for_polish=records, original_form_bank=original,
            scope='Onlyfeasibility/countcardinality. CoefficientcostsNOTequivalent;restorevariantsforpolish.')
        g = reduced
    g['pair_rows'] = pair_rows(g['q'], g['n'])
    return g


def condition(g, u):
    n = g['n']
    if type(u) is not int or not 0 < u < 1 << n or u.bit_count() % 2:
        raise ValueError('literal nonzero EVEN conditional direction required')
    c = copy.deepcopy(g['cnf'])
    v = [c.allocate() for _ in range(n)]
    s = list(range(1, n+1))
    a = [c.xor(x, y) for x, y in zip(s, v)]
    b = [-x if u >> i & 1 else x for i, x in enumerate(s)]
    third = [-x if u >> i & 1 else x for i, x in enumerate(a)]
    c.add(v)  # v!=0,otherwise b=c.
    c.add([-x if u >> i & 1 else x for i, x in enumerate(v)])  # v!=u,otherwise a=b.
    # Only a< c is a valid gauge at fixedu. Requiring a<b<c would lose
    # cases where the conditioned pair is not the extreme pair.
    c.add([-a[u.bit_length()-1]])
    D = cross_columns(g['pair_rows'], u)
    equations = []
    for bit, (lits, rhs) in enumerate(g['native_xor_equations'][:g['quadratic_care_rank']]):
        equations.append(([*lits, *[v[i] for i, col in enumerate(D) if col >> bit & 1]], rhs))
    equations.extend(g['native_xor_equations'][g['quadratic_care_rank']:])  # sodd.
    equations.append((v, False))  # veven.
    return dict(cnf=c, equations=equations, direction=u, s_literals=s, v_literals=v,
                mask_literals=[a, b, third], selectors=list(range(n+1, n+len(g['forms'])+1)))


def solve(g, problem, u, package, environment=None, *, seconds=4, range_seconds=.8, range_cache=None):
    if not .1 <= seconds <= 30 or not .2 <= range_seconds <= 4:
        raise ValueError('bounded one-characteristic conditional synthesis required')
    started = time.monotonic()
    model = condition(g, u)
    n = g['n']
    cache = {} if range_cache is None else range_cache
    report = dict(status='characteristic_triple_budget_NOT_exclusion', point=None, direction=u,
        retained_old_count_limit=g['retained'], at_most=g['at_most'], queries=[],
        CNF_variables=model['cnf'].top, CNF_clauses=len(model['cnf'].clauses),
        native_equations=len(model['equations']), nonlinear_mask_unknowns=n, linear_mask_unknowns=n,
        all_three_actual_count_states_charged=True,
        scope='ALLoddcharacteristicssandEVENvforTHISfixedu,withfullretainedselectorfreedom. '
              's/u/varesearchcoordinatesNOTfreephysicalwires. RangeblockedmasksNOTexactexclusions.')
    with NativeXorSolver(model['cnf'], package, equations=model['equations']) as solver:
        for iteration in range(32):
            remaining = seconds-(time.monotonic()-started)
            if remaining < .05:
                break
            t = time.monotonic()
            answer = solver.solve_for(remaining)
            row = dict(geometry_seconds=time.monotonic()-t,
                       answer='SAT' if answer is True else 'native_UNSAT' if answer is False else 'timeout')
            report['queries'].append(row)
            if answer is None:
                break
            if answer is False:
                report['status'] = ('initial_characteristic_geometry_native_UNSAT_NEEDS_proof' if iteration == 0 else
                                    'conditional_masks_exhausted_after_range_blocks_NOT_global_exclusion')
                break
            values = {abs(v): int(v > 0) for v in solver.get_model()}
            literal = lambda x: values.get(abs(x), 0) ^ int(x < 0)
            masks = [sum(literal(x) << i for i, x in enumerate(parts)) for parts in model['mask_literals']]
            s = sum(literal(x) << i for i, x in enumerate(model['s_literals']))
            v = sum(literal(x) << i for i, x in enumerate(model['v_literals']))
            selected = [i for i, x in enumerate(model['selectors']) if literal(x)]
            if (len(set(masks)) != 3 or any(a.bit_count() % 2 != 1 for a in masks)
                    or masks != [s ^ v, s ^ u, s ^ u ^ v] or v.bit_count() % 2
                    or masks[0] >= masks[2]
                    or (len(selected) > g['retained'] if g['at_most'] else len(selected) != g['retained'])):
                raise ValueError('conditional characteristic decoder violated exact mask/cardinality semantics')
            signature = 0
            for a in masks:
                signature ^= clique(g['pair_rows'], a)
            for i in selected:
                signature ^= g['old'][i]
            if signature != g['wanted']:
                raise ValueError('characteristic linearization lost full original quadratic signature')
            fitted, failed = [], None
            row.update(characteristic=s, linear_wing=v, actual_masks=masks, selected_old_indices=selected, fits=[])
            for a in masks:
                remaining = seconds-(time.monotonic()-started)
                if remaining < .1:
                    break
                if a not in cache:
                    parity = tuple(a >> i & 1 for i in range(n))
                    cache[a] = fit(problem, parity, environment, seconds=min(range_seconds, remaining))
                result = cache[a]
                row['fits'].append(result)
                if result['form'] is None:
                    failed = a
                    break
                if any((coefficient & 1) != (a >> i & 1) for i, coefficient in enumerate(result['form'][1:])):
                    raise ValueError('cached count form does not have the claimed parity mask')
                fitted.append(result['form'])
            if len(fitted) == 3:
                forms = [*[list(g['forms'][i]) for i in selected], *fitted]
                out = 0
                for f in forms:
                    S = g['A'] @ np.asarray(f, dtype=np.int64)
                    if np.any((S < 0) | (S > 3)):
                        raise ValueError('characteristic candidate lost full integer0..3range')
                    out ^= pack(S//2)
                rem, phase = g['affine'].reduce(g['target'] ^ out)
                if rem:
                    raise ValueError('characteristic candidate lost complete original carry identity')
                report.update(status='FULL_CARE_characteristic_THREE_count_lift', point=dict(
                    count_forms=forms, phase=[phase >> i & 1 for i in range(n+1)], actual_masks=masks,
                    characteristic=s, conditioned_even_direction=u, linear_wing=v,
                    physical_count_outputs=len(forms), full_range_and_carry_verified=True))
                break
            if failed is None:
                break
            # The same count-labelability condition applies to every output.
            # Unresolved masks are bounded-search blocks,not mathematical negatives.
            for parts in model['mask_literals']:
                solver.add_clause([-x if failed >> i & 1 else x for i, x in enumerate(parts)])
        report['native_stats'] = solver.accum_stats()
    report.update(seconds=time.monotonic()-started, cached_range_masks=len(cache))
    return report
