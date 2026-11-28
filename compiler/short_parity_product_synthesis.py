"""Small circuit-geometry SAT:product of TWO three-readout parities.

The current exact gated scans exclude productive replacements when either
factor is a difference of two free readouts from their finite bank. The
next circuit costs three outputs:one count helper per parity,then AND.
The SAT variables below describe the CIRCUIT,not QUBO coefficients.
"""
import sys
import time
from threading import Timer
from itertools import combinations


def encode(quadratic, old, width, root_masks, *, fix_all=False):
    from pysat.card import CardEnc, EncType
    if (not 1 <= width <= 40 or len(quadratic) != width*(width-1)//2
            or not 4 <= len(old) <= 10 or not 3 <= len(root_masks) <= 320
            or any(type(v) is not int or not 0 <= v < 1 << width for v in root_masks)):
        raise ValueError('bounded short-parity product geometry required')
    m = len(root_masks); clauses = []; last = 2*m
    selected_roots = [list(range(1, m+1)), list(range(m+1, 2*m+1))]
    def fresh():
        nonlocal last
        last += 1; return last
    def xor_chain(values):
        if not values:
            return None
        current = values[0]
        for value in values[1:]:
            result = fresh()
            clauses.extend(([-current, -value, -result], [current, value, -result],
                            [current, -value, result], [-current, value, result]))
            current = result
        return current
    for group in selected_roots:
        card = CardEnc.equals(lits=group, bound=3, top_id=last, encoding=EncType.seqcounter)
        clauses.extend(card.clauses); last = max(last, card.nv)
    parity_axes = []
    for group in selected_roots:
        bits = []
        for j in range(width):
            linked = xor_chain([v for v, mask in zip(group, root_masks) if mask >> j & 1])
            if linked is None:
                linked = fresh(); clauses.append([-linked])
            bits.append(linked)
        parity_axes.append(bits)
    selectors = [fresh() for _ in old]
    if fix_all:
        clauses.extend([v] for v in selectors)
    else:
        card = CardEnc.atleast(lits=selectors, bound=4, top_id=last, encoding=EncType.seqcounter)
        clauses.extend(card.clauses); last = max(last, card.nv)
    products = []
    for i, j in combinations(range(width), 2):
        pair = []
        for x, y in ((parity_axes[0][i], parity_axes[1][j]),
                     (parity_axes[0][j], parity_axes[1][i])):
            result = fresh(); clauses.extend(([-result, x], [-result, y], [result, -x, -y])); pair.append(result)
        products.append(pair)
    dimension = max((v.bit_length() for v in (*quadratic, *old)), default=0)
    for bit in range(dimension):
        terms = [v for pair, label in zip(products, quadratic) if label >> bit & 1 for v in pair]
        terms += [v for v, label in zip(selectors, old) if label >> bit & 1]
        final = xor_chain(terms)
        if final is not None:
            clauses.append([-final])
    if last > 400000 or len(clauses) > 1500000:
        raise ValueError('short-parity circuit CNF RAM guard exceeded')
    return dict(clauses=clauses, variables=last, root_selectors=selected_roots, old_selectors=selectors)


def solve(problem, *, seconds=20):
    from pysat.solvers import Solver
    if not .1 <= seconds <= 45:
        raise ValueError('finite short circuit geometry budget required')
    started = time.monotonic(); backend = 'm22' if sys.platform == 'win32' else 'g4'
    report = dict(status='short_parity_product_timeout_NOT_infeasibility', witness=None,
        CNF_variables=problem['variables'], CNF_clauses=len(problem['clauses']),
        backend=backend, native_negative_IS_NOT_independently_certified=True)
    with Solver(name=backend, bootstrap_with=problem['clauses']) as solver:
        timer = Timer(seconds, solver.interrupt); timer.start()
        try:
            answer = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel(); solver.clear_interrupt()
        if answer is False:
            report['status'] = 'short_parity_product_native_UNSAT_NOT_independently_certified'
        elif answer is True:
            assignment = {v for v in solver.get_model() if v > 0}
            roots = [[i for i, variable in enumerate(group) if variable in assignment]
                     for group in problem['root_selectors']]
            selected = [i for i, variable in enumerate(problem['old_selectors']) if variable in assignment]
            if any(len(v) != 3 for v in roots) or len(selected) < 4:
                raise ValueError('SAT circuit lost literal cardinality constraints')
            report.update(status='short_parity_product_geometric_candidate_NEEDS_full_replay',
                          witness=dict(root_indices=roots, selected=selected))
    report['seconds'] = time.monotonic()-started
    return report
