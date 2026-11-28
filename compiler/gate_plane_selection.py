"""Finite small gate-plane selection; solver bits are NOT physical outputs."""
import sys
import time
from threading import Timer
from compiler.count_bank_cover import minimum_up_to_six


def select(columns, target, maximum, *, seconds=.35):
    columns = tuple(columns)
    if (not 1 <= len(columns) <= 512 or not 1 <= maximum <= 6 or not .05 <= seconds <= 3
            or type(target) is not int or not 0 <= target < 1 << 128
            or any(type(v) is not int or not 0 < v < 1 << 128 for v in columns)):
        raise ValueError('bounded positive gate-plane family required')
    if len(columns) <= 64:
        proof = minimum_up_to_six(columns, target)
        indices = proof['selected']
        return dict(status='exact_finite_gate_bank_cover_decided',
                    selected=indices if indices is not None and len(indices) <= maximum else None,
                    exact_cardinality_search=True)
    from pysat.card import CardEnc, EncType
    from pysat.solvers import Solver
    started = time.monotonic(); m = len(columns); last = m; clauses = []
    cardinality = CardEnc.atmost(lits=list(range(1, m+1)), bound=maximum, top_id=last, encoding=EncType.seqcounter)
    clauses.extend(cardinality.clauses); last = max(last, cardinality.nv)
    for bit in range(max(target.bit_length(), max(v.bit_length() for v in columns))):
        terms = [i+1 for i, v in enumerate(columns) if v >> bit & 1]
        if not terms:
            if target >> bit & 1:
                clauses.append([])
            continue
        current = terms[0]
        for v in terms[1:]:
            last += 1; result = last
            clauses.extend(([-current, -v, -result], [current, v, -result],
                            [current, -v, result], [-current, v, result]))
            current = result
        clauses.append([current if target >> bit & 1 else -current])
    if last > 100000 or len(clauses) > 400000:
        raise ValueError('finite gate-selector encoding RAM guard exceeded')
    report = dict(status='gate_selection_budget_NOT_infeasibility', selected=None,
                  CNF_variables=last, CNF_clauses=len(clauses), exact_cardinality_search=False)
    left = seconds-(time.monotonic()-started)
    if left <= .001:
        return report
    with Solver(name='m22' if sys.platform == 'win32' else 'g4', bootstrap_with=clauses) as solver:
        timer = Timer(left, solver.interrupt); timer.start()
        try:
            answer = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel(); solver.clear_interrupt()
        if answer is False:
            report['status'] = 'gate_selection_native_UNSAT_NOT_independently_certified'
        elif answer is True:
            positives = {v for v in solver.get_model() if v > 0}
            selected = [i for i in range(m) if i+1 in positives]; actual = 0
            for i in selected:
                actual ^= columns[i]
            if len(selected) > maximum or actual != target:
                raise ValueError('gate selection failed independent exact XOR/cardinality replay')
            report.update(status='exact_replayed_gate_selection_positive', selected=selected)
    report['seconds'] = time.monotonic()-started
    return report
