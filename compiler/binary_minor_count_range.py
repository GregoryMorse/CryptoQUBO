"""Strong LP/SAT recognition of parity-labelled integer counts in0..3.

For unimodular affine minor inverse N, put C=A*N. Fix coefficient low
bits v=(0,parity), r=A*v mod2 and minor low values b=r_minor+2*z.
Then count S=C*b has high bit h+C*z, h=(C*r_minor-r)/2, which must be
Boolean on ALL cared rows. Thus only d Boolean minor high bits are needed,
not general integer coefficients plus parity-wrap variables.

Fixing the constant parity0 loses nothing: S->3-S flips that parity while
preserving every variable-coefficient parity and the count range.
"""
from threading import Timer
import sys
import time
import numpy as np
from compiler.integer_count_range import verify


def binary_problem(problem, parity):
    A, N, C = (problem[k] for k in ('A', 'numerator', 'C'))
    if problem['denominator'] != 1 or len(parity) != A.shape[1]-1 or any(v not in (0, 1) for v in parity):
        raise ValueError('aligned unimodular parity-labelled count chart required')
    low = (A@np.asarray((0, *parity), dtype=np.int64)) % 2
    minor_low = low[problem['minor_rows']]
    twice_h = C@minor_low-low
    if np.any(twice_h % 2):
        raise ValueError('unimodular count parity transport is not integral')
    return dict(C=C, h=twice_h//2, minor_low=minor_low, low=low)


def from_bits(problem, parity, bits):
    data = binary_problem(problem, parity)
    bits = np.asarray(bits)
    if bits.shape != data['minor_low'].shape or np.any((bits != 0) & (bits != 1)):
        raise ValueError('aligned Boolean minor high bits required')
    form = tuple(map(int, problem['numerator']@(data['minor_low']+2*bits.astype(np.int64))))
    return form if verify(problem, parity, form) else None


def solve(problem, parity, *, seconds=4):
    from scipy.optimize import linprog
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import RangeBDD, explicit_empty_step, replay_rup
    if not .2 <= seconds <= 20:
        raise ValueError('finite binary-minor count solve required')
    started = time.monotonic()
    data = binary_problem(problem, parity)
    C, h = data['C'], data['h']
    d = C.shape[1]
    report = dict(status='binary_minor_range_unresolved_NOT_infeasibility', form=None,
                  binary_unknowns=d, arbitrary_coefficient_cap_used=False,
                  constant_parity_zero_WLOG_by_count_reflection=True)
    lp = linprog(np.zeros(d), A_ub=np.vstack((C, -C)), b_ub=np.concatenate((1-h, h)),
                 bounds=(0, 1), method='highs', options={'threads': 1, 'time_limit': min(.5, seconds/4)})
    report['LP_status'] = int(lp.status)
    if lp.success:
        form = from_bits(problem, parity, np.rint(lp.x).astype(np.int64))
        if form is not None:
            report.update(status='exact_integer_count_from_binary_minor_LP', form=list(form),
                          seconds=time.monotonic()-started)
            return report
    # LP failure is not an exact negative. The bounded PB->BDD model can
    # independently close infeasibility, or remain undecided on a timeout.
    bdd = RangeBDD(d, maximum_nodes=120000)
    if len(C) > 8192 or d > 49 or np.max(np.abs(C), initial=0) > 100000:
        raise ValueError('bounded binary-minor range matrix required')
    try:
        for row, shift in zip(C, h):
            if time.monotonic()-started >= seconds:
                report.update(status='binary_minor_encoding_time_budget_NOT_infeasibility', seconds=time.monotonic()-started)
                return report
            terms = tuple((j+1, int(w)) for j, w in enumerate(row) if w)
            bdd.add([bdd.encode(terms, -int(shift), 1-int(shift))])
    except ValueError as error:
        if 'node RAM guard' not in str(error):
            raise
        report.update(status='binary_minor_BDD_node_budget_NOT_infeasibility', seconds=time.monotonic()-started)
        return report
    report.update(BDD_nodes=len(bdd.nodes), CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    left = seconds-(time.monotonic()-started)
    if left <= .01:
        report.update(seconds=time.monotonic()-started)
        return report
    # The local Windows Glucose proof-logging build crashes at shutdown on
    # nontrivial instances. Keep that experimental backend off Windows;
    # Linux research jobs use the previously validated Glucose/RUP path.
    proof_backend = sys.platform != 'win32'
    backend = 'g4' if proof_backend else 'm22'
    report['SAT_backend'] = backend
    with Solver(name=backend, bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        timer = Timer(left, solver.interrupt)
        timer.start()
        try:
            answer = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
        if answer:
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            form = from_bits(problem, parity, np.asarray([assignment[j+1] for j in range(d)], dtype=np.int64))
            if form is None:
                raise ValueError('SAT binary-minor count failed complete integer replay')
            report.update(status='exact_integer_count_from_binary_minor_SAT', form=list(form))
        elif answer is False:
            lines = explicit_empty_step(solver.get_proof() if proof_backend else [])
            try:
                proof = replay_rup(bdd.clauses, lines, bdd.next_id-1)
            except ValueError as error:
                # Some native builds provide no useful DRUP stream. A
                # SMALL complete input-resolution tree is independently
                # RUP-checkable; never manufacture an empty proof claim.
                if d > 10:
                    report.update(status='solver_reported_parity_exclusion_NOT_independently_certified',
                                  proof_recovery_error=str(error), seconds=time.monotonic()-started)
                    return report
                lines = []
                for width in reversed(range(d+1)):
                    for word in range(1 << width):
                        clause = [-i-1 if word >> i & 1 else i+1 for i in range(width)]
                        lines.append(' '.join(map(str, clause+[0])))
                proof = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                proof['recovery'] = 'complete_minor_input_resolution_tree_d<=10'
            report.update(status='exact_THIS_parity_count_range_excluded', independent_RUP=proof,
                          proof_lines=lines)
    report['seconds'] = time.monotonic()-started
    return report
