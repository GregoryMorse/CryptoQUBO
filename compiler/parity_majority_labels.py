"""Choose an integer count label AND its affine Boolean readouts jointly.

Each readout is determined by Boolean values on a unimodular affine minor.
Their XOR on that minor fixes the coefficient parities of their SUM. Lazy
full-care range rows make every readout Boolean. Hence the sum is in0..k
without fixing an integer label first. For k=3 its upper bit is a majority.
This is a fixed-chart synthesis tool, not a general circuit lower bound.
"""
from threading import Timer
from itertools import product
import sys
import time
import numpy as np


def validate(problem, parity, readouts):
    A, C, N = (problem[k] for k in ('A', 'C', 'numerator'))
    if (problem['denominator'] != 1 or readouts not in (1, 2, 3)
            or len(C) > 8192 or not 1 <= C.shape[1] <= 49
            or np.max(np.abs(C), initial=0) > 100000
            or len(parity) != A.shape[1] or any(type(v) is not int or v not in (0, 1) for v in parity)
            or not np.array_equal(A@N, C)
            or not np.array_equal(C[problem['minor_rows']], np.eye(C.shape[1], dtype=np.int64))):
        raise ValueError('bounded exact unimodular chart and complete coefficient parity required')


def base_cnf(problem, parity, readouts):
    from scripts.certify_affine_root_enumeration import RangeBDD
    validate(problem, parity, readouts)
    d = problem['C'].shape[1]
    bdd = RangeBDD(readouts*d, maximum_nodes=120000)
    target = problem['A'][problem['minor_rows']]@np.asarray(parity, dtype=np.int64) % 2
    for j, bit in enumerate(target):
        # At most eight assignments; forbid precisely the wrong XORs.
        for values in product((0, 1), repeat=readouts):
            if sum(values) % 2 != int(bit):
                bdd.add([-(k*d+j+1) if v else k*d+j+1 for k, v in enumerate(values)])
    return bdd


def add_range_row(bdd, problem, index, readouts):
    d = problem['C'].shape[1]
    for k in range(readouts):
        terms = tuple((k*d+j+1, int(v)) for j, v in enumerate(problem['C'][index]) if v)
        bdd.add([bdd.encode(terms, 0, 1)])


def subset_cnf(problem, parity, rows, *, readouts=3):
    rows = tuple(rows)
    if len(set(rows)) != len(rows) or any(type(i) is not int or not 0 <= i < len(problem['C']) for i in rows):
        raise ValueError('distinct bounded exact care row indices required')
    bdd = base_cnf(problem, parity, readouts)
    for index in rows:
        add_range_row(bdd, problem, index, readouts)
    return bdd.clauses, bdd.next_id-1


def synthesize(problem, parity, *, seconds=6, readouts=3):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    if not .2 <= seconds <= 20:
        raise ValueError('finite label-free synthesis budget required')
    started = time.monotonic()
    bdd = base_cnf(problem, parity, readouts)
    A, C, N = (problem[k] for k in ('A', 'C', 'numerator'))
    d = C.shape[1]
    unknowns = readouts*d
    report = dict(status='joint_Boolean_label_budget_NOT_infeasibility', forms=None, count_form=None,
        specified_coefficient_parity=list(parity), readouts=readouts, solver_unknowns=unknowns,
        new_physical_variables=0, complete_care_rows=len(C), encoded_row_indices_in_order=[],
        integer_label_fixed_before_search=False,
        scope='This coefficient-parity class on this fixed complete chart, using this many integer-affine Boolean readouts only;not all nonlinear cells,other charts or general QUBOs.')
    proof_backend = sys.platform != 'win32'
    with Solver(name='g4' if proof_backend else 'm22', bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        cursor = len(bdd.clauses)
        used = set()
        for iteration in range(128):
            report['iterations'] = iteration+1
            left = seconds-(time.monotonic()-started)
            if left < .01:
                break
            timer = Timer(left, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                lines = explicit_empty_step(solver.get_proof() if proof_backend else [])
                try:
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                except ValueError as error:
                    if unknowns > 10:
                        report.update(status='solver_UNSAT_NOT_independently_certified', proof_replay_error=str(error))
                        break
                    lines = []
                    for width in reversed(range(unknowns+1)):
                        for word in range(1 << width):
                            clause = [-j-1 if word >> j & 1 else j+1 for j in range(width)]
                            lines.append(' '.join(map(str, clause+[0])))
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                report.update(status='exact_THIS_parity_affine_Boolean_readouts_excluded',
                    proof_lines=lines, independent_RUP=checked)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            blocks = [np.asarray([assignment.get(k*d+j+1, 0) for j in range(d)], dtype=np.int64)
                      for k in range(readouts)]
            values = np.column_stack([C@b for b in blocks])
            bad = np.flatnonzero(np.any((values < 0) | (values > 1), axis=1))
            if not len(bad):
                forms = [N@b for b in blocks]
                count = sum(forms)
                if (not np.array_equal(count % 2, np.asarray(parity))
                        or any(np.any((A@f != 0) & (A@f != 1)) for f in forms)):
                    raise ValueError('joint readout/label solution failed independent full-care integer replay')
                report.update(status='exact_full_care_joint_Boolean_label',
                    forms=[list(map(int, f)) for f in forms], count_form=list(map(int, count)))
                break
            if any(int(i) in used for i in bad):
                raise ValueError('joint synthesis violates an encoded Boolean row')
            severity = np.max(np.maximum(-values[bad], values[bad]-1), axis=1)
            strongest = bad[np.argsort(-severity, kind='stable')[:8]]
            spread = bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)]
            try:
                for index in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                    if time.monotonic()-started >= seconds:
                        break
                    add_range_row(bdd, problem, index, readouts)
                    report['encoded_row_indices_in_order'].append(index)
                    used.add(index)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'joint_Boolean_label_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
        CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report
