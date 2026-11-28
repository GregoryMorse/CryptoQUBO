"""Decompose a shifted source count into few INTEGER-AFFINE Boolean readouts.

On a unimodular complete chart,k-1 Boolean minor-value words determine
the first readouts;the last is the shifted count minus their sum.
Lazy exact range rows avoid enumerating the affine-Boolean wire library.
Solver variables are not physical QUBO auxiliaries.
"""
from threading import Timer
import sys
import time
import numpy as np


def encode_row(bdd, C, S, index, d, readouts):
    parts = [tuple((block*d+j+1, int(w)) for j, w in enumerate(C[index]) if w)
             for block in range(readouts-1)]
    for terms in parts:
        bdd.add([bdd.encode(terms, 0, 1)])
    terms = tuple(term for part in parts for term in part)
    bdd.add([bdd.encode(terms, int(S[index])-1, int(S[index]))])


def decompose(problem, form, *, seconds=8, readouts=3, shift=0):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import RangeBDD, explicit_empty_step, replay_rup
    if (not .2 <= seconds <= 20 or problem['denominator'] != 1 or readouts not in (3, 4, 5)
            or type(shift) is not int or not 0 <= shift <= 1):
        raise ValueError('finite unimodular Boolean-count decomposition required')
    A, N, C = (problem[k] for k in ('A', 'numerator', 'C'))
    if (len(C) > 8192 or C.shape[1] > 49 or np.max(np.abs(C), initial=0) > 100000
            or len(form) != A.shape[1] or any(type(v) is not int for v in form)
            or sum(map(abs, form)) >= 2**20):
        raise ValueError('bounded exact source count form required')
    S = A@np.asarray(form, dtype=np.int64)
    if np.any((S < 0) | (S > 3)):
        raise ValueError('source count outside0..3 on complete supplied care')
    S = S+shift
    target_form = np.asarray(form, dtype=np.int64).copy()
    target_form[0] += shift
    if np.any((S < 0) | (S > readouts)):
        raise ValueError('shifted source count exceeds the specified Boolean fan-in')
    started = time.monotonic()
    d = C.shape[1]
    unknowns = (readouts-1)*d
    bdd = RangeBDD(unknowns, maximum_nodes=120000)
    report = dict(status='Boolean_count_decomposition_budget_NOT_infeasibility',
        forms=None, readouts=readouts, shift=shift, solver_unknowns=unknowns, complete_care_rows=len(C),
        new_physical_variables=0, encoded_row_indices_in_order=[],
        scope='The specified number of integer-affine Boolean readouts whose SUM equals THIS count PLUS the reported shift on THIS chart;not all representations of the count output,nonlinear readouts or arbitrary circuits.')
    def add_row(index):
        encode_row(bdd, C, S, index, d, readouts)
        report['encoded_row_indices_in_order'].append(index)
    rows_used = set()
    for index in problem['minor_rows']:
        add_row(index)
        rows_used.add(index)
    proof_backend = sys.platform != 'win32'
    with Solver(name='g4' if proof_backend else 'm22', bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        cursor = len(bdd.clauses)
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
                            clause = [-i-1 if word >> i & 1 else i+1 for i in range(width)]
                            lines.append(' '.join(map(str, clause+[0])))
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                report.update(status='exact_THIS_'+{3:'three', 4:'four', 5:'five'}[readouts]+'_affine_Boolean_decomposition_excluded',
                              independent_RUP=checked, proof_lines=lines)
                break
            model = {abs(v): int(v > 0) for v in solver.get_model()}
            bits = np.asarray([model.get(j+1, 0) for j in range(unknowns)], dtype=np.int64)
            blocks = [bits[j*d:(j+1)*d] for j in range(readouts-1)]
            first = [C@block for block in blocks]
            values = np.column_stack((*first, S-sum(first)))
            bad = np.flatnonzero(np.any((values < 0) | (values > 1), axis=1))
            if not len(bad):
                forms = [N@block for block in blocks]
                forms.append(target_form-sum(forms))
                if (not np.array_equal(sum(forms), target_form)
                        or any(np.any((A@p != 0) & (A@p != 1)) for p in forms)):
                    raise ValueError('Boolean decomposition failed independent full-care integer replay')
                report.update(status='exact_full_care_'+{3:'three', 4:'four', 5:'five'}[readouts]+'_affine_Boolean_decomposition',
                              forms=[list(map(int, p)) for p in forms])
                break
            if any(int(i) in rows_used for i in bad):
                raise ValueError('SAT violates an already-encoded decomposition row')
            severity = np.max(np.maximum(-values[bad], values[bad]-1), axis=1)
            strongest = bad[np.argsort(-severity, kind='stable')[:8]]
            spread = bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)]
            try:
                for index in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(index)
                    rows_used.add(index)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'Boolean_decomposition_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
                  CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report


def subset_cnf(problem, form, row_indices, *, readouts=3, shift=0):
    """Rebuild a saved decomposition's legitimate subset constraints."""
    from scripts.certify_affine_root_enumeration import RangeBDD
    if (problem['denominator'] != 1 or readouts not in (3, 4, 5)
            or type(shift) is not int or not 0 <= shift <= 1):
        raise ValueError('bounded unimodular decomposition required')
    A, C = problem['A'], problem['C']
    indices = tuple(row_indices)
    if (len(C) > 8192 or C.shape[1] > 49 or np.max(np.abs(C), initial=0) > 100000
            or len(form) != A.shape[1] or any(type(v) is not int for v in form)
            or sum(map(abs, form)) >= 2**20 or len(set(indices)) != len(indices)
            or any(type(i) is not int or not 0 <= i < len(C) for i in indices)):
        raise ValueError('bounded source form and distinct care indices required')
    S = A@np.asarray(form, dtype=np.int64)
    if np.any((S < 0) | (S > 3)):
        raise ValueError('source count outside0..3')
    S = S+shift
    if np.any(S > readouts):
        raise ValueError('shifted source count exceeds fan-in')
    d = C.shape[1]
    bdd = RangeBDD((readouts-1)*d, maximum_nodes=120000)
    for index in indices:
        encode_row(bdd, C, S, index, d, readouts)
    return bdd.clauses, bdd.next_id-1
