"""Lazy exact range recognition on a complete unimodular care chart.

Encode only violated rows of the binary-minor count model. Every positive
is replayed on ALL rows. An exclusion requires independent RUP replay on
the encoded subset; budgets and native solver claims are not exclusions.
"""
import sys
import time
from threading import Timer
import numpy as np
from compiler.binary_minor_count_range import binary_problem, from_bits


def solve(problem, parity, *, seconds=6, excluded_minor_words=()):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import RangeBDD, explicit_empty_step, replay_rup
    if not .2 <= seconds <= 20:
        raise ValueError('finite lazy binary-minor budget required')
    started = time.monotonic()
    data = binary_problem(problem, parity)
    C, h = data['C'], data['h']
    d = C.shape[1]
    if len(C) > 8192 or d > 49 or np.max(np.abs(C), initial=0) > 100000:
        raise ValueError('bounded full-care binary minor required')
    bdd = RangeBDD(d, maximum_nodes=120000)
    exclusions = tuple(tuple(word) for word in excluded_minor_words)
    if (len(exclusions) > 128 or len(set(exclusions)) != len(exclusions)
            or any(len(word) != d or any(type(v) is not int or v not in (0, 1) for v in word) for word in exclusions)):
        raise ValueError('bounded distinct Boolean minor-label exclusions required')
    for word in exclusions:
        bdd.add([-j-1 if value else j+1 for j, value in enumerate(word)])
    report = dict(status='lazy_binary_minor_budget_NOT_infeasibility', form=None,
                  complete_care_rows=len(C), binary_unknowns=d, iterations=0,
                  encoded_rows=0, arbitrary_coefficient_cap_used=False,
                  excluded_minor_words=[list(word) for word in exclusions])
    proof_backend = sys.platform != 'win32'
    backend = 'g4' if proof_backend else 'm22'
    report['SAT_backend'] = backend
    rows_used = set()
    row_order = []
    with Solver(name=backend, bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        cursor = len(bdd.clauses)
        for iteration in range(128):
            left = seconds-(time.monotonic()-started)
            if left <= .01:
                break
            report['iterations'] = iteration+1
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
                    proof = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                except ValueError as error:
                    if d > 10:
                        report.update(status='lazy_solver_UNSAT_NOT_independently_certified',
                                      proof_replay_error=str(error))
                        break
                    lines = []
                    for width in reversed(range(d+1)):
                        for word in range(1 << width):
                            clause = [-i-1 if word >> i & 1 else i+1 for i in range(width)]
                            lines.append(' '.join(map(str, clause+[0])))
                    proof = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                report.update(status=('exact_remaining_minor_count_labels_exhausted' if exclusions else
                                      'exact_THIS_parity_count_range_excluded'),
                              independent_RUP=proof, proof_lines=lines,
                              exclusion_uses_only_source_verified_range_rows=True)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            bits = np.asarray([assignment.get(j+1, 0) for j in range(d)], dtype=np.int64)
            high = h+C@bits
            bad = np.flatnonzero((high < 0) | (high > 1))
            if not len(bad):
                form = from_bits(problem, parity, bits)
                if form is None:
                    raise ValueError('lazy candidate failed independent full-care integer replay')
                report.update(status='exact_integer_count_from_lazy_binary_minor_SAT', form=list(form),
                              minor_high_bits=list(map(int, bits)))
                break
            if any(int(i) in rows_used for i in bad):
                raise ValueError('SAT assignment violates an already-encoded exact range row')
            # A small diverse batch avoids encoding the entire expensive care
            # before the first SAT decision. Ordering cannot remove solutions.
            severity = np.maximum(-high[bad], high[bad]-1)
            strongest = bad[np.argsort(-severity, kind='stable')[:12]]
            spread = bad[np.linspace(0, len(bad)-1, min(12, len(bad)), dtype=int)]
            try:
                for index in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                    if time.monotonic()-started >= seconds:
                        break
                    terms = tuple((j+1, int(w)) for j, w in enumerate(C[index]) if w)
                    bdd.add([bdd.encode(terms, -int(h[index]), 1-int(h[index]))])
                    rows_used.add(index)
                    row_order.append(index)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'lazy_binary_minor_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, encoded_rows=len(rows_used),
                  encoded_row_indices_in_order=row_order,
                  BDD_nodes=len(bdd.nodes), CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report


def subset_cnf(problem, parity, row_indices, *, excluded_minor_words=()):
    """Rebuild the exact original CNF of a saved subset-RUP certificate."""
    from scripts.certify_affine_root_enumeration import RangeBDD
    data = binary_problem(problem, parity)
    C, h = data['C'], data['h']
    indices = tuple(row_indices)
    if (len(C) > 8192 or C.shape[1] > 49 or np.max(np.abs(C), initial=0) > 100000
            or len(set(indices)) != len(indices)
            or any(type(i) is not int or not 0 <= i < len(C) for i in indices)):
        raise ValueError('distinct bounded source range-row indices required')
    bdd = RangeBDD(C.shape[1], maximum_nodes=120000)
    exclusions = tuple(tuple(word) for word in excluded_minor_words)
    if (len(exclusions) > 128 or len(set(exclusions)) != len(exclusions)
            or any(len(word) != C.shape[1] or any(type(v) is not int or v not in (0, 1) for v in word) for word in exclusions)):
        raise ValueError('bounded distinct Boolean minor-label exclusions required')
    for word in exclusions:
        bdd.add([-j-1 if value else j+1 for j, value in enumerate(word)])
    for index in indices:
        terms = tuple((j+1, int(w)) for j, w in enumerate(C[index]) if w)
        bdd.add([bdd.encode(terms, -int(h[index]), 1-int(h[index]))])
    return bdd.clauses, bdd.next_id-1
