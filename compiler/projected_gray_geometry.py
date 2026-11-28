"""Eliminate the highest minor digit BEFORE two-output count synthesis.

G(t)=bit1(t)XORbit2(t) obeysG(R+4H)=G(R)XOR(H mod2) for every integer.
Write S_minor=v+4h,0<=v<=3,h Boolean,and R=Cv. The wholeGF2-affine
class ofG(S) depends only onv:
 G(R)XOR(C mod2)*(v//2) = targetXOR(C mod2)*target_minor.
Unknown h only needs a later binary range fit0<=R//4+C*h<=1.
No coefficient cap,no bound on integer heights,and no fixed cell bank.
The projected geometry is necessary,not by itself a valid two-output cell.
"""
from threading import Timer
from itertools import combinations
import sys
import time
import numpy as np
from compiler.gapped_count_geometry import data
from compiler.gray_count_range import gray, xor_literal
from scripts.search_modular_boolean_cell_remainders import ResidueBDD


def base_cnf(problem, old, excluded_low_minors=()):
    old, delta = data(problem, old, 2)
    if old.shape[1] < 3:
        raise ValueError('at least three old states required for a two-output saving')
    d, k = problem['C'].shape[1], old.shape[1]
    bdd = ResidueBDD(2*d+k, maximum_nodes=150000)
    # v->3-v leaves G(Cv)XORC*(v//2) invariant,as C*1=1.
    bdd.add([-2])
    selectors = list(range(2*d+1, 2*d+k+1))
    for pair in combinations(selectors, 2):
        bdd.add([s for s in selectors if s not in pair])
    excluded = tuple(tuple(v) for v in excluded_low_minors)
    if (len(excluded) > 64 or len(excluded) != len(set(excluded))
            or any(len(v) != d or v[0] > 1 or any(type(a) is not int or not 0 <= a <= 3 for a in v) for v in excluded)):
        raise ValueError('bounded distinct normalized exact low-digit exclusions required')
    for word in excluded:
        bdd.add([-(2*j+bit+1) if v >> bit & 1 else 2*j+bit+1 for j, v in enumerate(word) for bit in range(2)])
    return bdd, delta, selectors


def add_row(bdd, C, delta, selectors, index):
    row = C[index]
    terms = tuple((2*j+bit+1, int(v)*(1 << bit)) for j, v in enumerate(row) if v for bit in range(2))
    output = bdd.encode_residue(terms, 60, 8)
    inputs = [2*j+2 for j, v in enumerate(row) if v % 2]
    inputs += [selectors[j] for j, bit in enumerate(delta[index]) if bit]
    phase = xor_literal(bdd, inputs)
    bdd.add([-output, phase])
    bdd.add([output, -phase])


def subset_cnf(problem, old, rows, *, excluded_low_minors=()):
    bdd, delta, selectors = base_cnf(problem, old, excluded_low_minors)
    rows = tuple(rows)
    if len(rows) != len(set(rows)) or any(type(i) is not int or not 0 <= i < len(delta) for i in rows):
        raise ValueError('distinct bounded exact source row indices required')
    for index in rows:
        add_row(bdd, problem['C'], delta, selectors, index)
    return bdd.clauses, bdd.next_id-1


def solve(problem, old, *, seconds=10, excluded_low_minors=(), resume=None):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    if not .2 <= seconds <= 60:
        raise ValueError('finite projected Gray geometry budget required')
    started = time.monotonic()
    old, delta = data(problem, old, 2)
    C, d = problem['C'], problem['C'].shape[1]
    bdd, delta, selectors = base_cnf(problem, old, excluded_low_minors)
    report = dict(status='projected_Gray_geometry_budget_NOT_infeasibility', low_minor=None, selected=None,
        complete_care_rows=len(old), independent_unknowns=2*d+old.shape[1],
        eliminated_high_minor_bits=d, integer_height_deferred=True,
        encoded_row_indices_in_order=[], excluded_low_minors=[list(v) for v in excluded_low_minors],
        scope='Necessary geometry forANYinteger-affine0..7count replacingANY3+oftheseoldstates up toANYGF2-affine phase on this fixed chart. SAT geometry isNOTa range-valid count orleaf.')
    used = set()
    if resume is not None:
        if (resume['status'] != 'projected_Gray_geometry_budget_NOT_infeasibility'
                or resume['complete_care_rows'] != len(old)
                or resume['independent_unknowns'] != 2*d+old.shape[1]
                or resume['excluded_low_minors'] != report['excluded_low_minors']):
            raise ValueError('only a matching unresolved geometry checkpoint may continue')
        for index in resume['encoded_row_indices_in_order']:
            if type(index) is not int or not 0 <= index < len(old) or index in used:
                raise ValueError('distinct bounded saved source-row indices required')
            add_row(bdd, C, delta, selectors, index)
            used.add(index)
            report['encoded_row_indices_in_order'].append(index)
        if len(bdd.clauses) != resume['CNF_clauses'] or bdd.next_id-1 != resume['CNF_variables']:
            raise ValueError('saved subset CNF did not reconstruct exactly;do not cold restart')
        report.update(initial_source_rows_reused=len(used), saved_subset_CNF_rebuilt_exactly=True,
            CDCL_learned_clauses_restored=False)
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
                    if 2*d+old.shape[1] > 10:
                        report.update(status='projected_Gray_solver_UNSAT_NOT_independently_certified', proof_replay_error=str(error))
                        break
                    lines = []
                    for width in reversed(range(2*d+old.shape[1]+1)):
                        for word in range(1 << width):
                            clause = [-j-1 if word >> j & 1 else j+1 for j in range(width)]
                            lines.append(' '.join(map(str, clause+[0])))
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                report.update(status=('exact_remaining_projected_Gray_geometry_excluded_WITH_explicit_nogoods' if excluded_low_minors else
                                      'exact_THIS_ANY3plus_two_output_count_geometry_excluded'),
                    independent_RUP=checked, proof_lines=lines)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            v = np.asarray([assignment.get(2*j+1, 0)+2*assignment.get(2*j+2, 0) for j in range(d)], dtype=np.int64)
            selected = np.asarray([assignment.get(j, 0) for j in selectors], dtype=np.int64)
            if v[0] > 1 or selected.sum() < 3:
                raise ValueError('projected Gray normalization or selection constraint violated')
            R = C@v
            mismatch = gray(R) ^ ((C % 2)@(v//2) % 2) ^ (delta@selected % 2)
            bad = np.flatnonzero(mismatch)
            if not len(bad):
                report.update(status='exact_full_care_projected_Gray_geometry_NOT_height_or_leaf',
                    low_minor=list(map(int, v)), selected=list(map(int, np.flatnonzero(selected))),
                    canonical_height_min=int((R//4).min()), canonical_height_max=int((R//4).max()))
                break
            report['last_rejected_low_minor'] = list(map(int, v))
            report['last_rejected_selected'] = list(map(int, np.flatnonzero(selected)))
            if any(int(i) in used for i in bad):
                raise ValueError('projected Gray candidate violates an encoded row')
            batch = bad[np.linspace(0, len(bad)-1, min(16, len(bad)), dtype=int)]
            try:
                for index in map(int, batch):
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(bdd, C, delta, selectors, index)
                    report['encoded_row_indices_in_order'].append(index)
                    used.add(index)
            except ValueError as error:
                if 'node cap' not in str(error) and 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'projected_Gray_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
        CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report
