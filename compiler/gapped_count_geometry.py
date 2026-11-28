"""Targeted modular-remainder geometry BEFORE gapped-root height fitting.

For S=q*z+r,r Boolean,let b=r on an identity affine minor and C=A*N.
Then R=C*b has remainder0/1 moduloq and canonical carry floor(R/q).
Every actual z differs from that carry by an integer-affine function.
Consequently its GF2-affine class depends on b alone,not the height.

Jointly select2+ old states. Projecting away affine functions gives rows
d=old+(C mod2)*old_minor. The necessary exact congruences are
 R_i mod2q in {q*(d_i dot selectors),q*(d_i dot selectors)+1}.
Reuse the existing source-tested residue BDD,not a new residue algebra.
SAT geometry is NOT a range-valid cell. Only a later complete height fit
can produce one. Exclusions have fixed-chart/specified-gap scope only.
"""
from threading import Timer
import sys
import time
import numpy as np
from compiler.gray_count_range import validate, xor_literal
from scripts.search_modular_boolean_cell_remainders import ResidueBDD


def data(problem, old, gap):
    old = np.asarray(old)
    if (old.ndim != 2 or old.shape[0] != len(problem['C']) or not 2 <= old.shape[1] <= 8
            or np.any((old != 0) & (old != 1)) or type(gap) is not int or not 2 <= gap <= 7):
        raise ValueError('bounded Boolean old-state columns and specified gap2..7 required')
    validate(problem, old[:, 0])
    old = old.astype(np.int64)
    C = problem['C']
    delta = old ^ ((C % 2)@old[problem['minor_rows']] % 2)
    if not np.all(C.sum(axis=1) == 1):
        raise ValueError('affine identity minor must preserve the constant-one column')
    return old, delta


def base_cnf(problem, old, gap, excluded_remainders=()):
    old, delta = data(problem, old, gap)
    d, k = problem['C'].shape[1], old.shape[1]
    bdd = ResidueBDD(d+k, maximum_nodes=150000)
    # R->1-R flips its Boolean remainder and negates its canonical carry;
    # the carry's GF2 class is unchanged. Normalize one minor remainder0.
    bdd.add([-1])
    selectors = list(range(d+1, d+k+1))
    # At least two selectors:no auxiliary cardinality variables needed.
    for excluded in selectors:
        bdd.add([s for s in selectors if s != excluded])
    exclusions = tuple(tuple(b) for b in excluded_remainders)
    if (len(exclusions) > 64 or len(exclusions) != len(set(exclusions))
            or any(len(b) != d or b[0] or any(type(v) is not int or v not in (0, 1) for v in b) for b in exclusions)):
        raise ValueError('bounded distinct normalized exact minor remainder exclusions required')
    for b in exclusions:
        bdd.add([-(j+1) if v else j+1 for j, v in enumerate(b)])
    return bdd, delta, selectors


def add_row(bdd, C, delta, selectors, index, gap):
    terms = tuple((j+1, int(v)) for j, v in enumerate(C[index]) if v)
    bdd.add([bdd.encode_residue(terms, 3 | (3 << gap), 2*gap)])
    carry = bdd.encode_residue(terms, 3 << gap, 2*gap)
    selected = xor_literal(bdd, [selectors[j] for j, bit in enumerate(delta[index]) if bit])
    bdd.add([-carry, selected])
    bdd.add([carry, -selected])


def subset_cnf(problem, old, gap, rows, *, excluded_remainders=()):
    bdd, delta, selectors = base_cnf(problem, old, gap, excluded_remainders)
    rows = tuple(rows)
    if len(rows) != len(set(rows)) or any(type(i) is not int or not 0 <= i < len(delta) for i in rows):
        raise ValueError('distinct bounded source care row indices required')
    for index in rows:
        add_row(bdd, problem['C'], delta, selectors, index, gap)
    return bdd.clauses, bdd.next_id-1


def solve(problem, old, gap, *, seconds=4, excluded_remainders=()):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    if not .2 <= seconds <= 20:
        raise ValueError('finite modular geometry budget required')
    started = time.monotonic()
    old, delta = data(problem, old, gap)
    C, d = problem['C'], problem['C'].shape[1]
    bdd, delta, selectors = base_cnf(problem, old, gap, excluded_remainders)
    report = dict(status='gapped_geometry_budget_NOT_infeasibility', remainder_minor=None,
        selected=None, gap=gap, independent_unknowns=d+old.shape[1],
        complete_care_rows=len(old), encoded_row_indices_in_order=[],
        excluded_remainders=[list(b) for b in excluded_remainders],
        physical_phase_eliminated=True, integer_height_deferred=True,
        scope='Necessary modular geometry for one rootP(S-qz) replacingANY2+ of these old states on this fixed complete chart at the specifiedq. A SAT geometry is NOT a leaf or a range-valid root.')
    proof_backend = sys.platform != 'win32'
    with Solver(name='g4' if proof_backend else 'm22', bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        cursor, used = len(bdd.clauses), set()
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
                    unknowns = d+old.shape[1]
                    if unknowns > 10:
                        report.update(status='geometry_solver_UNSAT_NOT_independently_certified', proof_replay_error=str(error))
                        break
                    lines = []
                    for width in reversed(range(unknowns+1)):
                        for word in range(1 << width):
                            clause = [-j-1 if word >> j & 1 else j+1 for j in range(width)]
                            lines.append(' '.join(map(str, clause+[0])))
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                report.update(status=('exact_remaining_gapped_geometry_excluded_WITH_explicit_nogoods' if excluded_remainders else
                                      'exact_THIS_gap_ANY2plus_one_root_geometry_excluded'),
                    proof_lines=lines, independent_RUP=checked)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            b = np.asarray([assignment.get(j+1, 0) for j in range(d)], dtype=np.int64)
            selected = np.asarray([assignment.get(j, 0) for j in selectors], dtype=np.int64)
            if b[0] or selected.sum() < 2:
                raise ValueError('geometry violated its normalization or selector minimum')
            R = C@b
            residue = R % (2*gap)
            required = delta@selected % 2
            bad = np.flatnonzero((residue != gap*required) & (residue != gap*required+1))
            if not len(bad):
                carry = R//gap
                target = old@selected % 2
                projected = target ^ (C % 2)@target[problem['minor_rows']] % 2
                if np.any((R % gap != 0) & (R % gap != 1)) or not np.array_equal(carry % 2, projected):
                    raise ValueError('geometry failed independent full-care modular/carry identity replay')
                report.update(status='exact_full_care_gapped_geometry_NOT_height_or_leaf',
                    remainder_minor=list(map(int, b)), selected=list(map(int, np.flatnonzero(selected))),
                    canonical_height_min=int(carry.min()), canonical_height_max=int(carry.max()))
                break
            if any(int(i) in used for i in bad):
                raise ValueError('geometry violates an already-encoded source row')
            batch = bad[np.linspace(0, len(bad)-1, min(16, len(bad)), dtype=int)]
            try:
                for index in map(int, batch):
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(bdd, C, delta, selectors, index, gap)
                    used.add(index)
                    report['encoded_row_indices_in_order'].append(index)
            except ValueError as error:
                if 'node cap' not in str(error) and 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'gapped_geometry_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
        CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report
