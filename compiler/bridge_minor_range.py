"""Exact finite-minor synthesis of centered, ambiguous (2,3) count cells.

For an integer-unimodular affine minor, its integer counts in 0..6 determine
ALL coefficients. Thus there is no arbitrary coefficient bound and no need
to guess the signs of the outside band. This is a fixed-chart cell search,
not a general QUBO or all-width lower bound. A positive must pass full care;
an exclusion must have a separately replayed SAT proof.
"""
import sys
import time
from itertools import combinations
from threading import Timer
import numpy as np
from compiler.gray_count_range import validate, xor_literal
from compiler.bridge_count_band import verify_centered_form
from scripts.certify_affine_root_enumeration import RangeBDD, explicit_empty_step, replay_rup


def band(values):
    return ((values >= 2) & (values <= 4)).astype(np.int64)


def base(problem, old=None, fixed_target=None, encoding='bdd', fixed_parity=None, fixed_selected=None):
    if (old is None) == (fixed_target is None):
        raise ValueError('exactly one of old columns or a fixed target required')
    validate(problem, np.zeros(len(problem['A']), dtype=np.int64))
    C, N = problem['C'], problem['numerator']
    d = C.shape[1]
    if old is not None:
        old = np.asarray(old)
        if (old.ndim != 2 or len(old) != len(C) or not 3 <= old.shape[1] <= 8
                or np.any((old != 0) & (old != 1))):
            raise ValueError('three to eight Boolean full-care old columns required')
        old = old.astype(np.int64)
        delta = old ^ ((C % 2) @ old[problem['minor_rows']] % 2)
        selectors = list(range(3*d+1, 3*d+old.shape[1]+1))
    else:
        fixed_target = validate(problem, fixed_target)
        delta, selectors = None, []
    if encoding not in ('bdd', 'binary'):
        raise ValueError('reviewed exact BDD or binary-adder encoding required')
    if encoding == 'binary':
        from compiler.weighted_range_cnf import WeightedRangeCNF
        bdd = WeightedRangeCNF(3*d+len(selectors))
    else:
        bdd = RangeBDD(3*d+len(selectors), maximum_nodes=150000)
    middle = []
    for j in range(d):
        terms = tuple((3*j+bit+1, 1 << bit) for bit in range(3))
        bdd.add([bdd.encode(terms, 0, 6)])
        middle.append(bdd.encode(terms, 2, 4))
        if fixed_target is not None:
            bdd.add([middle[-1] * (1 if fixed_target[problem['minor_rows'][j]] else -1)])
    # S -> 6-S preserves the bridge output; some representative has S_minor0<=3.
    bdd.add([-3])
    # Enforce 2*c+sum(weights)=6 EXACTLY, not only a band-label condition.
    center = 2*N[0] + N[1:].sum(axis=0)
    terms = tuple((3*j+bit+1, int(v)*(1 << bit))
                  for j, v in enumerate(center) if v for bit in range(3))
    bdd.add([bdd.encode(terms, 6, 6)])
    if selectors:
        for pair in combinations(selectors, 2):
            bdd.add([s for s in selectors if s not in pair])
    if fixed_parity is not None:
        if len(fixed_parity) != d or any(type(v) is not int or v not in (0,1) for v in fixed_parity):
            raise ValueError('aligned literal integer coefficient parities required')
        low = problem['A'][problem['minor_rows']] @ np.asarray(fixed_parity,dtype=np.int64) % 2
        for j, value in enumerate(low):
            bdd.add([(3*j+1)*(1 if value else -1)])
    if fixed_selected is not None:
        if (not selectors or not 3 <= len(fixed_selected) <= len(selectors)
                or len(fixed_selected) != len(set(fixed_selected))
                or any(type(j) is not int or not 0 <= j < len(selectors) for j in fixed_selected)):
            raise ValueError('three-plus distinct fixed old selectors required')
        for j, selector in enumerate(selectors):
            bdd.add([selector*(1 if j in fixed_selected else -1)])
    return dict(bdd=bdd, middle=middle, delta=delta, selectors=selectors,
                old=old, fixed_target=fixed_target)


def add_row(state, problem, index):
    bdd, row = state['bdd'], problem['C'][index]
    terms = tuple((3*j+bit+1, int(v)*(1 << bit))
                  for j, v in enumerate(row) if v for bit in range(3))
    bdd.add([bdd.encode(terms, 0, 6)])
    middle = bdd.encode(terms, 2, 4)
    if state['fixed_target'] is not None:
        bdd.add([middle * (1 if state['fixed_target'][index] else -1)])
    else:
        literals = [state['middle'][j] for j, v in enumerate(row) if v % 2]
        literals += [state['selectors'][j] for j, v in enumerate(state['delta'][index]) if v]
        required = xor_literal(bdd, literals)
        bdd.add([-middle, required])
        bdd.add([middle, -required])


def subset_cnf(problem, rows, *, old=None, fixed_target=None, encoding='bdd', fixed_parity=None, fixed_selected=None):
    state = base(problem, old, fixed_target, encoding, fixed_parity, fixed_selected)
    rows = tuple(rows)
    if (len(rows) != len(set(rows))
            or any(type(i) is not int or not 0 <= i < len(problem['A']) for i in rows)):
        raise ValueError('distinct full-care row indices required')
    for index in rows:
        add_row(state, problem, index)
    bdd = state['bdd']
    return bdd.clauses, bdd.next_id-1


def solve(problem, *, old=None, fixed_target=None, seconds=30, initial_rows=(), encoding='bdd', fixed_parity=None, fixed_selected=None):
    from pysat.solvers import Solver
    if not .2 <= seconds <= 90:
        raise ValueError('finite exact bridge-minor search budget required')
    started = time.monotonic()
    state = base(problem, old, fixed_target, encoding, fixed_parity, fixed_selected)
    bdd, d = state['bdd'], problem['C'].shape[1]
    rows = list(initial_rows)
    if (len(rows) > 128 or len(rows) != len(set(rows))
            or any(type(i) is not int or not 0 <= i < len(problem['A']) for i in rows)):
        raise ValueError('bounded distinct initial care indices required')
    report = dict(status='bridge_minor_budget_NOT_infeasibility', form=None, phase=None, selected=None,
        coefficient_cap_imposed=False, integer_coefficients_by_unimodular_minor=True,
        complete_care_rows=len(problem['A']), solver_unknowns=3*d+len(state['selectors']),
        all_physical_affine_phases_allowed=old is not None,
        scope=('Centered(2,3)root on THIS complete chart for the specified full truth table'
               if old is None else 'Centered(2,3)root on THIS complete chart, replacing ANY3+ supplied old states up to ANY physical GF2-affine phase'),
        encoded_row_indices_in_order=rows.copy(), exact_constraint_encoding=encoding,
        fixed_coefficient_parities=fixed_parity, fixed_old_selectors=fixed_selected, catalog_mutated=False)
    try:
        for index in rows:
            add_row(state, problem, index)
    except ValueError as error:
        if 'node RAM guard' not in str(error):
            raise
        report.update(status='bridge_minor_BDD_budget_NOT_infeasibility', seconds=time.monotonic()-started)
        return report
    proof_backend = sys.platform != 'win32'
    report['SAT_backend'] = 'g4' if proof_backend else 'm22'
    used = set(rows)
    with Solver(name=report['SAT_backend'], bootstrap_with=bdd.clauses, with_proof=proof_backend) as solver:
        cursor = len(bdd.clauses)
        for iteration in range(256):
            report['iterations'] = iteration+1
            left = seconds-(time.monotonic()-started)
            if left <= .01:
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
                    report.update(status='bridge_minor_solver_UNSAT_NOT_independently_certified', proof_error=str(error))
                    break
                report.update(status='exact_THIS_centered_bridge_minor_family_excluded',
                              independent_RUP=checked, proof_lines=lines)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            minor = np.asarray([sum((1 << bit)*assignment.get(3*j+bit+1, 0) for bit in range(3))
                                for j in range(d)], dtype=np.int64)
            form = problem['numerator'] @ minor
            values = problem['C'] @ minor
            if (minor[0] > 3 or np.any(minor > 6)
                    or 2*form[0]+sum(form[1:]) != 6):
                raise ValueError('minor SAT lost exact domain, normalization or complement center')
            if fixed_parity is not None and np.any(form % 2 != np.asarray(fixed_parity)):
                raise ValueError('minor SAT lost its source-verified coefficient parities')
            if state['fixed_target'] is not None:
                target = state['fixed_target']
                selected, phase = [], np.zeros(d, dtype=np.int64)
            else:
                selected = [j for j, s in enumerate(state['selectors']) if assignment.get(s, 0)]
                if len(selected) < 3:
                    raise ValueError('minor SAT lost minimum state saving')
                if fixed_selected is not None and set(selected) != set(fixed_selected):
                    raise ValueError('minor SAT lost its fixed old selectors')
                target = state['old'][:, selected].sum(axis=1) % 2
                phase = problem['numerator'] @ (target[problem['minor_rows']] ^ band(minor)) % 2
            expected = target ^ (problem['A'] @ phase % 2)
            bad = np.flatnonzero((values < 0) | (values > 6) | (band(values) != expected))
            if not len(bad):
                integer_form = list(map(int, form))
                if not verify_centered_form(problem['A'][:, 1:], expected, integer_form):
                    raise ValueError('SAT bridge positive failed complete exact replay')
                report.update(status='exact_full_care_centered_bridge_integer_form', form=integer_form,
                              phase=list(map(int, phase)), selected=selected, minor_counts=list(map(int, minor)))
                break
            if any(int(i) in used for i in bad):
                raise ValueError('minor SAT violates an already-encoded full-care row')
            severity = np.maximum(-values[bad], values[bad]-6)
            strong = bad[np.argsort(-severity, kind='stable')[:8]]
            spread = bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)]
            batch = list(dict.fromkeys(map(int, np.r_[strong, spread])))
            try:
                for index in batch:
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(state, problem, index)
                    used.add(index)
                    report['encoded_row_indices_in_order'].append(index)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'bridge_minor_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
                  CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report
