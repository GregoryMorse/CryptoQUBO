"""Integer-specific necessary geometry BEFORE centered bridge height fitting.

S=c+sum(w*x) in0..6, 2c+sum(w)=6; g(S)=1[2<=S<=4]. Write
w=p+2t,c=p0+2t0. On odd S, g(S)=bit1(S)=bit1(sum(p*x)) XOR
affine(t). Thus a retired old XOR T must agree with that quadratic digit,
up to a free affine f, on the half p0 XOR sum(p*x)=1. The low physical
coefficient parities have even total. Unknown higher count digits disappear.

Nonconstant-low restriction needs a SEPARATE fixed-chart q2 exclusion/rank
argument supplied by the caller. A satisfying geometry is NOT a count or
QUBO. A timeout is not an exclusion. Every positive is checked on ALL care;
every negative needs independently replayed SAT proof.
"""
import hashlib
import sys
import time
from itertools import combinations
from threading import Timer
import numpy as np
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup


def data(B, old):
    B, old = np.asarray(B), np.asarray(old)
    if (B.ndim != 2 or old.ndim != 2 or len(B) != len(old)
            or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 48
            or not 3 <= old.shape[1] <= 8 or np.any((B != 0) & (B != 1))
            or np.any((old != 0) & (old != 1))):
        raise ValueError('bounded Boolean full-care inputs and three to eight old columns required')
    B, old = B.astype(np.int64), old.astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    return B, old, A


def exclusions(d, k, records):
    if len(records) > 32:
        raise ValueError('bounded explicit parity/subset exclusions required')
    result = []
    for record in records:
        low, selected = record['low_parity'], record['selected']
        if (len(low) != d or any(type(v) is not int or v not in (0,1) for v in low)
                or not 3 <= len(selected) <= k or len(selected) != len(set(selected))
                or any(type(j) is not int or not 0 <= j < k for j in selected)):
            raise ValueError('aligned explicit low/subset exclusion required')
        result.append((tuple(low),tuple(sorted(selected))))
    if len(result) != len(set(result)):
        raise ValueError('duplicate parity/subset exclusion')
    return tuple(result)


def fingerprint(B, old, require_nonconstant, excluded_low_subsets=()):
    B, old, _ = data(B, old)
    digest = hashlib.sha256()
    digest.update(str((B.shape, old.shape, bool(require_nonconstant))).encode('ascii'))
    digest.update(B.astype(np.uint8).tobytes())
    digest.update(old.astype(np.uint8).tobytes())
    digest.update(str(exclusions(B.shape[1]+1,old.shape[1],excluded_low_subsets)).encode('ascii'))
    return digest.hexdigest()


def base(B, old, *, require_nonconstant=True, excluded_low_subsets=()):
    B, old, A = data(B, old)
    d, k = A.shape[1], old.shape[1]
    cnf = WeightedCNF(2*d+k, maximum_variables=500000)
    low = list(range(1, d+1))
    phase = list(range(d+1, 2*d+1))
    selectors = list(range(2*d+1, 2*d+k+1))
    parity = -cnf.truth
    for literal in low[1:]:
        parity = cnf.xor(parity, literal)
    cnf.clauses.append([-parity])
    if require_nonconstant:
        cnf.clauses.append(low[1:])
    for pair in combinations(selectors, 2):
        cnf.clauses.append([s for s in selectors if s not in pair])
    for bits, selected in exclusions(d,k,excluded_low_subsets):
        cnf.clauses.append([v*(-1 if bit else 1)for v,bit in zip(low,bits)]
            +[v*(-1 if j in selected else 1)for j,v in enumerate(selectors)])
    return dict(cnf=cnf, B=B, A=A, old=old, low=low, phase=phase, selectors=selectors,
                prefix={(): (-cnf.truth, -cnf.truth)}, require_nonconstant=bool(require_nonconstant))


def add_row(state, index):
    cnf = state['cnf']
    indices = tuple(map(int, np.flatnonzero(state['B'][index])))
    prefix = ()
    for j in indices:
        key = (*prefix, j)
        if key not in state['prefix']:
            low, high = state['prefix'][prefix]
            bit = state['low'][j+1]
            carry = cnf.conjunction(low, bit)
            state['prefix'][key] = (cnf.xor(low, bit), cnf.xor(high, carry))
        prefix = key
    low, high = state['prefix'][prefix]
    odd = cnf.xor(low, state['low'][0])
    required = state['phase'][0]
    for j in indices:
        required = cnf.xor(required, state['phase'][j+1])
    for j, bit in enumerate(state['old'][index]):
        if bit:
            required = cnf.xor(required, state['selectors'][j])
    cnf.clauses.extend(([-odd, -high, required], [-odd, high, -required]))


def subset_cnf(B, old, rows, *, require_nonconstant=True, excluded_low_subsets=()):
    state = base(B, old, require_nonconstant=require_nonconstant,excluded_low_subsets=excluded_low_subsets)
    rows = tuple(rows)
    if len(rows) != len(set(rows)) or any(type(i) is not int or not 0 <= i < len(state['B']) for i in rows):
        raise ValueError('distinct source care indices required')
    for index in rows:
        add_row(state, index)
    return state['cnf'].clauses, state['cnf'].top


def check(B, old, low, phase, selected, *, require_nonconstant=True):
    B, old, A = data(B, old)
    d, k = A.shape[1], old.shape[1]
    if (len(low) != d or len(phase) != d or any(type(v) is not int or v not in (0, 1) for v in (*low, *phase))
            or not 3 <= len(selected) <= k or len(selected) != len(set(selected))
            or any(type(j) is not int or not 0 <= j < k for j in selected)):
        raise ValueError('exact aligned low/phase/selectors required')
    p = np.asarray(low, dtype=np.int64)
    counts = B @ p[1:]
    odd = (p[0]+counts) % 2
    residual = ((counts//2) + old[:, selected].sum(axis=1) + A @ np.asarray(phase, dtype=np.int64)) % 2
    good = (sum(low[1:]) % 2 == 0 and (not require_nonconstant or any(low[1:])))
    bad = np.flatnonzero((odd == 1) & (residual != 0))
    return bool(good and not len(bad)), bad, int(odd.sum())


def solve(B, old, *, seconds=60, require_nonconstant=True, initial_rows=(), resume=None, excluded_low_subsets=()):
    from pysat.solvers import Solver
    if not .2 <= seconds <= 90:
        raise ValueError('finite odd-half geometry budget required')
    started = time.monotonic()
    state = base(B, old, require_nonconstant=require_nonconstant,excluded_low_subsets=excluded_low_subsets)
    cnf, d, k = state['cnf'], state['A'].shape[1], state['old'].shape[1]
    source = fingerprint(state['B'], state['old'], require_nonconstant,excluded_low_subsets)
    rows = list(initial_rows)
    if resume is not None:
        if (rows or resume['status'] != 'odd_half_geometry_budget_NOT_infeasibility'
                or resume['model_fingerprint'] != source):
            raise ValueError('matching unresolved source-bound geometry checkpoint required')
        rows = list(resume['encoded_row_indices_in_order'])
    if (len(rows) != len(set(rows)) or len(rows) > 8192
            or any(type(i) is not int or not 0 <= i < len(state['B']) for i in rows)):
        raise ValueError('distinct bounded source seed rows required')
    report = dict(status='odd_half_geometry_budget_NOT_infeasibility', model_fingerprint=source,
        low_parity=None, phase=None, selected=None, complete_care_rows=len(state['B']),
        independent_unknowns=2*d+k, require_nonconstant_low=bool(require_nonconstant),
        excluded_low_subsets=[dict(low_parity=list(p),selected=list(s))for p,s in exclusions(d,k,excluded_low_subsets)],
        encoded_row_indices_in_order=rows.copy(), coefficient_magnitudes_not_modeled=True,
        geometry_is_NOT_a_count_or_leaf=True, catalog_mutated=False)
    try:
        for index in rows:
            add_row(state, index)
    except MemoryError:
        report.update(status='odd_half_CNF_guard_NOT_infeasibility', seconds=time.monotonic()-started)
        return report
    if resume is not None:
        if len(cnf.clauses) != resume['CNF_clauses'] or cnf.top != resume['CNF_variables']:
            raise ValueError('saved odd-half subset CNF did not reconstruct exactly')
        report.update(initial_source_rows_reused=len(rows), source_CNF_rebuilt_exactly=True,
                      CDCL_learned_clauses_restored=False)
    backend = 'g4' if sys.platform != 'win32' else 'm22'
    report['SAT_backend'] = backend
    used = set(rows)
    with Solver(name=backend, bootstrap_with=cnf.clauses, with_proof=backend == 'g4') as solver:
        cursor = len(cnf.clauses)
        for iteration in range(1024):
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
                lines = explicit_empty_step(solver.get_proof() if backend == 'g4' else [])
                try:
                    checked = replay_rup(cnf.clauses, lines, cnf.top)
                except ValueError as error:
                    report.update(status='odd_half_native_UNSAT_NOT_certified', proof_error=str(error))
                    break
                report.update(status=('exact_remaining_odd_half_geometry_excluded_WITH_explicit_nogoods'if excluded_low_subsets
                                      else'exact_THIS_odd_half_geometry_excluded'),
                              independent_RUP=checked, proof_lines=lines)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            low = [assignment.get(v, 0) for v in state['low']]
            phase = [assignment.get(v, 0) for v in state['phase']]
            selected = [j for j, v in enumerate(state['selectors']) if assignment.get(v, 0)]
            good, bad, odd_rows = check(state['B'], state['old'], low, phase, selected,
                                        require_nonconstant=require_nonconstant)
            if good:
                report.update(status='exact_full_care_odd_half_geometry_NOT_count_or_leaf',
                              low_parity=low, phase=phase, selected=selected, odd_care_rows=odd_rows)
                break
            if not len(bad):
                raise ValueError('SAT lost parity, nonconstancy or selector base constraints')
            if any(int(i) in used for i in bad):
                raise ValueError('odd-half candidate violates an already encoded exact care row')
            batch = list(dict.fromkeys(map(int, np.r_[bad[:16], bad[np.linspace(0,len(bad)-1,min(16,len(bad)),dtype=int)]])))
            try:
                for index in batch:
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(state, index)
                    used.add(index)
                    report['encoded_row_indices_in_order'].append(index)
            except MemoryError:
                report['status'] = 'odd_half_CNF_guard_NOT_infeasibility'
                break
            for clause in cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(cnf.clauses)
        else:
            report['status'] = 'odd_half_iteration_guard_NOT_infeasibility'
    report.update(seconds=time.monotonic()-started, CNF_clauses=len(cnf.clauses), CNF_variables=cnf.top,
                  shared_popcount_prefixes=len(state['prefix']))
    return report
