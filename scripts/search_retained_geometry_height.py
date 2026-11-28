"""Separate retained-count Boolean geometry from exact integer count heights.

This is a necessary-geometry SAT master, followed by an LP range test and a
small binary-height ILP. All retained outputs are the literal teacher in the
immutable input problem. Exact Farkas cuts may be reused globally. Integer
timeouts/rejections are only provisional diversifications, never proofs.

Only unimodular count minors are supported here. No coefficient cap is used;
all count coefficients follow from minor values in {0,1,2,3}.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse, hashlib, json, sys, threading, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.polish_streaming_fixed_leaf import atomic_json


def packed(row):
    return sum(int(v) << (64 * i) for i, v in enumerate(row))


def xor_rows(quad, linear, target, dimension):
    columns = [packed(row) for row in quad] + [packed(row) for row in linear]
    rhs = packed(target)
    return [(sum(((v >> bit) & 1) << j for j, v in enumerate(columns)),
             (rhs >> bit) & 1) for bit in range(dimension)]


def reduce_xor_rows(rows):
    """Exact equivalent GF(2) equations, shortest-row-first sparse elimination."""
    remaining = [(int(row), int(rhs)) for row, rhs in rows if row or rhs]
    basis = []
    while remaining:
        at = min(range(len(remaining)), key=lambda i: remaining[i][0].bit_count())
        row, rhs = remaining.pop(at)
        if not row:
            return [(0, 1)]
        terms = [j for j in range(row.bit_length()) if row >> j & 1]
        pivot = min(terms, key=lambda j: sum((other >> j) & 1 for other, _ in remaining))
        basis.append((pivot, row, rhs))
        remaining = [(other ^ row, value ^ rhs) if other >> pivot & 1 else (other, value)
                     for other, value in remaining]
        remaining = [(other, value) for other, value in remaining if other or value]
    for i in reversed(range(len(basis))):
        pivot, row, rhs = basis[i]
        for j in range(i):
            p, other, value = basis[j]
            if other >> pivot & 1:
                basis[j] = (p, other ^ row, value ^ rhs)
    return [(row, rhs) for _, row, rhs in basis]


def build_geometry(arrays, meta, *, reduce=True, maximum_variables=500000):
    cnf, odd, gamma, parity, info = build_joint_geometry(arrays, meta, outputs=1,
        reduce=reduce, maximum_variables=maximum_variables)
    return cnf, odd[0], gamma[0], parity[0], info


def build_joint_geometry(arrays, meta, *, outputs, reduce=True, maximum_variables=500000):
    B = arrays['Bfull'][:, arrays['active_columns']]
    n = B.shape[1] - 1
    kept = list(map(int, arrays['retained_coefficient_axes']))
    if not 1 <= outputs <= 3: raise ValueError('bounded count-output alphabet required')
    stride = n + len(kept)
    odd = [list(range(out * stride + 1, out * stride + n + 1)) for out in range(outputs)]
    gamma = [list(range(out * stride + n + 1, (out + 1) * stride + 1)) for out in range(outputs)]
    cnf = WeightedCNF(outputs * stride, maximum_variables=maximum_variables)
    products = [[cnf.conjunction(odd[out][i], odd[out][j]) for i, j in combinations(range(n), 2)]
                for out in range(outputs)]
    variables = [v for out in range(outputs) for v in products[out] + gamma[out]]
    equations = xor_rows(arrays['quadratic'], arrays['linear'], arrays['target'],
                         meta['quadratic_dimension'])
    width = len(products[0]) + len(gamma[0])
    equations = [(sum(row << (out * width) for out in range(outputs)), rhs) for row, rhs in equations]
    before = sum(row.bit_count() for row, _ in equations)
    if reduce:
        equations = reduce_xor_rows(equations)
    for row, rhs in equations:
        literal = -cnf.truth
        for j in range(row.bit_length()):
            if row >> j & 1:
                literal = cnf.xor(literal, variables[j])
        cnf.clauses.append([literal if rhs else -literal])
    minor_B = B[arrays['count_minor']]
    parity = [[] for _ in range(outputs)]
    for out in range(outputs):
        for row in minor_B:
            literal = -cnf.truth
            for j in np.flatnonzero(row[1:]):
                literal = cnf.xor(literal, odd[out][int(j)])
            parity[out].append(literal)
    # Only permutation symmetry is removed: order the integer odd masks.
    for out in range(outputs - 1):
        equal = cnf.truth
        for a, b in zip(reversed(odd[out]), reversed(odd[out + 1])):
            cnf.clauses.append([-equal, -a, b])
            equal = cnf.conjunction(equal, -cnf.xor(a, b))
    return cnf, odd, gamma, parity, dict(
        geometry_equations=len(equations), geometry_equation_terms=sum(r.bit_count() for r, _ in equations),
        original_equation_terms=before, equivalent_sparse_elimination=reduce)


def height_system(C, parity):
    """GE system F H >= rhs, with H unbounded in the LP declaration."""
    C = np.asarray(C, dtype=np.int64)
    parity = np.asarray(parity, dtype=np.int64)
    d = C.shape[1]
    matrix = np.vstack([2 * C, -2 * C, np.eye(d, dtype=np.int64), -np.eye(d, dtype=np.int64)])
    Cp = C @ parity
    rhs = np.r_[-Cp, Cp - 3, np.zeros(d, dtype=np.int64), -np.ones(d, dtype=np.int64)]
    return matrix, rhs


def derive_height_cut(C, parity, support, weights):
    """Independently verify the GE Farkas support, then derive w.P <= bound."""
    C = np.asarray(C, dtype=np.int64)
    F, rhs = height_system(C, parity)
    support = list(map(int, support)); weights = list(map(int, weights))
    if (not support or len(support) != len(weights) or len(set(support)) != len(support)
            or any(not 0 <= i < len(F) for i in support) or any(w > 0 for w in weights)):
        raise ValueError('literal nonpositive GE Farkas support required')
    if any(sum(w * int(F[i, j]) for i, w in zip(support, weights)) for j in range(F.shape[1])):
        raise ValueError('height Farkas support does not annihilate every coefficient')
    if sum(w * int(rhs[i]) for i, w in zip(support, weights)) >= 0:
        raise ValueError('height Farkas support does not reject this parity')
    rows, d = C.shape
    w = [0] * d; bound = 0
    for i, v in zip(support, weights):
        if i < rows:
            for j in range(d): w[j] += v * int(C[i, j])
        elif i < 2 * rows:
            for j in range(d): w[j] -= v * int(C[i - rows, j])
            bound -= 3 * v
        elif i >= 2 * rows + d:
            bound -= v
    divisor = gcd(*w, bound)
    if divisor:
        w = [v // divisor for v in w]; bound //= divisor
    if sum(a * int(b) for a, b in zip(w, parity)) <= bound:
        raise ValueError('derived height inequality failed to reject the master point')
    return dict(weights=w, bound=int(bound), farkas_support=support, farkas_weights=weights,
                exact_integer_annihilation_verified=True, all_true_height_solutions_preserved=True)


def recover_height_cut(C, parity, ray):
    from scripts.probe_conditioned_parent_quadratic_lift import (
        verify_integer_farkas, reconstruct_circuit_farkas)
    F, rhs = height_system(C, parity)
    ray = np.asarray(ray, dtype=float)
    support = np.flatnonzero(abs(ray) > 1e-9)
    if not 1 <= len(support) <= 225:
        return None
    small = F[support]; values = ray[support]; right = rhs[support]
    norm = float(max(abs(values)))
    proof = None
    for scale in (*range(1, 65), 256, 1024, 65536):
        weights = tuple(map(int, np.rint(values / norm * scale)))
        if verify_integer_farkas(small, right, len(small), weights):
            proof = dict(weights=[[i, w] for i, w in enumerate(weights) if w]); break
    if proof is None:
        proof = reconstruct_circuit_farkas(small, right, len(small), values)
    if proof is None:
        return None
    indices = [int(support[i]) for i, _ in proof['weights']]
    weights = [int(w) for _, w in proof['weights']]
    return derive_height_cut(C, parity, indices, weights)


def add_height_cut(cnf, parities, cut):
    literals = []; weights = []; bound = cut['bound']
    for literal, weight in zip(parities, cut['weights']):
        if not weight:
            continue
        literals.append(literal if weight > 0 else -literal); weights.append(abs(int(weight)))
        if weight < 0:
            bound -= weight
    cnf.weighted_at_most(literals, weights, int(bound))


def exact_height_form(M, C, parity, gamma, axes, heights):
    heights = np.asarray(heights, dtype=np.int64)
    if np.any((heights != 0) & (heights != 1)):
        return None
    form = M @ (np.asarray(parity, dtype=np.int64) + 2 * heights)
    S = C @ (np.asarray(parity, dtype=np.int64) + 2 * heights)
    if form[0] % 2 or np.any((S < 0) | (S > 3)):
        return None
    if any(((int(form[j]) // 2) & 1) != int(g) for j, g in zip(axes, gamma)):
        return None
    return form


def verify_candidate(arrays, meta, reduced_form):
    from scripts.search_all_retained_count import verify_joint_reuse
    form = np.zeros(arrays['Bfull'].shape[1], dtype=np.int64)
    form[arrays['active_columns']] = reduced_form
    return verify_joint_reuse(arrays['A'], arrays['parent_inverse'], arrays['parent_minor'],
                              arrays['carry'], arrays['teacher_forms'], meta['removed_mask'], form)


def timed_solve(solver, seconds):
    timer = threading.Timer(max(.001, seconds), solver.interrupt)
    timer.start()
    try:
        return solver.solve_limited(expect_interrupt=True)
    finally:
        timer.cancel(); solver.clear_interrupt()


def solve_heights(env, M, C, parity, gamma, axes, lp_point, *, seconds):
    import gurobipy as gp
    rounded = np.rint(lp_point).astype(np.int64)
    result = exact_height_form(M, C, parity, gamma, axes, rounded)
    if result is not None:
        return result, dict(rounded_LP_height_exact=True)
    base = M @ parity
    with gp.Model('count_binary_heights', env=env) as model:
        model.Params.OutputFlag = 0; model.Params.Threads = 1
        model.Params.SoftMemLimit = .5; model.Params.TimeLimit = max(.01, seconds)
        model.Params.SolutionLimit = 1; model.Params.MIPFocus = 1
        model.Params.IntFeasTol = 1e-9; model.Params.FeasibilityTol = 1e-9
        H = model.addMVar(len(M), vtype=gp.GRB.BINARY)
        H.Start = rounded
        model.addConstr(2 * C.astype(float) @ H >= -(C @ parity))
        model.addConstr(2 * C.astype(float) @ H <= 3 - C @ parity)
        for j, g in zip(axes, gamma):
            rhs = int(g) - int(base[j]) // 2
            lo = sum(int(v) for v in M[j] if v < 0)
            hi = sum(int(v) for v in M[j] if v > 0)
            z = model.addVar(lb=(lo - rhs) // 2 - 1, ub=(hi - rhs) // 2 + 1,
                             vtype=gp.GRB.INTEGER)
            model.addConstr(M[j].astype(float) @ H - 2 * z == rhs)
        model.optimize()
        info = dict(integer_solver_status=int(model.Status), integer_solutions=int(model.SolCount),
                    integer_timeout_is_NOT_infeasibility=True)
        if model.SolCount:
            result = exact_height_form(M, C, parity, gamma, axes, np.rint(H.X).astype(np.int64))
            if result is None:
                raise ValueError('binary height incumbent failed exact count and residue checks')
        return result, info


def run(source, output, *, seconds=60, sat_seconds=3, integer_seconds=.5, reduce=True):
    import gurobipy as gp
    from pysat.solvers import Solver
    started = time.monotonic(); deadline = started + seconds
    if not 1 <= seconds <= 150 or not .01 <= sat_seconds <= 10 or not .01 <= integer_seconds <= 2:
        raise ValueError('finite geometry/height resource budget required')
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}
        meta = json.loads(str(f['metadata']))
    B = arrays['Bfull'][:, arrays['active_columns']]
    M = arrays['inverse_numerator']; C = arrays['C_numerator']
    if int(arrays['denominator']) != 1 or not np.array_equal(M @ B[arrays['count_minor']], np.eye(len(M), dtype=np.int64)):
        raise ValueError('this decomposition requires an exact unimodular count minor')
    if not np.array_equal(C, B @ M):
        raise ValueError('count evaluation matrix failed exact integer reconstruction')
    if output.exists():
        raise ValueError('fresh immutable geometry/height run required')
    cnf, odd, gammas, parities, geometry = build_geometry(arrays, meta, reduce=reduce)
    initial_clauses = len(cnf.clauses)
    axes = list(map(int, arrays['retained_coefficient_axes']))
    result = dict(format='cryptoqubo.retained-geometry-height.v1',
                  status='geometry_height_unresolved_NOT_infeasibility',
                  source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  source_metadata=meta, geometry=geometry, queries=[], exact_height_cuts=[],
                  provisional_geometry_blockers=[], no_coefficient_cap_imposed=True,
                  public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    F, _ = height_system(C, np.zeros(len(M), dtype=np.int64))
    gain = None; provisional = 0
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('height_LP', env=env) as lp, Solver(name='g4', bootstrap_with=cnf.clauses, with_proof=True) as sat:
            lp.Params.OutputFlag = 0; lp.Params.Threads = 1; lp.Params.SoftMemLimit = .5
            lp.Params.Method = 1; lp.Params.DualReductions = 0; lp.Params.InfUnbdInfo = 1
            lp.Params.FeasibilityTol = 1e-9
            heights = lp.addMVar(len(M), lb=-gp.GRB.INFINITY)
            constraints = lp.addConstr(F.astype(float) @ heights >= np.zeros(len(F)))
            lp.setObjective(0)
            while time.monotonic() < deadline:
                before = time.monotonic()
                state = timed_solve(sat, min(sat_seconds, max(.01, deadline - before)))
                record = dict(iteration=len(result['queries']), SAT_seconds=time.monotonic() - before,
                              SAT_status='SAT' if state is True else 'UNSAT' if state is False else 'UNKNOWN')
                if state is not True:
                    result['queries'].append(record)
                    if state is False:
                        result['status'] = ('geometry_master_exhausted_WITH_provisional_blocks_NOT_infeasibility'
                                            if provisional else 'solver_reported_geometry_height_UNSAT_REQUIRES_proof_replay')
                        proof = sat.get_proof(); proof_path = output.with_suffix('.drup')
                        proof_path.write_text('\n'.join(proof) + '\n')
                        result['proof_sha256'] = hashlib.sha256(proof_path.read_bytes()).hexdigest()
                    break
                assignment = {abs(literal): literal > 0 for literal in sat.get_model()}
                lit = lambda v: int(assignment[abs(v)] == (v > 0))
                a = np.asarray([lit(v) for v in odd], dtype=np.int64)
                g = np.asarray([lit(v) for v in gammas], dtype=np.int64)
                P = np.asarray([lit(v) for v in parities], dtype=np.int64)
                if not np.array_equal((M @ P) % 2, np.r_[0, a]):
                    raise ValueError('master count-minor parities fail exact inverse check')
                record.update(odd_coefficients=list(map(int, a)), retained_bit1=list(map(int, g)),
                              minor_parities=list(map(int, P)))
                _, rhs = height_system(C, P); constraints.RHS = rhs
                lp.Params.TimeLimit = min(2, max(.01, deadline - time.monotonic()))
                before = time.monotonic(); lp.optimize()
                record.update(LP_status=int(lp.Status), LP_seconds=time.monotonic() - before)
                cut = None
                if lp.Status == gp.GRB.INFEASIBLE:
                    cut = recover_height_cut(C, P, constraints.FarkasDual)
                    record['exact_height_cut_recovered'] = cut is not None
                elif lp.SolCount:
                    before = time.monotonic()
                    reduced_form, info = solve_heights(env, M, C, P, g, axes, heights.X,
                        seconds=min(integer_seconds, max(.01, deadline - time.monotonic())))
                    record.update(info, integer_seconds=time.monotonic() - before)
                    if reduced_form is not None:
                        gain = verify_candidate(arrays, meta, reduced_form)
                if gain is not None:
                    result.update(status='exact_geometry_height_count_REQUIRES_native_composition', **gain)
                elif cut is not None:
                    result['exact_height_cuts'].append(dict(cut, rejected_minor_parities=P.tolist()))
                    try:
                        top = len(cnf.clauses); add_height_cut(cnf, parities, cut)
                        for clause in cnf.clauses[top:]: sat.add_clause(clause)
                    except MemoryError:
                        result['status'] = 'geometry_height_CNF_guard_NOT_infeasibility'; break
                else:
                    # This removes only one geometry for diversification. It is
                    # NEVER promoted into an exact infeasibility certificate.
                    blocker = [-v if lit(v) else v for v in odd + gammas]
                    cnf.clauses.append(blocker); sat.add_clause(blocker); provisional += 1
                    result['provisional_geometry_blockers'].append(dict(
                        odd_coefficients=a.tolist(), retained_bit1=g.tolist(),
                        reason='integer_or_numerical_oracle_unresolved_NOT_exact_rejection'))
                result['queries'].append(record)
                result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top,
                              SAT_clauses=len(cnf.clauses), initial_SAT_clauses=initial_clauses)
                atomic_json(output, result)
                if gain is not None: break
    result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top,
                  SAT_clauses=len(cnf.clauses), initial_SAT_clauses=initial_clauses)
    cnf_path = output.with_suffix('.cnf')
    with cnf_path.open('w') as stream:
        stream.write(f'p cnf {cnf.top} {len(cnf.clauses)}\n')
        for clause in cnf.clauses: stream.write(' '.join(map(str, clause)) + ' 0\n')
    result['final_CNF_sha256'] = hashlib.sha256(cnf_path.read_bytes()).hexdigest()
    atomic_json(output, result)
    if meta['control'] and gain is None:
        raise ValueError('known positive geometry/height control did not close')
    print({k: result.get(k) for k in ('status', 'outputs', 'seconds', 'SAT_variables')}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'): parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--sat-seconds', type=float, default=3)
    parser.add_argument('--integer-seconds', type=float, default=.5)
    parser.add_argument('--raw-equations', action='store_true')
    args = parser.parse_args()
    run(args.source, args.output, seconds=args.seconds, sat_seconds=args.sat_seconds,
        integer_seconds=args.integer_seconds, reduce=not args.raw_equations)
