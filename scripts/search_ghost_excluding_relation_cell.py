"""Function-first local relation synthesis against one actual invalid alias.

A SAT master chooses existing ports. A small real LP asks for ANY globally
nonnegative zero-field quadratic cell, zero on the source chart and positive
on the invalid alias. No coefficient cap and no prescribed target coupling.
Both positive cells and negative Farkas proposals are replayed with integers.
Numeric negatives/timeouts may be skipped heuristically but NEVER establish
infeasibility. Physical auxiliaries are not introduced by the SAT selectors.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import argparse, hashlib, json, math, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_port_root_master import load_case
from scripts.search_local_cut_relation_cell import cut_features, cut_to_qubo
from scripts.polish_streaming_fixed_leaf import atomic_json


def project(word, ports):
    return sum((word >> i & 1) << j for j, i in enumerate(ports))


def distinguish_clauses(selected, target, width):
    """A zero-field cell must distinguish target from each care AND its flip."""
    mask = (1 << width) - 1
    return tuple(sorted({tuple(i + 1 for i in range(width) if (w ^ target ^ flip) >> i & 1)
                         for w in selected for flip in (0, mask)}))


def exact_ray(A, b, numerical):
    A = np.asarray(A, dtype=np.int64)
    b = np.asarray(b, dtype=np.int64)
    ray = np.asarray(numerical, dtype=float)
    if not len(ray) or not np.all(np.isfinite(ray)) or not np.max(np.abs(ray)):
        return None
    ray /= np.max(np.abs(ray))
    for sign in (1, -1):
        for scale in (1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096, 65536, 1048576):
            y = np.rint(sign * scale * ray).astype(np.int64)
            if np.any(y < 0) or not np.any(y) or np.any(A.T @ y) or int(b @ y) >= 0:
                continue
            divisor = math.gcd(*map(int, y))
            y //= divisor
            return dict(nonzero_row_weights=[(i, int(v)) for i, v in enumerate(y) if v],
                        rhs_product=int(b @ y), coefficient_products=list(map(int, A.T @ y)))
    return None


def verify_cell(ports, selected, target, integers):
    k = len(ports)
    F = cut_features(range(1 << k), k).astype(np.int64)
    care = tuple(sorted({project(w, ports) for w in selected}))
    energy = F @ np.asarray(integers, dtype=np.int64)
    alias = project(target, ports)
    if np.any(energy < 0) or np.any(energy[list(care)]) or energy[alias] <= 0:
        raise ValueError('local cell failed its complete integer truth table')
    q = cut_to_qubo(tuple(map(int, integers)), k)
    return dict(ports=ports, cut_coefficients=list(map(int, integers)), coefficients=q,
                source_care_patterns=care, invalid_local_word=alias,
                invalid_word_energy=int(energy[alias]), complete_integer_truth_table=list(map(int, energy)),
                maxQ=max(map(abs, q)), physical_auxiliary_variables=0,
                all_local_assignments_verified=1 << k, all_source_witnesses_zero=True)


def window_lp(gp, env, ports, selected, target, deadline):
    k = len(ports)
    F = cut_features(range(1 << (k - 1)), k).astype(np.int64)
    care = tuple(sorted({project(w, ports) for w in selected}))
    Z = cut_features(care, k).astype(np.int64)
    t = cut_features((project(target, ports),), k).astype(np.int64)
    A = np.vstack((-F, Z, -Z, -t))
    b = np.asarray([0] * (len(A) - 1) + [-1], dtype=np.int64)
    with gp.Model('function_first_exact_local_cell', env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = 1
        model.Params.Method = 1
        model.Params.FeasibilityTol = 1e-9
        model.Params.InfUnbdInfo = 1
        model.Params.DualReductions = 0
        model.Params.SoftMemLimit = .5
        model.Params.TimeLimit = max(.05, min(2., deadline - time.monotonic()))
        c = model.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
        constraints = model.addConstr(A.astype(float) @ c <= b.astype(float))
        model.setObjective(0)
        model.optimize()
        if model.Status == gp.GRB.INFEASIBLE:
            certificate = exact_ray(A, b, constraints.FarkasDual)
            return dict(ports=ports, status='exact_window_excluded' if certificate else 'numeric_negative_NOT_proof',
                        certificate=certificate, care_patterns=care), None
        if not model.SolCount:
            return dict(ports=ports, status='finite_window_timeout_NOT_infeasibility'), None
        for limit in (8, 64, 4096, 1000000):
            fractions = [Fraction(float(v)).limit_denominator(limit) for v in c.X]
            denominator = math.lcm(*(v.denominator for v in fractions))
            integers = [int(v * denominator) for v in fractions]
            divisor = math.gcd(*integers)
            if not divisor:
                continue
            integers = tuple(v // divisor for v in integers)
            if max(map(abs, integers)) > 10**6:
                continue
            if np.any(A @ np.asarray(integers, dtype=np.int64) > b):
                continue
            return dict(ports=ports, status='exact_positive'), verify_cell(ports, selected, target, integers)
        return dict(ports=ports, status='numeric_positive_recovery_unresolved'), None


def run(reference, output, *, word=640, arity=7, seconds=100, windows=600):
    import gurobipy as gp
    from pysat.card import CardEnc, EncType
    from pysat.solvers import Solver
    if not 3 <= arity <= 10 or not 10 <= seconds <= 150 or not 1 <= windows <= 2000:
        raise ValueError('finite window, arity and time limits required')
    started = time.monotonic()
    deadline = started + seconds
    case, _ = load_case(reference)
    n = case['width']
    m = case['modulus']
    if type(word) is not int or not 0 <= word < 1 << n:
        raise ValueError('invalid bounded word')
    x = (case['left_offset'] + sum(v * (word >> i & 1) for i, v in enumerate(case['left_weights']))) % m
    y = (case['right_offset'] + sum(v * (word >> i & 1) for i, v in enumerate(case['right_weights']))) % m
    if x * y % m == 1:
        raise ValueError('target must decode to an invalid inverse pair')
    clauses = distinguish_clauses(case['selected'], word, n)
    cardinality = CardEnc.equals(list(range(1, n + 1)), arity, encoding=EncType.seqcounter)
    report = dict(format='cryptoqubo.function-first-local-relation.v1', status='searching',
                  reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(), word=word,
                  decoded_invalid_pair=(x, y), arity=arity, width=n, initial_hitting_clauses=clauses,
                  trace=[], heuristic_skips=0, exact_excluded_windows=0, public_catalog_mutated=False,
                  physical_auxiliary_variables_added=0, uniform_compiler_proved=False,
                  scope='Fixed source witness chart, zero-field nonnegative local quadratic relations only')
    def save():
        report['seconds'] = time.monotonic() - started
        atomic_json(output, report)
    save()
    with Solver(name='g4', bootstrap_with=[*cardinality.clauses, *clauses]) as master, gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for iteration in range(windows):
            if time.monotonic() >= deadline - 1:
                report['status'] = 'finite_deadline_NOT_infeasibility'
                break
            if not master.solve():
                report['status'] = ('exact_all_arity_windows_excluded' if not report['heuristic_skips']
                                    else 'heuristic_master_exhausted_NOT_infeasibility')
                break
            positive = {v for v in master.get_model() if 0 < v <= n}
            ports = tuple(i for i in range(n) if i + 1 in positive)
            if len(ports) != arity:
                raise ValueError('SAT selector count mismatch')
            step, cell = window_lp(gp, env, ports, case['selected'], word, deadline)
            report['trace'].append(step)
            if cell:
                report.update(status='exact_new_nonnegative_local_relation_cell', cell=cell)
                save()
                break
            if step['status'] == 'exact_window_excluded':
                report['exact_excluded_windows'] += 1
            else:
                report['heuristic_skips'] += 1
            # Any proper subset cell lifts to this window. Numeric exclusions
            # are only heuristic omissions, explicitly preventing an UNSAT claim.
            master.add_clause([i + 1 for i in range(n) if i not in ports])
            if iteration % 10 == 0:
                save()
        else:
            report['status'] = 'finite_window_limit_NOT_infeasibility'
    save()
    print(dict(status=report['status'], arity=arity, windows=len(report['trace']),
               exact_excluded=report['exact_excluded_windows'], skips=report['heuristic_skips'],
               maxQ=report.get('cell', {}).get('maxQ'), seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--word', type=int, default=640)
    parser.add_argument('--arity', type=int, default=7)
    parser.add_argument('--seconds', type=float, default=100)
    parser.add_argument('--windows', type=int, default=600)
    args = parser.parse_args()
    run(args.reference, args.output, word=args.word, arity=args.arity, seconds=args.seconds, windows=args.windows)
