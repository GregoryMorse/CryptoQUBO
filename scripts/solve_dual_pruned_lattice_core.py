"""Exact-dual reduced-cost core, LP first, then bounded integer repair."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.lattice_mass_dual import integer_bounds, construct
from compiler.semantic_quadratic_oracle import classify, local_query
from compiler.native_inverse_decoder import thresholds
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.synthesize_native_zero_basis import nearby_words, near_energies
from scripts.solve_semantic_native_neighborhood import choose_semantic_rows


def solve_core(R, slack, certificate, limit, output, seconds=30):
    import gurobipy as gp
    began = time.monotonic()
    pruning = integer_bounds(R, slack, certificate, limit)
    result = dict(status='exact_dual_pruned_core_starting', mass_limit=limit, pruning=pruning,
                  finite_direction_dictionary_only=True, numeric_negative_NOT_external_proof=True)
    if pruning.get('excluded_by_lower_bound'):
        result['status'] = 'mass_limit_excluded_by_exact_dual'
        atomic_json(output, result)
        return result
    upper = np.asarray(pruning['variable_upper_bounds'], dtype=np.int64)
    active = np.flatnonzero(upper)
    A = R[:, active % R.shape[1]] * np.where(active < R.shape[1], 1, -1)
    result['active_columns'] = active.tolist()
    zero_bad = np.flatnonzero((np.max(np.abs(A), axis=1, initial=0) == 0) & (slack < 0))
    if len(zero_bad):
        result.update(status='exact_dual_pruned_zero_row_exclusion', exclusion_row=int(zero_bad[0]))
        atomic_json(output, result)
        return result
    nonzero = np.flatnonzero(np.max(np.abs(A), axis=1, initial=0))
    lookup = {int(j): i for i, j in enumerate(active)}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model('dual_pruned_sparse_lattice_repair', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.SoftMemLimit = 2
            model.Params.Method = 1
            model.Params.DualReductions = 0
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            x = model.addMVar(len(active), lb=0, ub=upper[active])
            model.addMConstr(sparse.csr_matrix(A[nonzero]), x, gp.GRB.GREATER_EQUAL, -slack[nonzero])
            model.addConstr(x.sum() <= limit)
            costs = np.asarray(pruning['reduced_cost_numerators'], dtype=np.int64)[active]
            model.addConstr(costs.astype(float) @ x <= pruning['residual_budget'])
            for cover in pruning['cover_cuts']:
                indices = [lookup[j] for j in cover['indices']]
                model.addConstr(x[indices].sum() <= cover['upper'])
            model.setObjective(x.sum())
            model.Params.TimeLimit = min(10, seconds - 2)
            model.optimize()
            result['LP'] = dict(solver_status=int(model.Status), solutions=int(model.SolCount), seconds=float(model.Runtime))
            if model.SolCount:
                point = np.asarray(x.X)
                if np.any(A @ point + slack < -1e-6):
                    raise ValueError('pruned continuous core failed exact-row numerical replay')
                result['LP']['finite_primal_checked'] = True
                x.VType = gp.GRB.INTEGER
                rounded = np.rint(point).astype(np.int64)
                if (rounded.sum() <= limit and np.all(A @ rounded + slack >= 0)
                        and costs @ rounded <= pruning['residual_budget']):
                    x.Start = rounded
                else:
                    x.VarHintVal = np.clip(rounded, 0, upper[active])
                model.Params.SolutionLimit = 1
                model.Params.MIPFocus = 1
                model.Params.Heuristics = .5
                model.Params.TimeLimit = max(.01, seconds - (time.monotonic() - began) - 1)
                model.optimize()
                result['integer'] = dict(solver_status=int(model.Status), solutions=int(model.SolCount),
                                         seconds=float(model.Runtime), nodes=float(model.NodeCount))
                if model.SolCount:
                    values = np.rint(x.X).astype(np.int64)
                    if (np.any(values < 0) or np.any(values > upper[active]) or values.sum() > limit
                            or np.any(A @ values + slack < 0) or costs @ values > pruning['residual_budget']
                            or any(sum(int(values[lookup[j]]) for j in c['indices']) > c['upper'] for c in pruning['cover_cuts'])):
                        raise ValueError('pruned integer core failed exact certificate-derived bounds or original facets')
                    y = np.zeros(len(upper), dtype=np.int64)
                    y[active] = values
                    result.update(status='finite_integer_dual_pruned_repair_REQUIRES_separation',
                                  integer_multiplicities=y.tolist(), integer_mass=int(y.sum()))
    if 'integer_multiplicities' not in result:
        result['status'] = 'dual_pruned_core_numeric_negative_OR_unresolved_NOT_proof'
    result['seconds'] = time.monotonic() - began
    atomic_json(output, result)
    return result


def run(mass, audit, source, kernel, saturation, cached, lattice, decoder, output):
    m, a = (json.loads(p.read_text()) for p in (mass, audit))
    if (output.exists() or a['source_result_sha256'] != hashlib.sha256(mass.read_bytes()).hexdigest()
            or m['source_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest()):
        raise ValueError('fresh audited exact-dual core required')
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    result = dict(format='cryptoqubo.exact-dual-pruned-lattice-core.v1', source_mass_sha256=hashlib.sha256(mass.read_bytes()).hexdigest(),
                  source_short_scan_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), cases=[],
                  global_feasibility_NOT_proved=True, catalog_mutated=False)
    for limit in (6, 7):
        case = solve_core(R, slack, m['exact_mass_lower_certificate'], limit, output.with_suffix(f'.mass{limit}.json'), seconds=25)
        result['cases'].append(case)
        if case.get('integer_multiplicities'):
            y = np.asarray(case['integer_multiplicities'], dtype=np.int64)
            Q = q + (y[:len(D)] - y[len(D):]) @ D
            case.update(coefficients=Q.tolist(), maxQ=int(np.max(np.abs(Q[:-1]))))
            W, _ = nearby_words(zeros, 40)
            rhs = np.empty(W.size, dtype=np.int8)
            for start in range(0, W.size, 32768):
                rhs[start:start + 32768] = thresholds(W.flat[start:start + 32768], dec, 40)
            rhs = rhs.reshape(W.shape)
            E = near_energies(Q, 40, zeros)
            if np.any(E < rhs):
                new = choose_semantic_rows(W, E, rhs, set(d['initial_known_words']), maximum=128)
                case['radius_two_counterexamples'] = [classify(Q, word, 40, dec) for word in new]
                if not new or any(not row['semantic_failure'] for row in case['radius_two_counterexamples']):
                    raise ValueError('new core R2 violations did not replay')
            else:
                case['complete_semantic_radius_two_exact'] = True
                case['semantic_radius_three_probe'] = local_query(Q, 40, dec, zeros, radius=3, seconds=5)
            # Preserve this concrete point and its cuts; do not silently treat
            # surviving local checks as global positivity.
            break
    result['status'] = 'dual_pruned_lattice_core_finished_NOT_global_certificate'
    atomic_json(output, result)
    print(result['status'], [(c['mass_limit'], c['pruning'].get('remaining_variables'), c.get('integer_mass'), c.get('maxQ'),
                              len(c.get('radius_two_counterexamples', [])), c.get('integer')) for c in result['cases']], flush=True)


def control(output):
    R = np.array([[1, 1]], dtype=np.int64)
    s = np.array([-3])
    positive = solve_core(R, s, construct(R, s, [1]), 3, output.with_suffix('.positive.json'), seconds=10)
    R2 = 2 * np.eye(2, dtype=np.int64)
    s2 = np.array([-1, -1])
    negative = solve_core(R2, s2, construct(R2, s2, [.5, .5]), 1, output.with_suffix('.negative.json'), seconds=10)
    if positive.get('integer_mass') != 3 or negative.get('integer', {}).get('solver_status') != 3:
        raise ValueError('pruned feasible and infeasible core controls failed')
    atomic_json(output, dict(status='dual_pruned_core_positive_and_negative_controls_passed', positive=positive, negative=negative))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('mass', 'audit', 'source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=name == 'output')
    parser.add_argument('--control', action='store_true')
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        run(args.mass, args.audit, args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
