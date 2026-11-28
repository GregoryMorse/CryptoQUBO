"""Optimize two independent domain repairs, not a full coefficient MILP.

Keep an exact integer-affine pullback fixed. Only the two adjacent-root
domain weights vary. Stream the complete native cube to add necessary
semantic rows; independently replay every final integer polynomial.
The two-dimensional optimum is NOT an all-QUBO or radix optimum.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_port_root_master import load_case
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle, rows
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.polish_projected_six_star_core import export_audited_core
from sat_qubo.integer_qubo_rechart import unimodular_pair_pullback_parts, permute_qubo_coordinates


def run(ancestor, geometry, reference, center, output, *, case_index=0, seconds=100):
    import gurobipy as gp
    if not 10 <= seconds <= 150:
        raise ValueError('finite exact two-weight search budget required')
    started = time.monotonic()
    deadline = started + seconds
    old_case, old_q = load_case(ancestor)
    case, _ = load_case(reference)
    data = json.loads(geometry.read_text())
    record = data['cases'][case_index]
    if data['source_case'] != old_case or record['case'] != case:
        raise ValueError('exact source/target geometry binding required')
    derivation = record['derivations'][0]
    if derivation['retired_axes']:
        raise ValueError('no native projection permitted in constructive pullback')
    bare, domains, proof = unimodular_pair_pullback_parts(old_q, derivation['pivots'], derivation['forms'])
    order = derivation['kept_old_axes']
    bare = np.asarray(permute_qubo_coordinates(bare, order), dtype=np.int64)
    D = np.asarray([permute_qubo_coordinates(d, order) for d in domains], dtype=np.int64).T
    if D.shape != (len(bare), 2):
        raise ValueError('exactly two integer domain penalties required')
    prior = json.loads(center.read_text())
    if prior['case'] != case:
        raise ValueError('semantic cuts must belong to target case')
    _, Z = features(case['selected'], case['width'])
    if np.any(Z.astype(np.int64) @ bare) or np.any(Z.astype(np.int64) @ D):
        raise ValueError('pullback or repair loses required exact zeros')
    known = set(prior['known_constraint_words'])
    active = set()
    shift = np.asarray(copy_objective_shift(case), dtype=np.int64)
    checker = HalfCubeOracle(case)
    report = dict(format='cryptoqubo.two-domain-integer-repair.v1', status='searching', case=case,
                  reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
                  ancestor_sha256=hashlib.sha256(ancestor.read_bytes()).hexdigest(),
                  geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),
                  algebraic_transfer=proof, trace=[], actual_COPY_shift_included=True,
                  public_catalog_mutated=False, uniform_linear_compiler_proved=False,
                  optimum_scope='Two nonnegative integer domain weights in this fixed affine pullback only')
    def save():
        report.update(seconds=time.monotonic() - started, known_constraint_words=sorted(known))
        atomic_json(output, report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model('two_domain_weights', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.Method = 1
            model.Params.SoftMemLimit = .8
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            weights = model.addMVar(2, lb=0, ub=1000, vtype=gp.GRB.INTEGER)
            radius = model.addVar(lb=2, ub=10000)
            q = bare + D @ weights
            model.addConstr(q + shift <= radius)
            model.addConstr(q + shift >= -radius)
            model.setObjective(radius + .000001 * weights.sum())
            def add(words):
                fresh = sorted(set(map(int, words)) - active)
                if not fresh:
                    return 0
                known.update(fresh)
                active.update(fresh)
                _, F, h = rows(case, fresh)
                model.addConstr((F @ D).astype(float) @ weights >= (h - F @ bare).astype(float))
                return len(fresh)
            add(known)
            for iteration in range(50):
                remaining = deadline - time.monotonic()
                if remaining < 3:
                    report['status'] = 'finite_deadline_NOT_infeasibility'
                    break
                model.Params.TimeLimit = min(5, remaining - 2)
                model.optimize()
                step = dict(iteration=iteration, status=int(model.Status), solutions=int(model.SolCount))
                report['trace'].append(step)
                if not model.SolCount:
                    report['status'] = 'restricted_weight_box_unresolved_NOT_global_infeasibility'
                    save()
                    continue
                w = np.rint(weights.X).astype(np.int64)
                candidate = tuple(map(int, bare + D @ w))
                step.update(weights=list(map(int, w)), counted_maxQ=int(max(2, np.max(np.abs(np.asarray(candidate) + shift)))))
                save()
                bad, audit = checker.scan(candidate, exact=True, deadline=deadline)
                step['integer_audit_status'] = audit['status']
                if bad is None:
                    report['status'] = 'audit_pending_NOT_certificate'
                    break
                if bad:
                    step['new_cuts'] = add(bad)
                    if not step['new_cuts']:
                        raise ValueError('counterexample did not add an exact semantic constraint')
                    save()
                    continue
                if not set(case['selected']) <= set(audit['all_zero_words']):
                    raise ValueError('required witnesses lost')
                leaf, physical = export_audited_core(case, candidate, audit)
                report.update(status='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay',
                              best_core_coefficients=candidate, integer_audit=audit,
                              shared_leaf=leaf, disjoint_leaf=physical,
                              actual_maxQ=physical['max_abs_coefficient'], chosen_domain_weights=list(map(int, w)))
                save()
                break
            else:
                report['status'] = 'finite_iteration_limit_NOT_infeasibility'
    save()
    print(dict(status=report['status'], maxQ=report.get('actual_maxQ'),
               weights=report.get('chosen_domain_weights'), seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('ancestor', 'geometry', 'reference', 'center', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--case-index', type=int, default=0)
    parser.add_argument('--seconds', type=float, default=100)
    args = parser.parse_args()
    run(args.ancestor, args.geometry, args.reference, args.center, args.output,
        case_index=args.case_index, seconds=args.seconds)
