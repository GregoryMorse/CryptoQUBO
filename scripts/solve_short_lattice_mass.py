"""LP-certified direction-mass targeting before a small sparse integer repair."""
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
from compiler.lattice_mass_dual import construct, verify
from compiler.native_inverse_decoder import thresholds
from compiler.semantic_quadratic_oracle import classify, local_query, query
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.synthesize_native_zero_basis import nearby_words, near_energies
from scripts.solve_semantic_native_neighborhood import choose_semantic_rows


def attempt(R, slack, output, seconds=80, metadata=None):
    import gurobipy as gp
    began = time.monotonic()
    image = np.c_[R, -R]
    report = dict(status='minimum_signed_direction_mass_LP_running',
                  direction_count=R.shape[1], constraint_rows=len(R),
                  integer_mass_search_maximum=8, finite_direction_dictionary_only=True,
                  global_feasibility_NOT_proved=True, catalog_mutated=False)
    if metadata:
        report.update(metadata)

    def save():
        report['seconds'] = time.monotonic() - began
        atomic_json(output, report)

    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model('minimum_signed_dictionary_repair_mass', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.SoftMemLimit = 3
            model.Params.Method = 1
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            model.Params.DualReductions = 0
            y = model.addMVar(image.shape[1], lb=0)
            constraints = model.addMConstr(sparse.csr_matrix(image), y, gp.GRB.GREATER_EQUAL, -slack)
            model.setObjective(y.sum())
            model.Params.TimeLimit = min(35, seconds - 2)
            model.optimize()
            report['LP'] = dict(solver_status=int(model.Status), seconds=float(model.Runtime),
                                solutions=int(model.SolCount), numeric_status_NOT_external_proof=True)
            if not model.SolCount:
                report['status'] = 'signed_direction_mass_LP_numeric_negative_OR_unresolved_NOT_proof'
                save()
                return report
            point = np.asarray(y.X)
            if np.min(image @ point + slack) < -1e-6 or np.min(point) < -1e-7:
                raise ValueError('direction-mass LP failed its retained finite primal constraints')
            report['LP'].update(objective=float(point.sum()), finite_primal_checked=True,
                                coefficients=point.tolist())
            try:
                dual = np.asarray(constraints.Pi)
                report['numeric_dual_available'] = True
            except gp.GurobiError:
                dual = np.zeros(len(R))
                report['numeric_dual_available'] = False
            proof = construct(R, slack, dual)
            report['exact_mass_lower_certificate'] = proof
            report['exact_mass_lower_replay'] = verify(R, slack, proof)
            lower = proof['integer_move_mass_lower_bound']
            if lower > 8:
                report['status'] = 'exact_direction_mass_exceeds_eight_NO_global_infeasibility_claim'
                save()
                return report
            K = max(3, min(8, lower + 1))
            report['tested_integer_mass_limit'] = K
            y.VType = gp.GRB.INTEGER
            y.UB = K
            model.addConstr(y.sum() <= K)
            rounded = np.maximum(0, np.rint(point)).astype(np.int64)
            if rounded.sum() <= K and np.all(image @ rounded + slack >= 0):
                y.Start = rounded
                report['exact_feasible_rounded_start'] = True
            else:
                y.VarHintVal = np.clip(rounded, 0, K)
                report['rounded_hint_NOT_a_feasibility_claim'] = True
            model.Params.SolutionLimit = 1
            model.Params.MIPFocus = 1
            model.Params.Heuristics = .5
            model.Params.TimeLimit = min(35, max(.01, seconds - (time.monotonic() - began) - 1))
            model.optimize()
            report['integer'] = dict(solver_status=int(model.Status), solutions=int(model.SolCount),
                                    seconds=float(model.Runtime), nodes=float(model.NodeCount))
            if not model.SolCount:
                report['status'] = 'small_direction_mass_integer_unresolved_OR_numeric_negative_NOT_proof'
                save()
                return report
            integer = np.rint(y.X).astype(np.int64)
            if np.any(integer < 0) or integer.sum() > K or np.any(image @ integer + slack < 0):
                raise ValueError('integer direction-mass point failed exact retained facets')
            report.update(status='finite_integer_direction_mass_repair_REQUIRES_semantic_separation',
                          integer_multiplicities=integer.tolist(), integer_mass=int(integer.sum()))
            save()
    return report


def run(source, kernel, saturation, cached, lattice, decoder, output):
    began = time.monotonic()
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    metadata = dict(format='cryptoqubo.minimum-signed-direction-mass.v1',
                    source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    base_coefficients=q.tolist(), core_variables=40, constant_NOT_capped=True)
    result = attempt(R, slack, output, metadata=metadata)
    if result.get('integer_multiplicities'):
        y = np.asarray(result['integer_multiplicities'], dtype=np.int64)
        candidate = q + (y[:len(D)] - y[len(D):]) @ D
        if int(np.max(np.abs(candidate[:-1]))) > d['coefficient_cap']:
            raise ValueError('integer repair exceeds physical coefficient cap')
        result.update(coefficients=candidate.tolist(), maxQ=int(np.max(np.abs(candidate[:-1]))))
        W, _ = nearby_words(zeros, 40)
        rhs = np.empty(W.size, dtype=np.int8)
        for start in range(0, W.size, 32768):
            rhs[start:start + 32768] = thresholds(W.flat[start:start + 32768], dec, 40)
        rhs = rhs.reshape(W.shape)
        energies = near_energies(candidate, 40, zeros)
        if np.any(energies < rhs):
            fresh = choose_semantic_rows(W, energies, rhs, set(d['initial_known_words']), maximum=128)
            result['radius_two_counterexamples'] = [classify(candidate, word, 40, dec) for word in fresh]
            if not fresh or any(not row['semantic_failure'] for row in result['radius_two_counterexamples']):
                raise ValueError('mass repair R2 failures did not replay')
        else:
            result['complete_semantic_radius_two_exact'] = True
            shell = local_query(candidate, 40, dec, zeros, radius=3, seconds=5)
            result['semantic_radius_three_probe'] = shell
            if not shell.get('counterexample'):
                import gurobipy as gp
                with gp.Env(empty=True) as env:
                    env.setParam('OutputFlag', 0)
                    env.setParam('ThreadLimit', 1)
                    env.start()
                    result['whole_cube_oracle'] = query(env, candidate, 40, dec, zeros, seconds=6)
        result['status'] = 'integer_direction_mass_repair_separated_NOT_global_certificate'
    result['total_seconds_including_exact_source_setup'] = time.monotonic() - began
    atomic_json(output, result)
    print(result['status'], result.get('exact_mass_lower_replay'), result.get('integer_mass'),
          result['total_seconds_including_exact_source_setup'], flush=True)


def control(output):
    positive = attempt(np.array([[1, 1]], dtype=np.int64), np.array([-3]), output.with_suffix('.positive.json'), seconds=12)
    fractional = attempt(2 * np.eye(2, dtype=np.int64), np.array([-1, -1]), output.with_suffix('.fractional.json'), seconds=12)
    negative = attempt(np.zeros((1, 2), dtype=np.int64), np.array([-1]), output.with_suffix('.negative.json'), seconds=12)
    if (positive.get('integer_mass') != 3 or positive['exact_mass_lower_replay']['integer_move_mass_lower_bound'] != 3
            or not 2 <= fractional.get('integer_mass', 0) <= 3 or not fractional.get('rounded_hint_NOT_a_feasibility_claim')
            or negative['LP']['solver_status'] != 3):
        raise ValueError('direction-mass LP, exact dual, integer repair and negative controls failed')
    atomic_json(output, dict(status='direction_mass_LP_exact_dual_and_integer_controls_passed',
                             positive=positive, fractional=fractional, negative=negative))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=name == 'output')
    parser.add_argument('--control', action='store_true')
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        run(args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
