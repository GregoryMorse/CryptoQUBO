"""One exact-unit-priced outlier, a warm30-variable core, shared semantic cuts."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
from collections import Counter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.outlier_repair_core import OutlierCore
from compiler.lattice_mass_dual import construct
from compiler.native_inverse_decoder import thresholds
from compiler.semantic_quadratic_oracle import classify, local_query, query
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.certify_dual_pruned_core import build
from scripts.audit_retained_geometry_height import replay_proof
from scripts.polish_streaming_fixed_leaf import features, atomic_json
from scripts.synthesize_native_zero_basis import nearby_words, near_energies
from scripts.solve_semantic_native_neighborhood import choose_semantic_rows


def verify_six(path, mass_path, source, core):
    root = json.loads(path.read_text())
    if (root['status'] != 'bounded_integer_core_UNSAT_independent_RUP_verified'
            or root['source_mass_sha256'] != hashlib.sha256(mass_path.read_bytes()).hexdigest()
            or root['source_short_scan_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest()):
        raise ValueError('exact same-dictionary six-move exclusion required for mass equality')
    case_path = path.parent / root['certificate_report']
    if hashlib.sha256(case_path.read_bytes()).hexdigest() != root['certificate_report_sha256']:
        raise ValueError('six-move exclusion report changed')
    case = json.loads(case_path.read_text())
    cnf, _, _ = build(core.A[root['selected_original_rows']], core.slack[root['selected_original_rows']],
                      core.spec['upper'], 6, core.spec['covers'])
    digest = hashlib.sha256()
    digest.update(f'p cnf {cnf.top} {len(cnf.clauses)}\n'.encode())
    for clause in cnf.clauses:
        digest.update((' '.join(map(str, clause)) + ' 0\n').encode())
    proof = case_path.with_suffix('.drup')
    if (digest.hexdigest() != case['CNF_sha256']
            or hashlib.sha256(case_path.with_suffix('.cnf').read_bytes()).hexdigest() != case['CNF_sha256']
            or hashlib.sha256(proof.read_bytes()).hexdigest() != case['proof_export']['sha256']
            or case['proof_export']['export_limit_reached']):
        raise ValueError('six-move CNF or complete proof changed')
    with proof.open() as stream:
        return replay_proof(cnf.clauses, stream, cnf.top)


def breadth_remaining(order, branches):
    """Unvisited branches only; prior numeric failures remain unproved records."""
    visited = {branch['outlier'] for branch in branches}
    return [j for j in order if j not in visited]


def run(mass, six, source, kernel, saturation, cached, lattice, decoder, output, seconds=150, resume=None):
    import gurobipy as gp
    began = time.monotonic()
    deadline = began + seconds
    paths = dict(mass=mass, six=six, source=source, kernel=kernel, saturation=saturation,
                 cached=cached, lattice=lattice, decoder=decoder)
    hashes = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in paths.items()}
    m = json.loads(mass.read_text())
    if output.exists() or not 30 <= seconds <= 180 or m['source_sha256'] != hashes['source']:
        raise ValueError('fresh finite source-bound outlier campaign required')
    d, D, base, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    known = set(d['initial_known_words'])
    result = dict(format='cryptoqubo.unit-price-outlier-warm-core.v1', status='unit_price_outlier_scan_running',
                  source_sha256=hashes, entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  compiler_sha256=hashlib.sha256((ROOT/'compiler/outlier_repair_core.py').read_bytes()).hexdigest(),
                  initial_known_words=sorted(known), branch_records=[], candidates=[], new_cuts=[],
                  fixed_base_coefficients=base.tolist(), constant_NOT_capped=True,
                  global_feasibility_NOT_proved=True, catalog_mutated=False,
                  scope='One exact-unit-reduced-cost outlier plus residual mass6 in the30-column core; NOT all mass7 repairs or other charts.')
    previous = None
    if resume:
        previous = json.loads(resume.read_text())
        if (previous['source_sha256'] != hashes or previous['compiler_sha256'] != result['compiler_sha256']
                or previous['status'] not in ('unit_price_outlier_budget_exhausted_NOT_infeasibility',
                                               'unit_price_outlier_scan_finished_NOT_global_infeasibility')):
            raise ValueError('resume changed mathematical sources/core code or is not a saved terminal checkpoint')
        result.update(previous)
        result.update(status='unit_price_outlier_scan_running', entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      resumed_from_sha256=hashlib.sha256(resume.read_bytes()).hexdigest(),
                      resumed_from_path=resume.as_posix(), optimizer_state_NOT_resumed=True,
                      prior_seconds=previous.get('cumulative_seconds', previous['seconds']))

    def save():
        result.update(seconds=time.monotonic()-began, known_words=sorted(known),
                      known_thresholds=thresholds(sorted(known), dec, 40).tolist())
        result['cumulative_seconds'] = result.get('prior_seconds', 0) + result['seconds']
        atomic_json(output, result)

    W = rhs = None
    stop = False
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        core = OutlierCore(env, R, slack, m['exact_mass_lower_certificate'], required_mass=6)
        try:
            result['six_move_exclusion_RUP_replayed'] = verify_six(six, mass, source, core)
            if previous:
                if previous['core_specification'] != core.spec or previous['initial_known_words'] != sorted(known):
                    raise ValueError('resume changed the original residual dictionary')
                for item in result['new_cuts']:
                    Q = np.asarray(result['candidates'][item['candidate_index']]['coefficients'], dtype=np.int64)
                    replay = classify(Q, item['word'], 40, dec)
                    if (not replay['semantic_failure'] or replay['energy'] != item['energy']
                            or replay['threshold'] != item['threshold'] or item['row_index'] != len(core.R)):
                        raise ValueError('resumed semantic cut failed exact replay/order')
                    _, F = features([item['word']], 40); F = F.astype(np.int64)
                    core.add_rows(F @ D.T, F @ base-np.asarray([item['threshold']]))
                    known.add(item['word'])
                if sorted(known) != previous['known_words']:
                    raise ValueError('resume lost or invented a prior arithmetic cut')
            result['core_specification'] = core.spec
            order = sorted(core.spec['unit_outliers'], key=lambda j: (
                int(np.maximum(-slack-R[:, j % len(D)]*(1 if j < len(D) else -1), 0).sum()),
                int(np.count_nonzero(slack+R[:, j % len(D)]*(1 if j < len(D) else -1) < 0)), j))
            result['outlier_order'] = order
            if previous and previous['outlier_order'] != order:
                raise ValueError('resume changed the deterministic branch order')
            todo = breadth_remaining(order, result['branch_records'])
            save()

            def learn(words, Q, reason, candidate_index):
                fresh = sorted(set(map(int, words))-known)
                if not fresh:
                    raise ValueError('semantic rejection supplied no new necessary cut')
                witnesses = [classify(Q, word, 40, dec) for word in fresh]
                if any(not row['semantic_failure'] for row in witnesses):
                    raise ValueError('new outlier cut failed exact arithmetic replay')
                _, F = features(fresh, 40); F = F.astype(np.int64)
                bounds = np.asarray([row['threshold'] for row in witnesses], dtype=np.int64)
                start = len(core.R)
                core.add_rows(F @ D.T, F @ base-bounds)
                for j, row in enumerate(witnesses):
                    result['new_cuts'].append(dict(row, reason=reason, candidate_index=candidate_index, row_index=start+j))
                known.update(fresh)

            for outlier in todo:
                if time.monotonic() > deadline-3 or stop:
                    break
                branch = dict(outlier=outlier, attempts=[])
                result['branch_records'].append(branch)
                for attempt in range(3):
                    remaining = deadline-time.monotonic()
                    if remaining < 3:
                        break
                    step = core.solve(outlier, lp_seconds=min(1.5 if attempt else .6, remaining/4),
                                      integer_seconds=min(1.2, remaining/3))
                    branch['attempts'].append(step)
                    if 'values' not in step:
                        break
                    values = np.asarray(step['values'], dtype=np.int64)
                    eta = np.zeros(2*len(D), dtype=np.int64); eta[core.active] = values
                    Q = base + D[outlier % len(D)]*(1 if outlier < len(D) else -1) + (eta[:len(D)]-eta[len(D):])@D
                    if np.max(np.abs(Q[:-1])) > d['coefficient_cap'] or not core.check(values, outlier):
                        raise ValueError('native outlier repair exceeds original exact cap/facets')
                    candidate = dict(outlier=outlier, core_values=values.tolist(), coefficients=Q.tolist(),
                                     maxQ=int(np.max(np.abs(Q[:-1]))), native_constant=int(Q[-1]),
                                     source_rows=len(core.R), branch_attempt=attempt)
                    index = len(result['candidates']); result['candidates'].append(candidate)
                    if W is None:
                        W, _ = nearby_words(zeros, 40)
                        rhs = np.empty(W.size, dtype=np.int8)
                        for start in range(0, W.size, 32768):
                            rhs[start:start+32768] = thresholds(W.flat[start:start+32768], dec, 40)
                        rhs = rhs.reshape(W.shape)
                    E = near_energies(Q, 40, zeros)
                    if np.any(E < rhs):
                        fresh = choose_semantic_rows(W, E, rhs, known, maximum=32)
                        candidate['radius_two_counterexample_words'] = fresh
                        learn(fresh, Q, 'radius_two', index); save(); continue
                    candidate['complete_semantic_radius_two_exact'] = True
                    remaining = deadline-time.monotonic()
                    if remaining < .1:
                        break
                    shell = local_query(Q, 40, dec, zeros, radius=3, seconds=min(3, remaining))
                    candidate['semantic_radius_three_probe'] = shell
                    if shell.get('counterexample'):
                        learn([shell['counterexample']['word']], Q, 'radius_three', index); save(); continue
                    remaining = deadline-time.monotonic()
                    if remaining < .1:
                        break
                    response = query(env, Q, 40, dec, zeros, seconds=min(6, remaining))
                    candidate['whole_cube_oracle'] = response
                    if response.get('counterexample'):
                        learn([response['counterexample']['word']], Q, 'whole_cube', index); save(); continue
                    result['status'] = 'native_integer_candidate_survived_bounded_query_REQUIRES_certificate'
                    result['pending_candidate_index'] = index
                    stop = True
                    break
                branch['termination'] = ('pending_global_certificate' if stop else
                    'attempt_limit_unresolved' if len(branch['attempts']) == 3 and 'values' in branch['attempts'][-1] else
                    'budget_unresolved' if time.monotonic() > deadline-3 else
                    branch['attempts'][-1]['status'] if branch['attempts'] else 'unstarted')
                save()
            result['unvisited_outliers'] = breadth_remaining(order, result['branch_records'])
            result['outcomes'] = dict(Counter(step['status'] for branch in result['branch_records'] for step in branch['attempts']))
            if result['status'] == 'unit_price_outlier_scan_running':
                result['status'] = ('unit_price_outlier_scan_finished_NOT_global_infeasibility'
                                    if not result['unvisited_outliers'] else 'unit_price_outlier_budget_exhausted_NOT_infeasibility')
            save()
        finally:
            core.close()
    print(result['status'], len(result['branch_records']), len(result['candidates']), len(result['new_cuts']),
          result.get('outcomes'), result['seconds'], flush=True)


def control(output):
    import gurobipy as gp
    reports = {}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        R = np.array([[1, 0], [0, 1]]); slack = np.array([-1, -1])
        core = OutlierCore(env, R, slack, construct(R, slack, [1, 0]), residual_limit=1, required_mass=1)
        try:
            reports['positive'] = core.solve(1, 2, 2)
            reports['negative'] = core.solve(3, 2, 2)
            core.add_rows(np.array([[1, 0]]), np.array([-2]))
            reports['shared_cut'] = core.solve(1, 2, 2)
        finally:
            core.close()
        R = np.array([[2, 1, 0], [-2, 0, 0]]); slack = np.array([-3, 3])
        core = OutlierCore(env, R, slack, construct(R, slack, [.5, 0]), residual_limit=2, required_mass=2)
        try:
            reports['copied_integer'] = core.solve(2, 2, 3)
        finally:
            core.close()
    if (reports['positive'].get('values') != [1] or reports['negative']['status'] != 'exact_zero_core_row_exclusion'
            or reports['shared_cut'].get('LP', {}).get('status') != 3
            or reports['copied_integer'].get('values') != [1, 1] or 'integer' not in reports['copied_integer']):
        raise ValueError('outlier RHS, integer copy, or shared-cut controls failed')
    atomic_json(output, dict(status='warm_outlier_core_positive_negative_integer_copy_and_shared_cut_controls_passed', reports=reports))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('mass', 'six', 'source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--'+name, type=Path, required=name == 'output')
    parser.add_argument('--seconds', type=float, default=150)
    parser.add_argument('--control', action='store_true')
    parser.add_argument('--resume', type=Path)
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        run(args.mass, args.six, args.source, args.kernel, args.saturation, args.cached,
            args.lattice, args.decoder, args.output, args.seconds, args.resume)
