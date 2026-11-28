"""Full-lattice integer CEGAR with arithmetic labels and whole-cube witnesses.

Reuses a certified complete integer zero lattice and an already feasible
finite integer seed. Coefficient caps imply exact full coordinate bounds;
this is NOT a tiny local-coordinate-box search. Neither solver status nor
surviving the bounded oracle is an independent global certificate.
"""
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
from compiler.verified_integer_coordinates import inverse_numerator, cap_bounds, exact_coordinates
from compiler.native_inverse_decoder import thresholds
from compiler.semantic_quadratic_oracle import query, classify, local_query
from scripts.round_verified_native_lp_in_cached_metric import replay_cached_metric
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.synthesize_native_zero_basis import nearby_words, near_energies
from scripts.solve_semantic_native_neighborhood import choose_semantic_rows


def search(C, free, U, denominator, zeros, words, decoder, seeds, output,
           *, n=40, cap=64, seconds=160, metadata=None, extra_words=(), native_l1=False):
    import gurobipy as gp
    began = time.monotonic()
    deadline = began + seconds
    bounds = cap_bounds(U, denominator, cap)
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    if np.any(Z @ C.T) or np.any(thresholds(zeros, decoder, n)):
        raise ValueError('lattice or decoder changed required coverage zeros')
    W, _ = nearby_words(zeros, n)
    R = np.empty(W.size, dtype=np.int8)
    for start in range(0, W.size, 32768):
        R[start:start + 32768] = thresholds(W.flat[start:start + 32768], decoder, n)
    R = R.reshape(W.shape)
    known = set(map(int, words)) - set(zeros)
    ordered = sorted(known)
    _, F = features(ordered, n)
    F = F.astype(np.int64)
    rhs = thresholds(ordered, decoder, n)
    verified = []
    for seed in seeds:
        q = np.asarray(seed, dtype=np.int64)
        if (q.shape != (C.shape[1],) or np.max(np.abs(q)) > cap
                or np.any(Z @ q) or np.any(F @ q < rhs)
                or np.any(near_energies(q, n, zeros) < R)):
            continue
        z = exact_coordinates(q, C, free, U, denominator)
        if np.any(np.abs(z) > bounds):
            raise ValueError('exact cap-derived coordinate bounds exclude a native point')
        verified.append((int(np.max(np.abs(q))), int(np.abs(q).sum()), q, z))
    if not verified:
        raise ValueError('existing exact integer finite/R2 feasibility seed required')
    verified.sort(key=lambda item: item[:2])
    seed_q, seed_z = verified[0][2:]
    prefix_known = sorted(known)
    known.update(map(int, extra_words))
    if known & set(zeros):
        raise ValueError('extra cuts duplicate a required zero')
    result = dict(format='cryptoqubo.full-integer-lattice-semantic-CEGAR.v1',
                  status='semantic_lattice_integer_search_running', core_variables=n,
                  coefficient_cap_including_constant=cap, integer_variables=len(C),
                  native_continuous_coefficients=C.shape[1],
                  coordinate_bounds=bounds.tolist(), restricted_local_coordinate_box=False,
                  already_exact_feasible_integer_seed_count=len(verified),
                  first_seed_maxQ=int(np.max(np.abs(seed_q))),
                  prior_prefix_exact_integer_feasibility_known=True,
                  inherited_prefix_words=prefix_known, extra_semantic_rows=len(known) - len(prefix_known),
                  native_L1_proximity_objective=native_l1,
                  complete_good_zero_words=list(zeros), trace=[], candidates=[],
                  threshold_rule='selected zeros exactly0; all other valid words >=0; invalid words >=1',
                  semantic_global_certificate_NOT_proved=True, catalog_mutated=False)
    if metadata:
        result.update(metadata)

    def save():
        ordered = sorted(known)
        result.update(seconds=time.monotonic() - began, known_words=ordered,
                      known_thresholds=thresholds(ordered, decoder, n).tolist())
        atomic_json(output, result)

    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 2)
        env.start()
        with gp.Model('full_integer_zero_lattice_arithmetic_repair', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 2
            model.Params.SoftMemLimit = 3
            model.Params.MIPFocus = 1
            model.Params.Heuristics = .5
            model.Params.SolutionLimit = 1
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            z = model.addMVar(len(C), vtype=gp.GRB.CONTINUOUS if extra_words else gp.GRB.INTEGER,
                             lb=-bounds, ub=bounds)
            q = model.addMVar(C.shape[1], lb=-cap, ub=cap)
            model.addConstr(sparse.csr_matrix(C.T) @ z == q)
            model.setObjective(0)
            active = set()

            def add(new):
                fresh = sorted(set(map(int, new)) - active)
                if not fresh:
                    return
                _, A = features(fresh, n)
                model.addMConstr(sparse.csr_matrix(A), q, gp.GRB.GREATER_EQUAL,
                                 thresholds(fresh, decoder, n))
                active.update(fresh)
                known.update(fresh)

            add(known)
            model.update()
            if extra_words:
                model.Params.TimeLimit = min(30, max(.01, deadline - time.monotonic() - 3))
                model.optimize()
                result['new_cut_LP_filter'] = dict(solver_status=int(model.Status),
                    solutions=int(model.SolCount), seconds=float(model.Runtime), numeric_status_NOT_external_proof=True)
                if not model.SolCount:
                    result['status'] = 'new_semantic_cut_LP_unresolved_OR_numeric_negative_NOT_proof'
                    save()
                    return result
                lp = np.asarray(q.X)
                ordered = sorted(active)
                _, A = features(ordered, n)
                if np.any(A.astype(np.int64) @ lp < thresholds(ordered, decoder, n) - 1e-6) or np.max(np.abs(Z @ lp)) > 1e-6:
                    raise ValueError('new-cut continuous filter failed finite primal replay')
                result['new_cut_LP_filter']['finite_primal_checked'] = True
                z.VType = gp.GRB.INTEGER
            if native_l1:
                distance = model.addMVar(C.shape[1], lb=0, ub=2 * cap)
                model.addConstr(distance >= q - seed_q)
                model.addConstr(distance >= seed_q - q)
                model.setObjective(distance.sum())
            q.Start = seed_q
            z.Start = seed_z
            for iteration in range(64):
                remaining = deadline - time.monotonic()
                if remaining < 4:
                    break
                model.Params.TimeLimit = min(25, remaining - 3)
                model.optimize()
                row = dict(iteration=iteration, solver_status=int(model.Status),
                           solutions=int(model.SolCount), seconds=float(model.Runtime),
                           nodes=float(model.NodeCount), known_rows=len(active))
                result['trace'].append(row)
                if not model.SolCount:
                    result['status'] = 'semantic_lattice_integer_unresolved_OR_numeric_negative_NOT_proof'
                    save()
                    break
                coordinates = np.rint(z.X).astype(np.int64)
                candidate = coordinates @ C
                if np.max(np.abs(np.asarray(q.X) - candidate)) > 1e-5:
                    raise ValueError('integer lattice solution differs from native coefficients')
                if (np.max(np.abs(candidate)) > cap or np.any(Z @ candidate)
                        or np.any(np.abs(coordinates) > bounds)):
                    raise ValueError('integer candidate failed exact cap/zero envelope')
                ordered = sorted(active)
                _, A = features(ordered, n)
                if np.any(A.astype(np.int64) @ candidate < thresholds(ordered, decoder, n)):
                    raise ValueError('integer candidate violates retained arithmetic thresholds')
                record = dict(coefficients=candidate.tolist(), basis_coordinates=coordinates.tolist(),
                              maxQ=int(np.max(np.abs(candidate))), all_retained_thresholds_exact=True)
                result['candidates'].append(record)
                E = near_energies(candidate, n, zeros)
                if np.any(E < R):
                    fresh = choose_semantic_rows(W, E, R, active, maximum=256)
                    witnesses = [classify(candidate, word, n, decoder) for word in fresh]
                    if not fresh or any(not item['semantic_failure'] for item in witnesses):
                        raise ValueError('local semantic cut failed literal replay')
                    record['radius_two_counterexamples'] = witnesses
                    add(fresh)
                    q.Start = candidate
                    z.Start = coordinates
                    save()
                    continue
                record['complete_semantic_radius_two_exact'] = True
                shell = local_query(candidate, n, decoder, zeros, radius=3,
                                    seconds=min(5, max(.01, deadline - time.monotonic())))
                record['semantic_radius_three_probe'] = shell
                if shell.get('counterexample'):
                    witness = shell['counterexample']
                    if witness['word'] in active:
                        raise ValueError('Hamming-shell cut already active')
                    add([witness['word']])
                    q.Start = candidate
                    z.Start = coordinates
                    save()
                    continue
                remaining = deadline - time.monotonic()
                if remaining < .1:
                    save()
                    break
                global_query = query(env, candidate, n, decoder, zeros, seconds=min(8, remaining))
                record['whole_cube_oracle'] = global_query
                witness = global_query.get('counterexample')
                if witness is None:
                    result.update(status='semantic_integer_survived_bounded_whole_cube_query_REQUIRES_certificate',
                                  coefficients=candidate.tolist(), maxQ=record['maxQ'])
                    save()
                    break
                if witness['word'] in active or not witness['semantic_failure']:
                    raise ValueError('whole-cube oracle returned a non-fresh or non-failing cut')
                add([witness['word']])
                q.Start = candidate
                z.Start = coordinates
                save()
    if result['status'] == 'semantic_lattice_integer_search_running':
        result['status'] = 'semantic_lattice_integer_budget_unresolved_NOT_infeasible'
    save()
    return result


def run(kernel, saturation, audit, cached, decoder, semantic, recovery, output, seconds=160,
        extra_pool=None, survivor=None, native_l1=False):
    paths = dict(kernel=kernel, saturation=saturation, audit=audit, cached=cached,
                 decoder=decoder, semantic=semantic, recovery=recovery)
    if output.exists() or not 30 <= seconds <= 180:
        raise ValueError('fresh bounded full-lattice semantic attempt required')
    hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}
    k, s, a, c, d, m, r = (json.loads(paths[name].read_text()) for name in paths)
    if (k['core_variables'] != 40 or a['status'] != 'native_full_integer_lattice_saturation_independently_proved'
            or a['source_saturation_sha256'] != hashes['saturation']
            or any(source['kernel_sha256'] != hashes['kernel'] for source in (s, c, d, m))
            or c['saturation_sha256'] != hashes['saturation']
            or m['source_decoder_sha256'] != hashes['decoder']
            or r['source_sha256']['kernel'] != hashes['kernel']
            or m['format'] != 'cryptoqubo.arithmetic-labelled-native-neighborhood.v1'):
        raise ValueError('certified full-lattice arithmetic-labelled sources required')
    zeros = k['complete_good_zero_words']
    if (d['required_core_zero_words'] != zeros or m['complete_good_zero_words'] != zeros
            or not np.array_equal(thresholds(m['known_words'], d['decoder'], 40), m['known_thresholds'])):
        raise ValueError('semantic labels or required representatives changed')
    C = np.asarray(c['native_basis'], dtype=np.int64)
    free = [j for j in range(821) if j not in s['pivot_columns']]
    _, A = features(c['metric_words'], 40)
    proof = replay_cached_metric(s['full_integer_basis'], a['integer_generator_containment_coordinates'],
                                 s['RREF_denominator'], free, C, c['metric_basis'], A, c['metric_weight'])
    U = inverse_numerator(C[:, free], s['RREF_denominator'])
    coordinate_path = output.with_suffix('.coordinates.json')
    if coordinate_path.exists():
        raise ValueError('coordinate certificate must be fresh')
    atomic_json(coordinate_path, dict(source_sha256=hashes, proof=proof, free_columns=free,
                                     denominator=s['RREF_denominator'], inverse_numerator=U.tolist(),
                                     native_cap64_implied_bounds=cap_bounds(U, s['RREF_denominator'], 64).tolist(),
                                     exact_two_sided_inverse_replayed=True))
    seeds = [row['coefficients'] for row in r['records'] if row.get('coefficients')]
    words = set(m['known_words']) | set(k['complete_conditional_wrong_words'])
    extra_words = set()
    extra_hashes = {}
    if extra_pool:
        pool = json.loads(extra_pool.read_text())
        extra_hashes['pool'] = hashlib.sha256(extra_pool.read_bytes()).hexdigest()
        if any(pool['source_sha256'][key] != hashes[key] for key in ('kernel', 'decoder', 'recovery')):
            raise ValueError('extra semantic cuts changed coordinate system')
        extra_words.update(pool['known_words'])
        if survivor:
            probe = json.loads(survivor.read_text())
            if probe['source_pool_sha256'] != extra_hashes['pool']:
                raise ValueError('survivor probe belongs to another seed pool')
            extra_hashes['survivor'] = hashlib.sha256(survivor.read_bytes()).hexdigest()
            for case in probe['cases']:
                witness = case.get('radius_three', {}).get('counterexample')
                if witness:
                    extra_words.add(witness['word'])
    result = search(C, free, U, s['RREF_denominator'], zeros, words, d['decoder'], seeds, output,
                    seconds=seconds, extra_words=extra_words, native_l1=native_l1,
                    metadata=dict(source_sha256=hashes, source_query=k['source_query'], extra_cut_sha256=extra_hashes,
                    solver_entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    coordinate_certificate_sha256=hashlib.sha256(coordinate_path.read_bytes()).hexdigest(),
                    full_lattice_reuse=proof))
    print(result['status'], result.get('maxQ'), len(result['candidates']), result['seconds'], flush=True)


def control(output):
    import gurobipy as gp
    decoder = dict(modulus=16, target=1, left_offset=1, right_offset=1,
                   left_weights=[8, 8, 8], right_weights=[0, 0, 0])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        good = query(env, [1, 1, 1, -2, 0, 0, 0], 3, decoder, [0], seconds=3)
        zero = query(env, [0] * 7, 3, decoder, [0], seconds=3)
        bad = query(env, [1, 1, 1, -3, 0, 0, 0], 3, decoder, [0], seconds=3)
    if (good.get('counterexample') or 3 not in good['allowed_extra_zeros']
            or not zero.get('counterexample', {}).get('semantic_failure')
            or bad.get('counterexample', {}).get('energy') != -1):
        raise ValueError('whole-cube semantic oracle controls failed')
    C = np.c_[np.eye(6, dtype=np.int64), np.zeros(6, dtype=np.int64)]
    result = search(C, list(range(6)), np.eye(6, dtype=np.int64), 1, [0], range(1, 8), decoder,
                    [[1, 1, 1, 0, 0, 0, 0]], output.with_suffix('.point.json'), n=3, cap=4, seconds=15)
    if not result.get('coefficients'):
        raise ValueError('full-lattice finite control did not return its exact integer seed')
    proximity = search(C, list(range(6)), np.eye(6, dtype=np.int64), 1, [0], range(1, 7), decoder,
                       [[1, 1, 1, -1, -1, -1, 0]], output.with_suffix('.proximity.json'),
                       n=3, cap=4, seconds=15, extra_words=(7,), native_l1=True)
    if not proximity.get('coefficients') or not proximity.get('new_cut_LP_filter', {}).get('finite_primal_checked'):
        raise ValueError('LP-first native L1 global-cut repair control failed')
    atomic_json(output, dict(status='full_lattice_arithmetic_master_and_whole_cube_controls_passed',
                             good=good, zero=zero, bad=bad, finite=result, proximity=proximity))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('kernel', 'saturation', 'audit', 'cached', 'decoder', 'semantic', 'recovery', 'output'):
        parser.add_argument('--' + name, type=Path, required=name == 'output')
    parser.add_argument('--seconds', type=float, default=160)
    parser.add_argument('--control', action='store_true')
    parser.add_argument('--native-l1', action='store_true')
    parser.add_argument('--extra-pool', type=Path)
    parser.add_argument('--survivor', type=Path)
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        run(args.kernel, args.saturation, args.audit, args.cached, args.decoder,
            args.semantic, args.recovery, args.output, args.seconds,
            args.extra_pool, args.survivor, args.native_l1)
