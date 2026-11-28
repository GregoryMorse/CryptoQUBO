"""Exact short-direction repair on retained arithmetic facets, then separation."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.short_lattice_repair import canonical_directions, native_cap_rows, enumerate_repairs
from compiler.native_inverse_decoder import thresholds
from compiler.semantic_quadratic_oracle import classify, local_query, query
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.synthesize_native_zero_basis import nearby_words, near_energies
from scripts.solve_semantic_native_neighborhood import choose_semantic_rows


def array_hash(value):
    return hashlib.sha256(np.asarray(value, dtype='<i8').tobytes()).hexdigest()


def run(kernel, saturation, cached, lattice, pool, survivor, decoder, output, cap=64, seconds=150):
    began = time.monotonic()
    paths = dict(kernel=kernel, saturation=saturation, cached=cached, lattice=lattice,
                 pool=pool, survivor=survivor, decoder=decoder)
    hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}
    k, s, c, l, p, v, d = (json.loads(paths[name].read_text()) for name in paths)
    if (output.exists() or cap not in (64, 128) or not 30 <= seconds <= 180
            or any(record['kernel_sha256'] != hashes['kernel'] for record in (s, c, d))
            or c['saturation_sha256'] != hashes['saturation']
            or any(l['source_sha256'][name] != hashes[name] for name in ('kernel', 'cached', 'saturation', 'decoder'))
            or p['source_sha256']['lattice'] != hashes['lattice']
            or v['source_pool_sha256'] != hashes['pool']):
        raise ValueError('fresh same-chart certified short-direction sources required')
    n = 40
    zeros = k['complete_good_zero_words']
    q = np.asarray(l['candidates'][0]['coefficients'], dtype=np.int64)
    D = canonical_directions(c['native_basis'], s['full_integer_basis'])
    if D.shape[1] != 821 or len(zeros) != 2048:
        raise ValueError('reviewed native40 chart required')
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    if np.any(Z @ D.T) or np.any(Z @ q) or np.any(thresholds(zeros, d['decoder'], n)):
        raise ValueError('directions or base change completeness zeros')
    known = set(p['known_words'])
    for case in v['cases']:
        witness = case.get('radius_three', {}).get('counterexample')
        if witness:
            known.add(witness['word'])
    words = sorted(known)
    _, F = features(words, n)
    F = F.astype(np.int64)
    rhs = thresholds(words, d['decoder'], n)
    if int(np.max(np.abs(D))) * D.shape[1] >= 2**60:
        raise ValueError('exact facet-product envelope exceeded')
    G = F @ D.T
    cap_rows, cap_slack = native_cap_rows(D, q, cap)
    rows = np.vstack((G, cap_rows))
    slack = np.r_[F @ q - rhs, cap_slack]
    result = dict(format='cryptoqubo.short-semantic-lattice-repairs.v1',
                  status='short_lattice_facet_enumeration', source_sha256=hashes,
                  entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  core_variables=n, base_coefficients=q.tolist(), coefficient_cap=cap,
                  constant_deliberately_NOT_capped=True, direction_count=len(D),
                  direction_origins=['cached energy-reduced full basis', 'original saturated full basis'],
                  directions_sha256=array_hash(D), rows_sha256=array_hash(rows), slack_sha256=array_hash(slack),
                  initial_known_words=words, initial_known_thresholds=rhs.tolist(),
                  required_completeness_zeros=zeros, matrix_setup_seconds=time.monotonic() - began,
                  finite_family_only='At most two signed unit directions from the explicit canonical union; NOT arbitrary lattice coordinates.',
                  candidates=[], global_feasibility_NOT_proved=True, catalog_mutated=False)

    def save():
        result.update(seconds=time.monotonic() - began, known_words=sorted(known),
                      known_thresholds=thresholds(sorted(known), d['decoder'], n).tolist())
        atomic_json(output, result)

    save()
    enumeration = enumerate_repairs(rows, slack, seconds=min(60, max(.01, seconds - result['matrix_setup_seconds'] - 3)))
    result['enumeration'] = enumeration
    save()
    moves = ([[]] if enumeration['zero_move_feasible'] else [])
    moves += [[i] for i in enumeration['single_repairs']] + enumeration['pair_repairs']
    ranked = []
    seen = set()
    for selection in moves:
        candidate = q.copy()
        for index in selection:
            candidate += D[index % len(D)] * (1 if index < len(D) else -1)
        key = tuple(map(int, candidate))
        if key in seen:
            continue
        seen.add(key)
        ranked.append((int(np.max(np.abs(candidate[:-1]))), int(np.count_nonzero(candidate[:-1])),
                       int(np.abs(candidate[:-1]).sum()), selection, candidate))
    ranked.sort(key=lambda item: item[:3])
    result['distinct_finite_repair_points'] = len(ranked)
    if not ranked:
        result['status'] = ('no_one_or_two_unit_direction_repair_on_retained_facets'
                            if enumeration['complete'] else 'short_direction_scan_unresolved')
        save()
        print(result['status'], len(D), enumeration['complete'], result['seconds'], flush=True)
        return
    W, _ = nearby_words(zeros, n)
    R = np.empty(W.size, dtype=np.int8)
    for start in range(0, W.size, 32768):
        R[start:start + 32768] = thresholds(W.flat[start:start + 32768], d['decoder'], n)
    R = R.reshape(W.shape)
    env = None
    try:
        for norm, nnz, l1, selection, candidate in ranked[:32]:
            if time.monotonic() - began >= seconds - 2:
                break
            if norm > cap or np.any(Z @ candidate) or np.any(F @ candidate < rhs):
                raise ValueError('finite bitset repair failed exact native replay')
            record = dict(moves=selection, coefficients=candidate.tolist(), maxQ=norm,
                          nnz=nnz, L1=l1, constant=int(candidate[-1]))
            result['candidates'].append(record)
            fresh = sorted(known - set(words))
            if fresh:
                _, A = features(fresh, n)
                E = A.astype(np.int64) @ candidate
                bounds = thresholds(fresh, d['decoder'], n)
                bad = np.flatnonzero(E < bounds)
                if len(bad):
                    record['newly_known_rejection'] = classify(candidate, fresh[int(bad[0])], n, d['decoder'])
                    save()
                    continue
            E = near_energies(candidate, n, zeros)
            if np.any(E < R):
                selected = choose_semantic_rows(W, E, R, known, maximum=128)
                if not selected:
                    raise ValueError('R2 repair failure produced no fresh cut')
                record['radius_two_counterexamples'] = [classify(candidate, word, n, d['decoder']) for word in selected]
                if any(not item['semantic_failure'] for item in record['radius_two_counterexamples']):
                    raise ValueError('new R2 cut failed literal replay')
                known.update(selected)
                save()
                continue
            record['complete_semantic_radius_two_exact'] = True
            shell = local_query(candidate, n, d['decoder'], zeros, radius=3, seconds=5)
            record['semantic_radius_three_probe'] = shell
            if shell.get('counterexample'):
                known.add(shell['counterexample']['word'])
                save()
                continue
            remaining = seconds - (time.monotonic() - began)
            if remaining < .1:
                break
            if env is None:
                import gurobipy as gp
                env = gp.Env(empty=True)
                env.setParam('OutputFlag', 0)
                env.setParam('ThreadLimit', 1)
                env.start()
            response = query(env, candidate, n, d['decoder'], zeros, seconds=min(6, remaining))
            record['whole_cube_oracle'] = response
            if response.get('counterexample'):
                known.add(response['counterexample']['word'])
            else:
                record['survived_bounded_query_NOT_a_certificate'] = True
            save()
    finally:
        if env is not None:
            env.dispose()
    result['status'] = 'short_direction_candidates_screened_REQUIRES_global_certificate'
    save()
    print(result['status'], len(ranked), len(result['candidates']), result['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('kernel', 'saturation', 'cached', 'lattice', 'pool', 'survivor', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--cap', type=int, default=64)
    parser.add_argument('--seconds', type=float, default=150)
    args = parser.parse_args()
    run(args.kernel, args.saturation, args.cached, args.lattice, args.pool,
        args.survivor, args.decoder, args.output, args.cap, args.seconds)
