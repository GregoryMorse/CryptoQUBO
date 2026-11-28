"""Reuse integer seeds before another cold MIP: semantic cuts and scalar repairs."""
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
from compiler.native_inverse_decoder import thresholds
from compiler.semantic_quadratic_oracle import classify, query
from scripts.polish_streaming_fixed_leaf import features, atomic_json
from scripts.synthesize_native_zero_basis import nearby_words, near_energies


def run(kernel, decoder, semantic, recovery, parent, lattice, output, seconds=120):
    import gurobipy as gp
    began = time.monotonic()
    paths = dict(kernel=kernel, decoder=decoder, semantic=semantic,
                 recovery=recovery, parent=parent, lattice=lattice)
    hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}
    k, d, m, r, p, l = (json.loads(paths[name].read_text()) for name in paths)
    if (output.exists() or not 30 <= seconds <= 180
            or any(v['kernel_sha256'] != hashes['kernel'] for v in (d, m))
            or l['source_sha256']['kernel'] != hashes['kernel']
            or l['source_sha256']['recovery'] != hashes['recovery']
            or l['source_sha256']['decoder'] != hashes['decoder']
            or r['source_sha256']['kernel'] != hashes['kernel']
            or p['proof_sha256'] != d['source_reference_sha256']):
        raise ValueError('fresh source-bound native semantic pool required')
    n = 40
    zeros = k['complete_good_zero_words']
    known = set(l['known_words'])
    for row in r['records']:
        if row.get('radius_three_witness'):
            known.add(row['radius_three_witness']['word'])
    P = np.asarray(p['parent_coefficients'], dtype=np.int64)
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    if np.any(Z @ P):
        raise ValueError('parent adjustment changes completeness zeros')
    W, _ = nearby_words(zeros, n)
    R = np.empty(W.size, dtype=np.int8)
    for start in range(0, W.size, 32768):
        R[start:start + 32768] = thresholds(W.flat[start:start + 32768], d['decoder'], n)
    R = R.reshape(W.shape)
    parent_energies = near_energies(P, n, zeros)
    source_rows = []
    for index, row in enumerate(r['records']):
        if not row.get('coefficients'):
            continue
        q = np.asarray(row['coefficients'], dtype=np.int64)
        if np.any(Z @ q) or np.max(np.abs(q)) > 64:
            continue
        E = near_energies(q, n, zeros)
        if np.any(E < R):
            continue
        source_rows.append((index, q, E))
    result = dict(format='cryptoqubo.arithmetic-integer-seed-pool.v1',
                  status='semantic_integer_pool_running', source_sha256=hashes,
                  core_variables=n, semantic_base_seeds=len(source_rows), records=[],
                  inherited_known_words=sorted(known),
                  global_feasibility_NOT_proved=True, catalog_mutated=False)
    candidates = []
    seen = set()
    for index, q, E in source_rows:
        for multiplier in range(4):
            candidate = q + multiplier * P
            norm = int(np.max(np.abs(candidate)))
            key = tuple(map(int, candidate))
            if norm > 128 or key in seen or np.any(E + multiplier * parent_energies < R):
                continue
            seen.add(key)
            candidates.append((norm, int(np.abs(candidate).sum()), index, multiplier, candidate))
    candidates.sort(key=lambda item: item[:4])
    result['unique_finite_R2_candidates_before_global_cuts'] = len(candidates)

    def save():
        result.update(seconds=time.monotonic() - began, known_words=sorted(known),
                      known_thresholds=thresholds(sorted(known), d['decoder'], n).tolist())
        atomic_json(output, result)

    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for norm, _, index, multiplier, candidate in candidates:
            remaining = seconds - (time.monotonic() - began)
            if remaining < 1:
                break
            ordered = sorted(known)
            _, F = features(ordered, n)
            energies = F.astype(np.int64) @ candidate
            rhs = thresholds(ordered, d['decoder'], n)
            record = dict(source_record_index=index, parent_multiplier=multiplier, maxQ=norm,
                          coefficients=candidate.tolist(), complete_semantic_radius_two_exact=True)
            result['records'].append(record)
            bad = np.flatnonzero(energies < rhs)
            if len(bad):
                word = ordered[int(bad[np.argmin(energies[bad] - rhs[bad])])]
                record['already_known_rejection'] = classify(candidate, word, n, d['decoder'])
                save()
                continue
            response = query(env, candidate, n, d['decoder'], zeros, seconds=min(6, remaining))
            record['whole_cube_oracle'] = response
            witness = response.get('counterexample')
            if witness is not None:
                if witness['word'] in known or not witness['semantic_failure']:
                    raise ValueError('pool oracle returned a non-fresh exact violation')
                known.add(witness['word'])
            else:
                record['survived_bounded_oracle_NOT_a_certificate'] = True
            save()
    result['status'] = 'semantic_integer_pool_screened_NOT_global_proof'
    save()
    print(result['status'], len(result['records']), len(known), result['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('kernel', 'decoder', 'semantic', 'recovery', 'parent', 'lattice', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=120)
    args = parser.parse_args()
    run(args.kernel, args.decoder, args.semantic, args.recovery, args.parent,
        args.lattice, args.output, args.seconds)
