"""Replay verified-coordinate relaxations with direct integer deficit repair."""

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.active_margin_integer_walk import repair_walk
from compiler.active_margin_lattice_rounding import candidates
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.admit_real_coordinate_gains import audit
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import (
    atomic_json, features, physical_score, side_residues, thresholds,
)
from scripts.polish_upper_prime_zerofield import centered_rows, centered_witnesses, legacy_seed
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel, reduce_basis


def run(path, output, seconds, *, descend=1):
    if output.exists() or not 8 <= seconds <= 100 or not 1 <= descend <= 60:
        raise ValueError('fresh bounded output required')
    data = json.loads(path.read_bytes())
    epoch = sha(DEFAULT_MODULAR_CACHE)
    m = data['modulus']
    if (data['status'] != 'bounded_centered_polish_complete'
            or data['legacy_catalog_sha256'] != epoch or m not in (67, 73, 79)):
        raise ValueError('matching archived full-cube real relaxation required')
    source = legacy_seed(m, load_modular_cache()[m,1,False])
    if inverse_leaf_fingerprint(source) != data['source_fingerprint']:
        raise ValueError('archived relaxation has a different decoder')
    n = source['variables']
    original = tuple(source['coefficients'])
    score = physical_score(original)
    cap = score[0]-1
    left = side_residues(source['left_weights'][:n//2], m)
    right = side_residues(source['right_weights'][n//2:], m)
    _, zeros = features(centered_witnesses(source), n)
    eq = np.vstack((zeros, centered_rows(n)))
    basis, proof = full_smooth_kernel(eq)
    basis, reduction = reduce_basis(basis)
    oracle = GrayHalfCubeOracle(dict(source, width=n))
    active = {int(w) for w in data['verified_real_relaxation_active_words']}
    real = data['verified_real_relaxation_coefficients']
    deadline = time.monotonic() + seconds
    full = (1 << n)-1
    report = dict(status='running', modulus=m, legacy_catalog_sha256=epoch,
        source_fingerprint=data['source_fingerprint'], before_score=score, attempts=[],
        lattice_dimension=len(basis), full_lattice=proof['congruence'], reduction=reduction)
    atomic_json(output, report)

    def rows():
        w = sorted(active)
        return features(w, n)[1].astype(np.int64), thresholds(w, left, right, n//2, m, 1)

    F, rhs = rows()
    # The incumbent may exceed the new cap by only one term. A repair from
    # that side of the feasible cone is often much closer than any rounded
    # point on the path toward the minimum-cap relaxation.
    near = []
    for q in candidates(basis, original, real, F, rhs):
        v = np.asarray(q, dtype=np.int64)
        loss = np.maximum(rhs-F@v, 0).sum()+np.maximum(np.abs(v[:-1])-cap,0).sum()
        near.append((int(loss), physical_score(q), q))
    chosen = None
    prior = None
    incumbent_deficit = sum(max(abs(v)-cap, 0) for v in original[:-1])
    near = [(incumbent_deficit, score, original), *sorted(near)[:7]]
    for i, (rank, _, seed) in enumerate(near):
        if time.monotonic() >= deadline:
            break
        if prior is not None and i % 2:
            seed = prior
        bad, _ = oracle.scan(seed, exact=True, deadline=deadline)
        if bad is None: break
        active.update(min(w, w^full) for w in bad)
        F, rhs = rows()
        point, visit = repair_walk(seed, basis, F, rhs, cap, deadline=min(
            deadline, time.monotonic()+max(2, seconds*.19)), seed=i, steps=36)
        if np.any(eq@np.asarray(point, dtype=np.int64)):
            raise AssertionError('repair lost the exact zero chart')
        check, exact = oracle.scan(point, exact=True, deadline=deadline)
        row = dict(seed_rank=rank, active_rows=len(active), **visit,
                   final_score=physical_score(point), scan=exact['status'])
        report['attempts'].append(row)
        if check is None: break
        if not check and physical_score(point)[0] <= cap:
            child = dict(source, coefficients=point, construction_type='exact_integer_deficit_descent')
            chosen = child
            break
        active.update(min(w,w^full) for w in check)
        prior = point
        atomic_json(output, report)
    report['descent'] = []
    if chosen is not None:
        misses = 0
        for i in range(descend-1):
            if time.monotonic() >= deadline or misses == 4:
                break
            incumbent = chosen['coefficients']
            cap = physical_score(incumbent)[0]-1
            if cap < 1:break
            before = sorted(active)
            F,rhs = rows()
            point, visit = repair_walk(incumbent,basis,F,rhs,cap,
                deadline=min(deadline,time.monotonic()+5),steps=32,
                pair_pivots=12+4*min(misses,3),seed=i+11)
            if np.any(eq @ np.asarray(point,dtype=np.int64)):
                raise AssertionError('descent violated exact zero chart')
            row = dict(target_cap=cap,active_rows=len(before),**visit)
            report['descent'].append(row)
            if visit['final_rank']==(0,0):
                bad, exact = oracle.scan(point,exact=True,early_violations=True,deadline=deadline)
                row['scan']=exact['status']
                if bad is None:break
                if not bad:
                    if physical_score(point)[0]>cap:raise AssertionError('repair overshot cap')
                    chosen['coefficients']=point
                    misses = 0
                    continue
                active.update(min(w,w^full) for w in bad)
            misses += 1
        chosen['verification'], chosen['independent_scalar_audit'] = audit(chosen)
    if sha(DEFAULT_MODULAR_CACHE) != epoch:
        raise ValueError('original catalog epoch changed during replay')
    report.update(status='bounded_integer_walk_complete', verified_candidate=chosen,
                  improved=chosen is not None)
    atomic_json(output,report)
    print('INTEGER_DEFICIT_WALK',m,report['improved'],
          [(r['initial_rank'],r['final_rank']) for r in report['attempts']],flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=45)
    p.add_argument('--descend', type=int, default=1)
    a = p.parse_args()
    run(a.source,a.output,a.seconds,descend=a.descend)
