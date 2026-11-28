"""Fast unbounded LP tests for ONE new state on a complete inherited zero chart.

Enumerate affine high-bit phases (constant phase is a state-complement gauge).
On the old zero chart there is one correct new state per old word. Outside
that chart an independently computed integer multiple of the old polynomial
repairs the candidate. This is an exact finite construction, not a claim that
the inherited chart or the enumerated phases are globally necessary.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.probe_dyadic_joint_orbit_lift import geometry, certificate
from scripts.polish_streaming_fixed_leaf import features, common_denominator_candidates, atomic_json


def embed_parent(g):
    c, linear, pairs = _zero_auxiliary_terms(g['parent']['coefficients'], g['old'])
    return tuple(_zero_auxiliary_vector(c, list(linear) + [0]*g['states'], pairs))


def chart_case(parent):
    g = geometry(parent, 1)
    zeros = np.asarray(g['parent_audit']['all_zero_words'], dtype=np.uint64)
    locations = np.searchsorted(g['words'][::2], zeros)
    if not np.array_equal(g['words'][::2][locations], zeros):
        raise AssertionError('parent zeros not in decoded semantic domain')
    words = (zeros[:, None] + (np.arange(2, dtype=np.uint64)[None, :] << g['old'])).reshape(-1)
    _, matrix = features(words, g['core'])
    return g, matrix, g['phase_matrix'][locations], g['carry'][locations]


def restore_parent_penalty(g, bare):
    """Exact minimal nonnegative integer multiplier for the stated gap policy.

Require energy>=1 on EVERY old nonzero word. On old zeros require the actual
semantic gap. The former is stronger than necessary but retains every old
unit witness. Streaming bounds keep memory independent of the full cube.
    """
    if any(type(v) is not int for v in bare) or sum(map(abs, bare)) >= 2**48:
        raise ValueError('safe integer polynomial required')
    parent_q = embed_parent(g)
    weight = 0
    for start in range(0, 1 << g['core'], 1024):
        _, matrix = features(np.arange(start, min(start+1024, 1 << g['core']), dtype=np.uint64), g['core'])
        p = matrix.astype(np.int64) @ np.asarray(parent_q, dtype=np.int64)
        e = matrix.astype(np.int64) @ np.asarray(bare, dtype=np.int64)
        if np.any(p < 0):
            raise AssertionError('inherited penalty is not nonnegative')
        outside = p > 0
        if np.any(outside):
            # ceil((1-e)/p) == (p-e)//p, with signed exact division.
            weight = max(weight, int(np.max((p[outside]-e[outside])//p[outside])))
    result = tuple(a + weight*b for a, b in zip(bare, parent_q))
    if sum(map(abs, result)) >= 2**50:
        raise ValueError('restored integer polynomial exceeds audit safety limit')
    return result, weight


def phase_masks(old):
    """All affine phases except the redundant constant complement, cheap first."""
    for size in range(old+1):
        for chosen in itertools.combinations(range(old), size):
            yield sum(1 << i for i in chosen)


def run(parent, output, seconds=60, maximum_phases=512):
    import gurobipy as gp
    if not 1 <= seconds <= 120 or not 1 <= maximum_phases <= 4096:
        raise ValueError('finite wall/phase bounds required')
    started = time.monotonic(); deadline = started + seconds
    g, matrix, affine, carry = chart_case(parent)
    if g['core'] > 14:
        raise ValueError('one-state conditional oracle is limited to14 core bits')
    best = None; stages = []; tested = 0; seen = set(); exhausted = True
    counts = {}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for mask in phase_masks(g['old']):
            if tested >= maximum_phases or deadline-time.monotonic() < .1:
                exhausted = False; break
            phase = (0, *tuple((mask >> i) & 1 for i in range(g['old'])))
            residual = (carry + affine.astype(np.int64) @ np.asarray(phase)) % 2
            key = np.packbits(residual, bitorder='little').tobytes()
            if key in seen:
                continue
            seen.add(key); tested += 1
            required = (np.tile((0, 1), len(carry)) != np.repeat(residual, 2)).astype(float)
            selected = 2*np.arange(len(carry)) + residual
            with gp.Model('one_state_inherited_chart_LP', env=env) as model:
                model.Params.Threads=1; model.Params.Method=1
                model.Params.SoftMemLimit=1; model.Params.FeasibilityTol=1e-9
                model.Params.TimeLimit=min(1, deadline-time.monotonic())
                q=model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, required)
                model.addMConstr(matrix[selected].astype(float), q, gp.GRB.EQUAL, np.zeros(len(selected)))
                model.setObjective(0); model.optimize()
                status=int(model.Status); counts[str(status)]=counts.get(str(status), 0)+1
                if not model.SolCount:
                    continue
                stage=dict(phase=phase, numeric_status=status, integer_recovered=False)
                for bare in common_denominator_candidates(q.X, matrix[selected], maximum=100000, denominator_limit=128):
                    energy=matrix.astype(np.int64) @ np.asarray(bare, dtype=np.int64)
                    if np.any(energy < required):
                        continue
                    restored, multiplier=restore_parent_penalty(g, bare)
                    try:
                        leaf=certificate(g, phase, restored)
                    except ValueError:
                        continue
                    leaf.update(construction='one_state_complete_parent_chart_with_exact_domain_repair',
                        parent_penalty_multiplier=multiplier, old_parent_complete_zero_chart_retained=True,
                        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
                    stage.update(integer_recovered=True, parent_penalty_multiplier=multiplier, metrics=metrics(leaf))
                    rank=lambda point:(metrics(point)['maxQ'], metrics(point)['nnz'], metrics(point)['L1'])
                    if best is None or rank(leaf) < rank(best):
                        best=leaf
                    break
                stages.append(stage)
                if best is not None:
                    # Feasibility first: stop at a useful seed for later polish.
                    exhausted=False; break
    report=dict(format='cryptoqubo.one-state-chart-lift.v1',
        status='verified_finite_lift' if best else 'no_verified_incumbent',
        parent_modulus=parent['modulus'], modulus=2*parent['modulus'],
        variables=g['core']+1, correction_state_bits=1, auxiliary_bits=0,
        inherited_zero_words=len(carry), phases_tested=tested,
        phase_masks_total=1 << g['old'], completed_all_affine_phase_masks=exhausted,
        numeric_status_counts=counts, positive_stages=stages,
        coefficient_search='unbounded continuous feasibility LP; integer recovery then full cube audit',
        domain_restoration='minimal integer parent multiplier enforcing gap1 on all old nonzero words',
        numeric_infeasibility_is_not_an_exact_exported_certificate=True,
        scope='fixed inherited complete zero chart; one state; affine high-bit phases; not general leaf infeasibility',
        uniform_linear_recurrence_proved=False, global_infeasibility_proved=False,
        public_catalog_mutated=False, seconds=time.monotonic()-started)
    if best is not None:
        report['best_certificate']=best
    atomic_json(output, report)
    print({k:report[k] for k in ('status','modulus','variables','phases_tested','seconds')}, flush=True)
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent', type=int, default=256)
    p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--maximum-phases', type=int, default=512)
    p.add_argument('--output', type=Path, required=True)
    a=p.parse_args(); run(compile_shared_inverse_leaf(a.parent), a.output, a.seconds, a.maximum_phases)
