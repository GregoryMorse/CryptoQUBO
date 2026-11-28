"""Joint affine high-bit and ANY-separator search for a shared dyadic leaf.

For m=2**r and odd parent decoders X,Y, append t correction coordinates
and ONE free inverse-orbit coordinate u:
    X' = X + m*(delta(z) + sum(s) + u), Y' = Y + m*u.
Here delta is an affine Boolean parity, implemented by adding m to selected
radix weights/offset, not by compiling an XOR circuit. On every decoded-valid
parent word the child predicate is sum(s) == (X*Y-1)/m + delta(z) mod 2.
The energy ignores u. All decoded-valid parent representatives are available;
none are required to lie on the old parent's zero chart. This finite search
is neither an all-width construction nor a global lower-bound experiment.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_inverse_leaf import (
    binary_unit_decoder_ports, compile_shared_inverse_leaf, metrics,
    verify_shared_leaf,
)
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import (
    atomic_json, common_denominator_candidates, features,
)


def small_control():
    return dict(modulus=4, target=1, variables=1, auxiliary_bits=0,
                left_offset=1, right_offset=1, left_weights=(2,),
                right_weights=(2,), coefficients=(0, 0))


def geometry(parent, states=2):
    """Complete semantic master; keep one decoder exactly bounded binary."""
    m = int(parent['modulus']); old = int(parent['variables'])
    if m < 4 or m & (m-1) or parent['target'] != 1:
        raise ValueError('dyadic inverse parent of modulus>=4 required')
    if type(states) is not int or not 0 <= states <= 3 or old + states + 1 > 20:
        raise ValueError('bounded experiment: 0..3 states and <=20 physical bits')
    audit = verify_shared_leaf(parent)
    ports = None
    for side in ('right', 'left'):
        try:
            ports = binary_unit_decoder_ports(parent, side)
            input_side = side
            break
        except ValueError:
            pass
    if ports is None:
        # A repeated or arbitrary radix is still a legitimate inverse leaf;
        # do not silently impose a binary interface on its physical ports.
        input_side = 'right'
    output_side = 'left' if input_side == 'right' else 'right'
    iw = [0] * old
    if ports is None:
        iw = [int(w) % m for w in parent[input_side+'_weights']]
    else:
        for j, index, negative in ports:
            iw[index] = (-(1 << j) if negative else 1 << j) % (2*m)
    ow = np.asarray(parent[output_side+'_weights'], dtype=np.int64) % m
    io = int(parent[input_side+'_offset']) % m
    oo = int(parent[output_side+'_offset']) % m
    if io % 2 != 1 or oo % 2 != 1 or np.any(ow % 2) or any(w%2 for w in iw):
        raise ValueError('this orbit architecture requires always-odd decoders')
    old_words = np.arange(1 << old, dtype=np.uint64)
    old_bits = ((old_words[:, None] >> np.arange(old, dtype=np.uint64)) & 1).astype(np.int8)
    x = oo + old_bits.astype(np.int64) @ ow
    y = io + old_bits.astype(np.int64) @ np.asarray(iw, dtype=np.int64)
    parent_valid = (x*y) % m == 1
    semantic_words = old_words[parent_valid]
    count = len(semantic_words); core = old + states
    if count * (1 << states) > 65536:
        raise ValueError('semantic master exceeds65536rows')
    words = (semantic_words[:, None] +
             (np.arange(1 << states, dtype=np.uint64)[None, :] << old)).reshape(-1)
    bits, matrix = features(words, core)
    if matrix.nbytes > 32 * 2**20:
        raise ValueError('raw semantic feature matrix exceeds32MiB')
    groups = {int(a): np.flatnonzero(np.repeat((x[parent_valid] % m) == a, 1 << states))
              for a in range(1, m, 2)}
    if any(not len(rows) for rows in groups.values()):
        raise AssertionError('parent semantic coverage is incomplete')
    return dict(parent=parent, parent_audit=audit, modulus=m, old=old,
                core=core, states=states, input_side=input_side,
                binary_input_preserved=ports is not None,
                input_offset=io, input_weights=tuple(iw),
                output_offset=oo, output_weights=tuple(map(int, ow)),
                parent_valid=parent_valid, words=words, matrix=matrix,
                phase_matrix=np.column_stack((np.ones(count, dtype=np.int8), old_bits[parent_valid])),
                carry=(((x[parent_valid]*y[parent_valid]-1)//m) % 2).astype(np.int8),
                parent_rows=np.repeat(np.arange(count), 1 << states),
                state_parity=np.asarray([int(w >> np.uint64(old)).bit_count() % 2 for w in words], dtype=np.int8),
                groups=groups)


def child_decoder(g, phase):
    phase = tuple(map(int, phase)); old = g['old']; m = g['modulus']
    if len(phase) != old+1 or any(v not in (0, 1) for v in phase):
        raise ValueError('one Boolean offset phase and one phase per old weight required')
    return dict(modulus=2*m, target=1, variables=g['core']+1, auxiliary_bits=0,
                left_offset=(g['output_offset'] + m*phase[0]) % (2*m),
                left_weights=tuple((w + m*d) % (2*m) for w, d in zip(g['output_weights'], phase[1:])) +
                             (m,)*g['states'] + (m,),
                right_offset=g['input_offset'],
                right_weights=g['input_weights'] + (0,)*g['states'] + (m,),
                interface='two_overlapping_linear_residue_decoders',
                legacy_disjoint_radix_entry=False,
                construction='joint_affine_high_bit_shared_inverse_orbit',
                parent_modulus=m, parent_physical_variables=old,
                correction_state_bits=g['states'], free_inverse_orbit_bits=1,
                affine_high_lift_phase=phase, old_input_decoder_side=g['input_side'],
                binary_input_preserved=g['binary_input_preserved'],
                any_valid_representation_per_unit_group=True,
                old_parent_zero_chart_required=False,
                uniform_linear_recurrence_proved=False, global_minimality_proved=False)


def required_semantic(g, phase):
    residual = (g['carry'] + g['phase_matrix'].astype(np.int64) @ np.asarray(phase)) % 2
    return (g['state_parity'] != residual[g['parent_rows']]).astype(np.int8)


def outside_separation(g, coefficients, deadline=None, exact=False, maximum=256):
    """Only omitted parent-invalid words, independent of high-lift phases."""
    q = np.asarray(coefficients, dtype=np.int64 if exact else float)
    bad_count = 0; worst = []; mask = (1 << g['old'])-1
    for start in range(0, 1 << g['core'], 1024):
        if deadline is not None and time.monotonic() >= deadline:
            raise TimeoutError('global oracle deadline')
        words = np.arange(start, min(start+1024, 1 << g['core']), dtype=np.uint64)
        omitted = ~g['parent_valid'][(words & mask).astype(np.int64)]
        if not np.any(omitted):
            continue
        words = words[omitted]; _, matrix = features(words, g['core'])
        deficit = 1 - matrix @ q
        bad = np.flatnonzero(deficit > (0 if exact else 1e-7)); bad_count += len(bad)
        if len(bad) > maximum:
            bad = bad[np.argpartition(deficit[bad], -maximum)[-maximum:]]
        worst.extend((float(deficit[i]), int(words[i])) for i in bad)
        worst = sorted(worst, reverse=True)[:maximum]
    return worst, int(bad_count)


def certificate(g, phase, q):
    q = tuple(q)
    if any(type(v) is not int for v in q) or sum(map(abs, q)) >= 2**50:
        raise ValueError('safe integer polynomial required')
    energy = g['matrix'].astype(np.int64) @ np.asarray(q, dtype=np.int64)
    if np.any(energy < required_semantic(g, phase)):
        raise ValueError('incorrect semantic state parity')
    if any(not np.any(energy[rows] == 0) for rows in g['groups'].values()):
        raise ValueError('missing parent unit witness')
    if outside_separation(g, q, exact=True)[1]:
        raise ValueError('outside-parent false zero or negative energy')
    leaf = child_decoder(g, phase)
    c, linear, pairs = _zero_auxiliary_terms(q, g['core'])
    leaf['coefficients'] = tuple(_zero_auxiliary_vector(c, list(linear)+[0], pairs))
    leaf['verification'] = verify_shared_leaf(leaf)
    leaf['metrics'] = metrics(leaf)
    if g['binary_input_preserved']:
        binary_unit_decoder_ports(leaf, 'right')
    return leaf


def run(parent, output, states=2, seconds=75, cap=0, joint_only=False):
    import gurobipy as gp
    if not 1 <= seconds <= 120 or not 0 <= cap <= 64:
        raise ValueError('bounded finite campaign required')
    started = time.monotonic(); deadline = started + seconds
    g = geometry(parent, states); matrix = g['matrix'].astype(float)
    report = dict(format='cryptoqubo.dyadic-joint-orbit-lift.v1', status='unresolved',
                  parent_modulus=g['modulus'], modulus=2*g['modulus'],
                  variables=g['core']+1, auxiliary_bits=0, correction_states=states,
                  free_inverse_orbit_bits=1, semantic_rows=len(matrix),
                  binary_input_preserved=g['binary_input_preserved'],
                  parent_old_zero_words=len(g['parent_audit']['all_zero_words']),
                  parent_all_decoded_valid_words=len(g['carry']),
                  unit_groups=len(g['groups']), raw_feature_matrix_bytes=g['matrix'].nbytes,
                  coefficient_variables=matrix.shape[1], affine_phase_bits=g['old']+1,
                  coefficient_envelope=cap or None, stages=[],
                  joint_only=joint_only,
                  public_catalog_mutated=False, global_infeasibility_proved=False,
                  uniform_recurrence_proved=False,
                  scope='all affine high lifts of fixed shared parent decoders; energy invariant under one free high-bit orbit; ANY decoded-valid parent representative')
    best = None

    def optimize(model, q, stage, limit):
        stop = min(deadline, time.monotonic()+limit); seen = set(); rounds = []
        for _ in range(32):
            if stop-time.monotonic() <= .05:
                break
            model.Params.TimeLimit = stop-time.monotonic(); model.optimize()
            if not model.SolCount:
                break
            try:
                violations, count = outside_separation(g, q.X, deadline=stop)
            except TimeoutError:
                stage['oracle_timeout'] = True
                break
            row = dict(parent_invalid_violations=count, new_cuts=0)
            if not count:
                stage['numeric_complete_cube_separated'] = True; rounds.append(row)
                break
            fresh = [word for _, word in violations if word not in seen]
            if not fresh:
                row['repeated_numeric_violations'] = True; rounds.append(row)
                break
            _, cuts = features(np.asarray(fresh, dtype=np.uint64), g['core'])
            model.addMConstr(cuts.astype(float), q, gp.GRB.GREATER_EQUAL, np.ones(len(fresh)))
            seen.update(fresh); row['new_cuts'] = len(fresh); rounds.append(row)
        stage.update(numeric_status=int(model.Status), solutions=int(model.SolCount),
                     seconds=float(model.Runtime), separation_rounds=rounds)
        return stage.get('numeric_complete_cube_separated', False)

    def accept(values, phase, selected):
        nonlocal best
        for q in common_denominator_candidates(values, g['matrix'][selected],
                                                maximum=100000, denominator_limit=512):
            try:
                leaf = certificate(g, phase, q)
            except ValueError:
                continue
            best = leaf
            return True
        return False

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        # Fast unbounded LP checks first. They are fixed-face tests, not ANY
        # infeasibility proofs. Phase choices here do NOT restrict the master.
        for phase_name, phase in (() if joint_only else
                                 (('zero', (0,)*(g['old']+1)),
                                  ('complement', (1,)*(g['old']+1)))):
            rhs = required_semantic(g, phase)
            if any(not np.any(rhs[rows] == 0) for rows in g['groups'].values()):
                report['stages'].append(dict(name='fixed_phase_arithmetic_coverage',
                                            phase=phase_name, complete=False))
                continue
            for ordering in ('all_valid', 'first'):
                if deadline-time.monotonic() < 1 or best is not None:
                    break
                selected = (np.flatnonzero(rhs == 0) if ordering == 'all_valid' else
                            np.asarray([rows[np.flatnonzero(rhs[rows] == 0)[0]] for rows in g['groups'].values()]))
                with gp.Model('orbit_unbounded_face_LP', env=env) as model:
                    model.Params.Threads=1; model.Params.Method=1; model.Params.SoftMemLimit=2
                    model.Params.FeasibilityTol=1e-9
                    q=model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
                    model.addMConstr(matrix, q, gp.GRB.GREATER_EQUAL, rhs.astype(float))
                    model.addMConstr(matrix[selected], q, gp.GRB.EQUAL, np.zeros(len(selected)))
                    stage=dict(name='unbounded_face_LP', phase=phase_name, zero_face=ordering,
                               restricted_face_only=True)
                    separated=optimize(model, q, stage, 3)
                    if model.SolCount and separated:
                        stage['integer_certificate_recovered']=accept(q.X, phase, selected)
                    report['stages'].append(stage)
        if best is None and deadline-time.monotonic() > 1:
            with gp.Model('joint_affine_phase_ANY_orbit', env=env) as model:
                model.Params.Threads=1; model.Params.SoftMemLimit=2
                model.Params.MIPFocus=1
                model.Params.FeasibilityTol=1e-9; model.Params.IntFeasTol=1e-9
                q=model.addMVar(matrix.shape[1], lb=-cap if cap else -gp.GRB.INFINITY,
                               ub=cap if cap else gp.GRB.INFINITY)
                delta=model.addMVar(g['old']+1, vtype=gp.GRB.BINARY)
                residual=model.addMVar(len(g['carry']), vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(g['carry']), vtype=gp.GRB.INTEGER,
                                  lb=0, ub=(g['old']+2)//2)
                model.addConstr(g['phase_matrix'].astype(float) @ delta + g['carry'] == residual + 2*wrap)
                signs=1-2*g['state_parity'].astype(float)
                model.addConstr(matrix @ q >= signs*residual[g['parent_rows']] + g['state_parity'])
                chosen=model.addMVar(len(matrix), vtype=gp.GRB.BINARY)
                # Explicit parity propagation is redundant but strengthens
                # the relaxation of the unbounded native zero indicators.
                model.addConstr(chosen <= (1-g['state_parity'])-
                                signs*residual[g['parent_rows']])
                if cap:
                    model.addConstr(matrix @ q <= cap*matrix.sum(axis=1)*(1-chosen))
                else:
                    model.Params.PreSOS1BigM=0
                    scalar_q=q.tolist()
                    for row in range(len(matrix)):
                        model.addGenConstrIndicator(chosen[row].item(), True,
                            gp.LinExpr(matrix[row].tolist(), scalar_q), gp.GRB.EQUAL, 0)
                for rows in g['groups'].values():
                    # Exactly one SELECTED witness loses no possible QUBO:
                    # additional actual zero energies are still permitted.
                    model.addConstr(chosen[rows].sum() == 1)
                for index in range(g['old'], g['core']-1):
                    # Correction ports have identical decoder weights.
                    model.addConstr(q[index] <= q[index+1])
                model.setObjective(0)
                stage=dict(name='joint_affine_phase_ANY', coefficient_envelope=cap or None,
                           phase_enumeration_avoided=True, exact_UNSAT_certificate_exported=False)
                separated=optimize(model, q, stage, deadline-time.monotonic())
                if model.SolCount and separated:
                    phase=tuple(map(int, np.rint(delta.X)))
                    selected=np.flatnonzero(chosen.X>.5)
                    stage['integer_certificate_recovered']=accept(q.X, phase, selected)
                report['stages'].append(stage)
    if best is not None:
        report.update(status='verified_finite_lift', best_certificate=best)
    report['seconds']=time.monotonic()-started
    atomic_json(output, report)
    print(dict(status=report['status'], modulus=report['modulus'], variables=report['variables'],
               metrics=best['metrics'] if best else None, seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent', type=int, default=1024)
    p.add_argument('--states', type=int, choices=(0,1,2,3), default=2)
    p.add_argument('--seconds', type=float, default=75)
    p.add_argument('--cap', type=int, default=0)
    p.add_argument('--control', action='store_true')
    p.add_argument('--joint-only', action='store_true', help='Explicit native indicator-path control')
    p.add_argument('--output', type=Path, required=True)
    a=p.parse_args()
    run(small_control() if a.control else compile_shared_inverse_leaf(a.parent), a.output,
        states=a.states, seconds=a.seconds, cap=a.cap, joint_only=a.joint_only)
