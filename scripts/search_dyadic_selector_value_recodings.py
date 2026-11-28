"""LP-first seven-coordinate VALUE recodings of the two4096 carry states.

Unlike a fixed-teacher window, change both carry coordinates by modular
VALUE recoding, including non-majority low outputs. Only their combined
affine radix value is preserved.32 low and64 top phases give2048 finite
charts; this is not an all-radix or all-width search.
"""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from compiler.half_weight_mux_recoding import recognize, equal_mux
from compiler.majority_cell_orientation import extract_circuit, affine_majority, cell_coefficients
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.polish_majority_relation_cones import local_features
from scripts.publish_compact_ternary_frontier import independent_check


def recoded_values(old_phase, new_phase, top_phase):
    """All32 local input rows and exact old-to-new low-coordinate identity."""
    # Raw order: low MAJ inputs a,e,f; selector's independent b,d.
    words = np.arange(32, dtype=np.uint64)
    raw = np.asarray([((words >> j) & 1).astype(np.int64) for j in range(5)]).T
    old = np.asarray([int(((w & 7) ^ old_phase).bit_count() >= 2) for w in range(32)])
    low = np.asarray([int(((w & 7) ^ new_phase).bit_count() >= 2) for w in range(32)])
    high = np.asarray([equal_mux(int(r[0]), int(r[4]), int(r[3]), int(c)) for r, c in zip(raw, old)])
    six = np.column_stack((raw, low))
    phase = sum(six[:, j] for j in range(6) if top_phase >> j & 1) if top_phase else np.zeros(32, dtype=np.int64)
    top = high ^ (phase % 2)
    oldsign, oldc, oldlin = affine_majority(old_phase)
    newsign, newc, newlin = affine_majority(new_phase)
    scale = oldsign * newsign
    constant = oldc - scale * newc
    linear = [a - scale * b for a, b in zip(oldlin, newlin)]
    if not np.array_equal(old, scale * low + constant + raw[:, :3] @ np.asarray(linear)):
        raise AssertionError('integer low-coordinate identity failed')
    return np.column_stack((raw, low, top)), (scale, constant, linear)


def general_value_coordinates(old_phase, low_mask, top_phase):
    """Two-bit VALUE recoding, not merely signed-majority reorientation.

    Let T=3*old_low+2*old_high mod4. Select new_low=old_low XOR
    parity(mask*raw). Subtract3*new_low and3*sum(mask*raw) from T;
    the residue is even, so its half defines new_high. Any further affine
    parity of the five raw coordinates and new_low is free at weight2.
    This also explores non-majority low outputs and their induced carries.
    """
    original, _ = recoded_values(old_phase, old_phase, 0)
    raw = original[:, :5]
    selected = sum((raw[:, j] for j in range(5) if low_mask >> j & 1), np.zeros(32, dtype=np.int64))
    low = original[:, 5] ^ (selected % 2)
    difference = (3 * original[:, 5] + 2 * original[:, 6] - 3 * low - 3 * selected) % 4
    if np.any(difference % 2):
        raise AssertionError('incompatible low-coordinate modular parity')
    six = np.column_stack((raw, low))
    phase = sum((six[:, j] for j in range(6) if top_phase >> j & 1), np.zeros(32, dtype=np.int64))
    return np.column_stack((six, difference // 2 ^ (phase % 2)))


def run(output, seconds=90):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh finite value-recoding artifact required')
    parent = next(e for e in json.loads(SHARED_CATALOG.read_bytes())['entries'] if e['modulus'] == 4096)
    circuit = extract_circuit(parent); rule = recognize(parent, circuit)
    high = rule['output']; low = rule['choices'][1]
    gate = next(c for c in circuit['cells'] if c['output'] == low)
    a, d = rule['controls']; b = rule['choices'][0]
    if gate['inputs'][0] != a or any(low in c['inputs'] for c in circuit['cells']):
        raise ValueError('reviewed terminal low-coordinate interface changed')
    axes = [*gate['inputs'], b, d, low, high]
    if len(set(axes)) != 7 or parent['left_weights'][high] != 2048 or parent['left_weights'][low] != 3072:
        raise ValueError('seven distinct coordinates with half-weight top required')
    n = parent['variables']; width = len(parent['coefficients']); F = local_features(7)
    fixed = [0] * width
    for cell in circuit['cells']:
        if cell['output'] != low:
            fixed = [x + y for x, y in zip(fixed, cell_coefficients(n, cell['output'], cell['inputs'], cell['phase']))]
    pairs = {p: n + j for j, p in enumerate(itertools.combinations(range(n), 2))}
    mapping = [*axes, *[pairs[tuple(sorted((axes[i], axes[j])))] for i, j in itertools.combinations(range(7), 2)], width - 1]
    best = None; best_recipe = None; counts = {}; records = []; start = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for low_mask, top_phase in itertools.product(range(32), range(64)):
            if time.monotonic() - start >= seconds:
                break
            bits = general_value_coordinates(gate['phase'], low_mask, top_phase)
            zeros = bits @ (1 << np.arange(7)); good = np.zeros(128, dtype=bool); good[zeros] = True
            with gp.Model(env=env) as model:
                model.Params.Threads = 1; model.Params.TimeLimit = 2; model.Params.Method = 1
                model.Params.FeasibilityTol = 1e-9; model.Params.SoftMemLimit = .5
                coef = model.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
                cap = model.addVar(lb=0)
                model.addMConstr(F[good].astype(float), coef, gp.GRB.EQUAL, np.zeros(int(good.sum())))
                model.addMConstr(F[~good].astype(float), coef, gp.GRB.GREATER_EQUAL, np.ones(int((~good).sum())))
                for k, at in enumerate(mapping):
                    model.addConstr(coef[k] + fixed[at] <= cap)
                    model.addConstr(coef[k] + fixed[at] >= -cap)
                model.addConstr(cap >= max(abs(fixed[k]) for k in range(width) if k not in mapping))
                model.setObjective(cap); model.optimize()
                counts[str(model.Status)] = counts.get(str(model.Status), 0) + 1
                record = dict(low_mask=low_mask, top_phase=top_phase, numeric_status=model.Status,
                    cap=None if not model.SolCount else float(cap.X))
                if model.SolCount:
                    for local in common_denominator_candidates(coef.X, F[good], maximum=100000, denominator_limit=32):
                        if np.any(F[~good] @ np.asarray(local) < 1):
                            continue
                        q = list(fixed)
                        for value, at in zip(local, mapping):
                            q[at] += int(value)
                        point = dict(modulus=4096, target=1, variables=n, auxiliary_bits=0,
                            left_offset=parent['left_offset'], right_offset=parent['right_offset'],
                            left_weights=list(parent['left_weights']), right_weights=list(parent['right_weights']),
                            coefficients=q, source_variables=n, interface='two_overlapping_linear_residue_decoders',
                            legacy_disjoint_radix_entry=False, uniform_linear_recurrence_proved=False,
                            global_minimality_proved=False, construction='value_preserving_joint_two_coordinate_recoding')
                        for j, at in enumerate(axes[:5]):
                            if low_mask >> j & 1:
                                point['left_weights'][at] = (point['left_weights'][at] + 3072) % 4096
                        for j, at in enumerate(axes[:6]):
                            if top_phase >> j & 1:
                                point['left_weights'][at] = (point['left_weights'][at] + 2048) % 4096
                        if any(not x and not y for x, y in zip(point['left_weights'], point['right_weights'])):
                            continue
                        if best is None or shared_leaf_rank(point) < shared_leaf_rank(best):
                            best = point; best_recipe = dict(local_coefficients=local, axes=axes,
                                low_mask=low_mask, top_phase=top_phase, local_cube_assignments=128)
                    record['local_integer_recovery_attempted'] = True
                records.append(record)
    report = dict(status='finite_selector_value_recoding_complete', processed_charts=len(records),
        finite_chart_count=2048, finite_scan_complete=len(records) == 2048,
        numeric_status_counts=counts, scanned_family_NOT_global_impossibility=True,
        verified_candidate_parent_portfolio=[parent], source_fingerprint=inverse_leaf_fingerprint(parent),
        scan=records, records=[dict(candidate=None)], best_recipe=best_recipe,
        public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
        seconds=time.monotonic() - start)
    if best is not None:
        report['best_constructed_rank'] = shared_leaf_rank(best)
        scalar, vector = independent_check(best, maximum_variables=23)
        best.update(verification=vector, metrics=metrics(best),
                    source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent)))
        report['records'][0].update(candidate=best, independent_scalar_audit=scalar)
    atomic_json(output, report)
    print('VALUE_RECODING', len(records), counts, report.get('best_constructed_rank'), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    a = p.parse_args(); run(a.output, a.seconds)
