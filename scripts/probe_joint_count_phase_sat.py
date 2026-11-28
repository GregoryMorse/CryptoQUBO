"""Calibrate lazy joint count/free-phase feasibility,then scout useful leaves."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.joint_count_phase_sat import solve
from compiler.three_output_count_projection import parity
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def arithmetic(parent, B, carry, point):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    S = A @ np.asarray(point['count_form'], dtype=np.int64)
    phase = point['phase']
    if np.any((S < 0) | (S > 15)) or pack(parity(S) ^ ((A @ phase) & 1)) != carry:
        raise ValueError('joint count positive failed independent exact carry replay')
    m = parent['modulus']
    left = parent['left_offset'] + B @ np.asarray(parent['left_weights'])
    right = parent['right_offset'] + B @ np.asarray(parent['right_weights'])
    digits = sum(((S >> j) & 1 for j in (1, 2, 3)), np.zeros(len(B), dtype=np.int64))
    pairs = set()
    for orbit in (0, 1):
        L = (left + m * (A @ phase + digits + orbit)) % (2 * m)
        R = (right + m * orbit) % (2 * m)
        if np.any(L * R % (2 * m) != 1):
            raise ValueError('joint positive lost inverse arithmetic')
        pairs.update(zip(map(int, L), map(int, R)))
    if pairs != {(x, pow(x, -1, 2 * m)) for x in range(1, 2 * m, 2)}:
        raise ValueError('joint positive misses arithmetic inverse unit pairs')
    return dict(complete_inverse_unit_pairs_verified=len(pairs),
                physical_variables=parent['variables']+4, all_three_outputs_and_orbit_charged=True)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound joint-count checkpoint required')
    suites = list(ET.parse(output.parent / 'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 5
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all five exact joint-model native controls required')
    started = time.monotonic()
    current, parent, B, carry, forms = source(32768)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(tuple([(1 << len(B))-1, *map(pack, B.T)]))
    nonfree = [f for f in forms if affine.reduce(pack((A @ np.asarray(f)) // 2))[0]]
    problem = prepare(B)
    report = dict(status='joint_count_phase_calibration_running', source_catalog_sha256=EXPECTED,
                  calibration_parent_fingerprint=inverse_leaf_fingerprint(parent), calibration=[], frontier=[],
                  point=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
                  scope='ANY old-wire affine phase and ANY integer-affine count0..15;three output bits. '
                        'Lazy exact SAT with bounded bit-heap CNF. Positives get full-care and arithmetic checks. '
                        'Native UNSAT needs separate rebuilt-CNF proof before any exclusion claim. '
                        'LP relaxation is explicitly feasible for every label table,so not a useful filter.')
    atomic_json(output, report)
    for number, axes in enumerate(((11, 34), (0, 10))):
        f = nonfree[number]
        S = A @ np.asarray(f) + 4 * B[:, axes[0]] + 8 * B[:, axes[1]]
        if np.any((S < 0) | (S > 15)):
            raise ValueError('known teacher lost integer range')
        H = parity(S)
        result = solve(problem, B, H, seconds=12, maximum_rows=512)
        report['calibration'].append(dict(reference_form=f, reference_added_axes=list(axes),
                                          reference_used_as_seed=False, result=result))
        atomic_json(output, report)
    successes = sum(c['result']['point'] is not None for c in report['calibration'])
    report['calibration_exact_recoveries'] = successes
    if not successes:
        report.update(status='joint_cold_calibration_failed_NO_frontier_grind', seconds=time.monotonic()-started)
        atomic_json(output, report)
        print('JOINT_COUNT_PHASE', report['status'], 'teachers', successes, '/2', flush=True)
        return
    report['status'] = 'calibrated_joint_count_phase_frontier_running'
    atomic_json(output, report)
    # Cheaper dimension first. The currently embedded raw29parent is used for
    # child16384;primary35parent is used for32768. Never substitute provenance.
    for modulus, seconds in ((16384, 25), (32768, 40)):
        if modulus == 32768:
            child, base, features, target, p = current, parent, B, carry, problem
        else:
            child, base, features, target, _forms = source(modulus)
            p = prepare(features)
        H = np.asarray([target >> i & 1 for i in range(len(features))], dtype=np.int64)
        result = solve(p, features, H, seconds=seconds, maximum_rows=512)
        item = dict(modulus=modulus, parent_fingerprint=inverse_leaf_fingerprint(base),
                    child_fingerprint=inverse_leaf_fingerprint(child), complete_care_rows=len(features),
                    parent_variables=base['variables'], incumbent_variables=child['variables'], result=result)
        if result['point'] is not None:
            replay = arithmetic(base, features, target, result['point'])
            report.update(status='FULL_CARE_JOINT_COUNT_GAIN_NEEDS_public_typed_composition',
                          point=dict(modulus=modulus, **result['point'], arithmetic=replay),
                          public_typed_certificate_required_before_catalog=True)
        report['frontier'].append(item)
        atomic_json(output, report)
        if report['point'] is not None:
            break
    if report['point'] is None:
        report['status'] = 'joint_count_phase_bounded_pilot_NO_gain_NOT_infeasibility'
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('JOINT_COUNT_PHASE', report['status'], 'teachers', successes, '/2',
          'frontier_cases', len(report['frontier']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())
