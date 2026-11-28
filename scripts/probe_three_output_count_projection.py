"""Calibrate then scout genuine three-output count parity on the primary35 chart."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.three_output_count_projection import moment_directions, parity, project, fit
from compiler.affine_interval_projection import prepare as continuous
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound three-output checkpoint required')
    suites = list(ET.parse(output.parent / 'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 7
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all seven native projection/group-labelability controls required')
    started = time.monotonic()
    current, parent, B, carry, forms = source(32768)
    rows, n = B.shape
    A = np.column_stack((np.ones(rows, dtype=np.int64), B))
    X = 2 * B - 1
    cols = [(1 << rows) - 1, *map(pack, B.T)]
    affine = BinarySpan(tuple(cols))
    integer = prepare(B)
    projection = continuous(B)
    report = dict(status='three_output_actual_chart_calibration_running', source_catalog_sha256=EXPECTED,
                  parent_fingerprint=inverse_leaf_fingerprint(parent),
                  current_fingerprint=inverse_leaf_fingerprint(current),
                  complete_parent_rows=rows, parent_variables=n, output_weights=[2, 4, 8],
                  calibration=[], frontier=[], point=None, catalog_mutated=False,
                  uniform_linear_compiler_proved=False,
                  scope='Bounded cubic-metric seeds and continuous three-interval projections; '
                        'fixed interval LP first,exact integer minor admission. No global negative inferred. '
                        'Three physical outputs plus one free orbit are charged;39variables if a positive closes.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        def attempt(H, theta, amplitude, orientation):
            values = X @ np.asarray(theta)
            seed = 7.5 + orientation * amplitude * values / max(1e-12, float(np.max(np.abs(values))))
            result = project(projection, H, seed, seconds=.4, iterations=300)
            branch = result.pop('branches')
            integer_result = fit(integer, H, branch, environment=env, seconds=.75)
            return dict(amplitude=amplitude, orientation=orientation, projection=result, integer=integer_result)
        # Known full-care teachers are used only for labels/calibration,never as
        # numerical direction seeds or as fixed interval assignments.
        nonfree = [f for f in forms if affine.reduce(pack((A @ np.asarray(f)) // 2))[0]]
        for axes in ((11, 34), (0, 10)):
            f = nonfree[len(report['calibration'])]
            S = A @ np.asarray(f) + 4 * B[:, axes[0]] + 8 * B[:, axes[1]]
            if np.any((S < 0) | (S > 15)):
                raise ValueError('three-output teacher lost complete count range')
            H = parity(S)
            geometry = moment_directions(B, H, maximum=6)
            item = dict(reference_count_form=f, reference_added_physical_axes=list(axes),
                        reference_used_as_seed=False, teacher_full_range=[int(S.min()), int(S.max())],
                        attempts=[], recovered=False)
            for direction in geometry['directions'][:4]:
                for orientation in (1, -1):
                    result = attempt(H, direction['theta'], 7.5, orientation)
                    item['attempts'].append(dict(direction_source=direction['source'], result=result))
                    if result['integer']['form'] is not None:
                        item['recovered'] = True
                        break
                if item['recovered']:
                    break
            report['calibration'].append(item)
            atomic_json(output, report)
        successes = sum(c['recovered'] for c in report['calibration'])
        report['calibration_exact_recoveries'] = successes
        if not successes:
            report.update(status='three_output_calibration_failed_NO_frontier_grind',
                          seconds=time.monotonic() - started)
            atomic_json(output, report)
            print('THREE_OUTPUT_CALIBRATION', successes, '/2;frontier_skipped', flush=True)
            return
        phases = [(), (11, 34), (11,), (34,)]
        for axes in phases:
            phase = [0] * (n + 1)
            value = carry
            for i in axes:
                phase[i + 1] ^= 1
                value ^= cols[i + 1]
            H = np.asarray([value >> i & 1 for i in range(rows)], dtype=np.int64)
            geometry = moment_directions(B, H, maximum=8)
            item = dict(phase_axes=list(axes), geometry=geometry, attempts=[])
            for direction in geometry['directions']:
                for amplitude in (7.5, 11.5):
                    for orientation in (1, -1):
                        if time.monotonic() - started >= 195:
                            break
                        result = attempt(H, direction['theta'], amplitude, orientation)
                        item['attempts'].append(dict(direction_source=direction['source'], result=result))
                        if result['integer']['form'] is None:
                            continue
                        form = result['integer']['form']
                        S = A @ np.asarray(form, dtype=np.int64)
                        digits = [(S >> j) & 1 for j in (1, 2, 3)]
                        if np.any((S < 0) | (S > 15)) or pack(parity(S)) != value:
                            raise ValueError('three-output positive lost exact carry labels')
                        rebuilt = pack(parity(S))
                        for p, col in zip(phase, cols):
                            if p:
                                rebuilt ^= col
                        if rebuilt != carry:
                            raise ValueError('three-output carry arithmetic changed')
                        m = parent['modulus']
                        left = parent['left_offset'] + B @ np.asarray(parent['left_weights'])
                        right = parent['right_offset'] + B @ np.asarray(parent['right_weights'])
                        pair_set = set()
                        digit_sum = sum(digits, np.zeros(rows, dtype=np.int64))
                        for orbit in (0, 1):
                            L = (left + m * (A @ np.asarray(phase) + digit_sum + orbit)) % (2 * m)
                            R = (right + m * orbit) % (2 * m)
                            if np.any(L * R % (2 * m) != 1):
                                raise ValueError('three-output exact arithmetic inverse failed')
                            pair_set.update(zip(map(int, L), map(int, R)))
                        if pair_set != {(x, pow(x, -1, 2 * m)) for x in range(1, 2 * m, 2)}:
                            raise ValueError('three-output graph misses a unit inverse pair')
                        report.update(status='FULL_CARE_THREE_OUTPUT_GAIN_NEEDS_public_typed_composition',
                                      point=dict(count_form=form, weights=[2, 4, 8], phase=phase,
                                                 physical_variable_count=n + 4, all_physical_outputs_charged=True,
                                                 complete_carry_and_arithmetic_verified=True),
                                      public_typed_certificate_required_before_catalog=True)
                        break
                    if report['point'] is not None or time.monotonic() - started >= 195:
                        break
                if report['point'] is not None or time.monotonic() - started >= 195:
                    break
            report['frontier'].append(item)
            atomic_json(output, report)
            if report['point'] is not None or time.monotonic() - started >= 195:
                break
    if report['point'] is None:
        report['status'] = 'calibrated_three_output_scout_NO_gain_NOT_global_exclusion'
    report['seconds'] = time.monotonic() - started
    atomic_json(output, report)
    print('THREE_OUTPUT', report['status'], 'teachers', successes, '/2',
          'frontier_attempts', sum(len(v['attempts']) for v in report['frontier']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())
