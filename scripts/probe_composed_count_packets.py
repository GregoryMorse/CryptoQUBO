"""Solver-free bounded count-recipe compiler on exact current inverse charts."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.composed_count_packets import search
from compiler.three_output_count_projection import parity
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def arithmetic(parent, B, carry, point):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    original = A @ np.asarray(point['original_count_form'], dtype=np.int64)
    value = A @ np.asarray(point['count_form'], dtype=np.int64)
    phase = point['phase']
    digits = [(original >> (w.bit_length()-1)) & 1 for w in point['weights']]
    signal = (A @ phase) & 1
    mask = point.get('output_mask', [1] * len(digits))
    for weight, digit, active in zip(point['weights'], digits, mask):
        value -= weight * digit
        if active:
            signal ^= digit
    if np.any((value != 0) & (value != 1)) or pack(signal) != carry:
        raise ValueError('composed count failed independent root/carry replay')
    subset_sums = sorted(sum(w for j, w in enumerate(point['weights']) if code >> j & 1)
                         for code in range(1 << len(point['weights'])))
    if any(b-a < 2 for a, b in zip(subset_sums, subset_sums[1:])):
        raise ValueError('fresh root output intervals are not unique')
    m = parent['modulus']
    left = parent['left_offset'] + B @ np.asarray(parent['left_weights'])
    right = parent['right_offset'] + B @ np.asarray(parent['right_weights'])
    total = sum(digits, np.zeros(len(B), dtype=np.int64))
    inactive = sum((d for d, a in zip(digits, mask) if not a), np.zeros(len(B), dtype=np.int64))
    pairs = set()
    for orbit in (0, 1):
        L = (left + m * (A @ phase + total + orbit)) % (2*m)
        R = (right + m*(inactive+orbit)) % (2*m)
        if np.any(L * R % (2*m) != 1):
            raise ValueError('composed count lift failed arithmetic')
        pairs.update(zip(map(int, L), map(int, R)))
    if pairs != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
        raise ValueError('composed count lift missed inverse unit pairs')
    return dict(complete_inverse_pairs_verified=len(pairs),
                physical_variables=parent['variables']+point['physical_output_cost']+1,
                every_fresh_output_and_free_orbit_charged=True,
                free_digit_reuse_requires_integer_affine_Boolean_identity=True)


def run(output, *, signal_masks=(7,), seconds=90):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound composed-count checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    minimum_controls = 6 if any(m != 7 for m in signal_masks) else 4
    if (sum(int(s.get('tests', 0)) for s in suites) < minimum_controls
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all applicable exact bitplane/reuse/pair/triple/masked native controls required')
    started = time.monotonic()
    report = dict(status='composed_count_actual_chart_calibration_running', source_catalog_sha256=EXPECTED,
                  calibration=[], frontier=[], point=None, solver_calls=0, catalog_mutated=False,
                  signal_masks=list(signal_masks), seconds_per_frontier=seconds,
                  uniform_linear_compiler_proved=False,
                  scope='Explicit bounded one/two/three-count grammar,not all affine counts or radices. '
                        'Complete-rank small-care restriction is only a necessary filter. '
                        'Every survivor gets original-care integer root/signal replay. No optimizer.')
    atomic_json(output, report)
    for modulus in (16384, 32768):
        current, parent, B, carry, forms = source(modulus)
        if modulus == 32768:
            audit_path = ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
            audit = json.loads(audit_path.read_bytes())
            if (audit['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                    or audit['source_catalog_sha256'] != EXPECTED):
                raise ValueError('110-count primary-parent bank is stale')
            forms = audit['prefix_forms']
        problem = prepare(B)
        A = problem['A']
        # The count PRIMITIVES are in the grammar;the composite reference
        # form and decoder phase are NOT supplied as candidates or hints.
        S = A @ (np.asarray(forms[0])+2*np.asarray(forms[-1])) + 3
        if np.any((S < 0) | (S > 15)):
            raise ValueError('composed teacher lost promised range')
        calibration_mask = 5 if 5 in signal_masks else signal_masks[0]
        H = B[:, 0].copy()
        for j in range(3):
            if calibration_mask >> j & 1:
                H ^= (S >> (j+1)) & 1
        teacher = search(B, pack(H), [forms[0], forms[-1]], problem, seconds=3, include_triples=False,
                         signal_masks=(calibration_mask,))
        report['calibration'].append(dict(modulus=modulus, primitive_forms=[forms[0], forms[-1]],
                                          composite_form_and_phase_supplied_as_seed=False,
                                          calibration_signal_mask=calibration_mask, result=teacher))
        atomic_json(output, report)
        if teacher['point'] is None:
            report.update(status='composed_count_calibration_failed_NO_further_grind', seconds=time.monotonic()-started)
            atomic_json(output, report)
            print('COMPOSED_COUNT', report['status'], 'modulus', modulus, flush=True)
            return
        result = search(B, carry, forms, problem, seconds=seconds, include_triples=True, signal_masks=signal_masks)
        item = dict(modulus=modulus, parent_fingerprint=inverse_leaf_fingerprint(parent),
                    current_fingerprint=inverse_leaf_fingerprint(current),
                    parent_variables=parent['variables'], incumbent_variables=current['variables'], result=result)
        if result['point'] is not None:
            replay = arithmetic(parent, B, carry, result['point'])
            report.update(status='FULL_CARE_SOLVER_FREE_COMPOSED_GAIN_NEEDS_public_typed_composition',
                          point=dict(modulus=modulus, **result['point'], arithmetic=replay),
                          public_typed_certificate_required_before_catalog=True)
        report['frontier'].append(item)
        atomic_json(output, report)
        if report['point'] is not None:
            break
    if report['point'] is None:
        report['status'] = 'composed_count_finite_recipe_scout_NO_gain_NOT_global_exclusion'
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('COMPOSED_COUNT', report['status'],
          'recipes', sum(f['result']['recipes_tested'] for f in report['frontier']),
          'complete', [f['result']['complete_iterator'] for f in report['frontier']], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--signal-masks', type=int, nargs='+', default=[7])
    parser.add_argument('--seconds', type=float, default=90)
    args = parser.parse_args()
    run(args.output.resolve(), signal_masks=tuple(args.signal_masks), seconds=args.seconds)
