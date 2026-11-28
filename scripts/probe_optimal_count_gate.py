"""Variable-optimal finite one-gate count circuits with unbounded XOR corrections."""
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
from compiler.optimal_count_gate import search
from compiler.current_care_technology import pack
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_multioutput_count_top import source
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def arithmetic(parent, B, target, point):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    sums = [A @ f for f in point['count_forms']]
    if any(np.any((s < 0) | (s > 3)) for s in sums):
        raise ValueError('count primitive lost integer range')
    states = [s//2 for s in sums]
    inputs = [states[p['index']] if p['kind'] == 'count_state' else A @ p['form'] for p in point['gate']['inputs']]
    if any(np.any((p != 0) & (p != 1)) for p in inputs):
        raise ValueError('virtual gate input is not Boolean on original complete care')
    output = sum(inputs, np.zeros(len(B), dtype=np.int64))//2
    signal = output ^ ((A @ point['phase']) & 1)
    for active, u in zip(point['count_output_mask'], states):
        if active:
            signal ^= u
    if pack(signal) != target:
        raise ValueError('optimal count-gate independent carry replay failed')
    m = parent['modulus']
    left = parent['left_offset']+B @ np.asarray(parent['left_weights'])
    right = parent['right_offset']+B @ np.asarray(parent['right_weights'])
    total = output+sum(states, np.zeros(len(B), dtype=np.int64))
    inactive = sum((u for a, u in zip(point['count_output_mask'], states) if not a), np.zeros(len(B), dtype=np.int64))
    pairs = set()
    for orbit in (0, 1):
        L = (left+m*(A @ point['phase']+total+orbit)) % (2*m)
        R = (right+m*(inactive+orbit)) % (2*m)
        if np.any(L*R % (2*m) != 1):
            raise ValueError('optimal count-gate arithmetic failed')
        pairs.update(zip(map(int, L), map(int, R)))
    if pairs != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
        raise ValueError('optimal count-gate misses inverse unit pairs')
    return dict(physical_variables=parent['variables']+point['physical_output_cost']+1,
                complete_inverse_unit_pairs_verified=len(pairs),
                all_states_and_orbit_charged=True, public_typed_composition_required_before_catalog=True)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound optimal count-gate checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 4
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all four BFS/three-correction/free-input/native controls required')
    started = time.monotonic()
    report = dict(status='optimal_count_gate_running', source_catalog_sha256=EXPECTED,
                  cases=[], candidates_at_or_below_incumbent=[], catalog_mutated=False,
                  uniform_linear_compiler_proved=False,
                  scope='Exact minimum physical cost inTHIS finite one-gate count family,not arbitrary circuits. '
                        'All corrective count subsets included by independently checked BFS. Old integer-Boolean input reuse exact. '
                        'Any useful point still needs full public composition before catalog.')
    atomic_json(output, report)
    for tag in ('embedded32768', 'primary32768', 'raw16384'):
        if tag == 'embedded32768':
            state = load(32768)
            current, parent, B, target = state['leaf'], state['parent'], state['B'], state['carry']
            forms = [list(f['form']) for f in state['fields']]
        else:
            current, parent, B, target, forms = source(16384 if tag == 'raw16384' else 32768)
            if tag == 'primary32768':
                p = ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
                saved = json.loads(p.read_bytes())
                if saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                    raise ValueError('primary count frame changed')
                forms = saved['prefix_forms']
        result = search(B, target, forms, seconds=90)
        case = dict(tag=tag, parent_fingerprint=inverse_leaf_fingerprint(parent),
                    current_fingerprint=inverse_leaf_fingerprint(current),
                    parent_variables=parent['variables'], incumbent_variables=current['variables'], result=result)
        if result['point'] is not None:
            replay = arithmetic(parent, B, target, result['point'])
            case['arithmetic'] = replay
            if replay['physical_variables'] <= current['variables']:
                report['candidates_at_or_below_incumbent'].append(dict(tag=tag, point=result['point'], arithmetic=replay))
        report['cases'].append(case)
        atomic_json(output, report)
        if report['candidates_at_or_below_incumbent']:
            break
    report['status'] = ('FULL_CARE_one_count_gate_candidate_NEEDS_coefficients_and_public_proof' if report['candidates_at_or_below_incumbent'] else
                        'optimal_finite_one_count_gate_family_NO_useful_candidate')
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('OPTIMAL_COUNT_GATE', report['status'], 'costs',
          [(c['tag'], (c['result']['point'] or {}).get('physical_output_cost')) for c in report['cases']], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())
