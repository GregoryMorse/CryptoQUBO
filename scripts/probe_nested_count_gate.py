"""Exact one-gate circuits on newly exposed count states across pinned parents."""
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
from compiler.nested_count_gate import search
from compiler.current_care_technology import pack
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_multioutput_count_top import source
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def arithmetic(parent, B, target, point):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    counts = [A @ np.asarray(f, dtype=np.int64) for f in point['count_forms']]
    if any(np.any((S < 0) | (S > 3)) for S in counts):
        raise ValueError('count primitive outside promised complete-parent range')
    states = [S//2 for S in counts]
    ginput = sum((states[j] for j in point['gate']['count_inputs']), np.zeros(len(B), dtype=np.int64))
    output = ginput//2
    if np.any((ginput-2*output < 0) | (ginput-2*output > 1)):
        raise ValueError('nested gate lost exact integer-root graph')
    signal = output ^ ((A @ point['phase']) & 1)
    for active, u in zip(point['count_output_mask'], states):
        if active:
            signal ^= u
    if pack(signal) != target:
        raise ValueError('nested source-independent integer root/carry replay failed')
    m = parent['modulus']
    left = parent['left_offset']+B @ np.asarray(parent['left_weights'])
    right = parent['right_offset']+B @ np.asarray(parent['right_weights'])
    all_states = output+sum(states, np.zeros(len(B), dtype=np.int64))
    inactive = sum((u for u, a in zip(states, point['count_output_mask']) if not a), np.zeros(len(B), dtype=np.int64))
    pairs = set()
    for orbit in (0, 1):
        L = (left+m*(A @ point['phase']+all_states+orbit)) % (2*m)
        R = (right+m*(inactive+orbit)) % (2*m)
        if np.any(L*R % (2*m) != 1):
            raise ValueError('nested source-independent arithmetic failed')
        pairs.update(zip(map(int, L), map(int, R)))
    if pairs != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
        raise ValueError('nested circuit misses inverse unit pairs')
    return dict(physical_variables=parent['variables']+point['physical_output_cost']+1,
                all_generated_states_gate_and_free_orbit_charged=True,
                complete_inverse_unit_pairs_verified=len(pairs),
                global_nonnegative_root_composition_is_available=True,
                public_typed_nested_count_gate_proof_required_before_catalog=True)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound nested count-gate checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 4
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all four native nested-count/gate/mask/negative controls required')
    started = time.monotonic()
    report = dict(status='nested_count_gate_frontier_running', source_catalog_sha256=EXPECTED,
                  calibration=[], cases=[], point=None, catalog_mutated=False,
                  uniform_linear_compiler_proved=False,
                  scope='One AND/MAJ on NEW count outputs,not existing free parity readouts. '
                        'At mosttwo corrective count outputs;decoder mask exact. All states charged. '
                        'Positive needs full public portable proof before admission.')
    atomic_json(output, report)
    for tag in ('embedded32768', 'raw16384', 'primary32768'):
        if tag == 'embedded32768':
            state = load(32768)
            current, parent, B, target = state['leaf'], state['parent'], state['B'], state['carry']
            forms = [list(f['form']) for f in state['fields']]
        else:
            current, parent, B, target, forms = source(16384 if tag == 'raw16384' else 32768)
            if tag == 'primary32768':
                p = ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
                data = json.loads(p.read_bytes())
                if data['parent_fingerprint'] != inverse_leaf_fingerprint(parent) or data['source_catalog_sha256'] != EXPECTED:
                    raise ValueError('primary count bank changed')
                forms = data['prefix_forms']
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        fs = forms[:4]
        u = [(A @ f)//2 for f in fs]
        H = ((u[0]&u[1])^(u[0]&u[2])^(u[1]&u[2])) ^ u[3] ^ B[:, 0]
        calibration = search(B, pack(H), fs, maximum_counts=4, seconds=3)
        report['calibration'].append(dict(tag=tag, result=calibration))
        atomic_json(output, report)
        if calibration['point'] is None:
            raise ValueError('actual-chart nested-count teacher failed without reference seed')
        maximum = min(5, current['variables']-parent['variables']-3)
        result = search(B, target, forms, maximum_counts=maximum, seconds=60)
        case = dict(tag=tag, parent_fingerprint=inverse_leaf_fingerprint(parent),
                    current_fingerprint=inverse_leaf_fingerprint(current),
                    parent_variables=parent['variables'], incumbent_variables=current['variables'], result=result)
        if result['point'] is not None:
            replay = arithmetic(parent, B, target, result['point'])
            if replay['physical_variables'] >= current['variables']:
                raise ValueError('nested circuit has no strict physical variable gain')
            report.update(status='FULL_CARE_SOLVER_FREE_nested_count_gate_GAIN_NEEDS_portable_proof',
                          point=dict(tag=tag, **result['point'], arithmetic=replay))
        report['cases'].append(case)
        atomic_json(output, report)
        if report['point'] is not None:
            break
    if report['point'] is None:
        report['status'] = 'nested_count_gate_finite_circuit_scout_NO_gain_NOT_global_exclusion'
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('NESTED_COUNT_GATE', report['status'], 'point', report['point'] is not None,
          'gates', sum(sum(c['result']['gates_tested'].values()) for c in report['cases']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())
