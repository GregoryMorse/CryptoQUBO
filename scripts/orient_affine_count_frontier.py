"""Finite phase optimization of a reconstructed large native MAJ count DAG."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.majority_count_program import circuit_from_leaf, attach_proof
from compiler.majority_cell_orientation import optimize_global_gauge, reconstruct
from compiler.affine_count_circuit import verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics, complement_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(report):
    parents = {inverse_leaf_fingerprint(p): p for p in report['verified_candidate_parent_portfolio']}
    count = 0
    for row in report['records']:
        if row.get('candidate') is None:
            continue
        parent = parents[row['parent_fingerprint']]; circuit = circuit_from_leaf(parent)
        if circuit != row['circuit']:
            raise ValueError('count-DAG orientation source circuit changed')
        orientation = row['orientation']; expected = reconstruct(parent, circuit,
            orientation['selected_phases'], allow_decoder_nulls=True)
        expected = complement_shared_leaf(expected, orientation['selected_complement_gauge_word'])
        attach_proof(expected, circuit, orientation['gauged_cell_phases'])
        null = [i for i, (a, b) in enumerate(zip(expected['left_weights'], expected['right_weights'])) if not a and not b]
        if null != row['candidate']['absorbed_decoder_null_count_bits']:
            raise ValueError('orientation null-wire transport changed')
        for axis in null:
            expected['left_weights'][axis] = expected['right_weights'][axis] = expected['modulus'] // 2
        expected['auxiliary_bits'] = 0
        if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(row['candidate']):
            raise ValueError('source-bound oriented polynomial or readout changed')
        verify(expected); count += 1
    return dict(exact_source_bound_reconstructions=count, all_integer_root_and_unit_graph_proofs_replayed=True)


def run(source_path, output, seconds=20):
    if output.exists():
        raise ValueError('fresh immutable count-DAG orientation report required')
    source = json.loads(source_path.read_bytes())
    report = dict(status='finite_affine_count_orientation_in_progress', records=[],
        verified_candidate_parent_portfolio=[], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    for row in source['records']:
        parent = row['candidate']; circuit = circuit_from_leaf(parent)
        report['verified_candidate_parent_portfolio'].append(parent)
        result = optimize_global_gauge(parent, circuit, seconds, allow_decoder_nulls=True)
        point = result.pop('candidate', None)
        if point is None:
            report['records'].append(dict(parent_fingerprint=inverse_leaf_fingerprint(parent), candidate=None, orientation=result)); continue
        attach_proof(point, circuit, result['gauged_cell_phases'])
        m = point['modulus']; _, linear, pairs = _zero_auxiliary_terms(point['coefficients'], point['variables'])
        null = [i for i, (a, b) in enumerate(zip(point['left_weights'], point['right_weights'])) if not a and not b]
        free_half = [i for i in circuit['input_axes'] if point['left_weights'][i] == point['right_weights'][i] == m // 2
            and not linear[i] and not any(v for (a, b), v in pairs.items() if i in (a, b))]
        if null and not free_half:
            raise ValueError('cannot absorb orientation-created null wires without a free half-unit orbit')
        for i in null:
            point['left_weights'][i] = point['right_weights'][i] = m // 2
        point.update(auxiliary_bits=0, absorbed_decoder_null_count_bits=null,
            source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent)))
        point['verification'] = verify(point)
        point['metrics'] = metrics(point)
        report['records'].append(dict(parent_fingerprint=inverse_leaf_fingerprint(parent), circuit=circuit,
            orientation=result, candidate=point, old_metrics=metrics(parent)))
        atomic_json(output, report)
        print('ORIENT_COUNT', point['modulus'], point['variables'], point['metrics'], result['stages'], flush=True)
    report['status'] = 'finite_affine_count_orientation_complete'; atomic_json(output, report)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=20); p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing source-bound orientation and root-proof controls required')
    run(a.source, a.output, a.seconds)
