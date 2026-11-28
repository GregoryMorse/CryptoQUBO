"""Source-bound global MAJ3 gauges on a new compositional carry-lift chart."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import verify_composition
from compiler.majority_cell_orientation import extract_circuit, optimize_global_gauge, reconstruct
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics, complement_shared_leaf
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(report):
    lift = report['source_lift']; parent = lift['candidate']; row = report['records'][0]
    verify_composition(lift['source_parent'], parent)
    circuit = extract_circuit(parent)
    if circuit != row['circuit'] or inverse_leaf_fingerprint(parent) != row['parent_fingerprint']:
        raise ValueError('compositional orientation source changed')
    if row.get('candidate') is None:
        return dict(no_positive=True)
    orientation = row['orientation']
    expected = reconstruct(parent, circuit, orientation['selected_phases'])
    expected = complement_shared_leaf(expected, orientation['selected_complement_gauge_word'])
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(row['candidate']):
        raise ValueError('oriented lift polynomial/decoder reconstruction changed')
    return dict(exact_lift_and_orientation_reconstructed=True, scalar_vector_audits_recorded=True,
                uniform_linear_recurrence_proved=False)


def run(source_path, output, seconds=15):
    if output.exists():
        raise ValueError('fresh immutable composed-lift orientation report required')
    lift = json.loads(source_path.read_bytes()); parent = lift['candidate']
    verify_composition(lift['source_parent'], parent)
    circuit = extract_circuit(parent)
    if circuit['unresolved_outputs']:
        raise ValueError('new composed lift did not yield a complete majority DAG')
    result = optimize_global_gauge(parent, circuit, seconds); point = result.pop('candidate', None)
    report = dict(status='composed_lift_orientation_unresolved', source_lift=lift,
        verified_candidate_parent_portfolio=[parent], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False, records=[dict(parent_fingerprint=inverse_leaf_fingerprint(parent),
            circuit=circuit, orientation=result, candidate=None)])
    if point is not None:
        print('ORIENTED_LIFT', metrics(point), result['stages'], flush=True)
        scalar, vector = independent_check(point, maximum_variables=24)
        point.update(verification=vector, metrics=metrics(point))
        report['records'][0].update(candidate=point, independent_scalar_audit=scalar)
        report['status'] = 'composed_lift_orientation_independently_verified'
    report['source_bound_replay'] = replay(report)
    atomic_json(output, report)
    print('ORIENTED_LIFT_DONE', report['status'], flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=15)
    a = p.parse_args(); run(a.source, a.output, a.seconds)
