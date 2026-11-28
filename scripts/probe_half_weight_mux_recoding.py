"""Construct and audit a finite half-weight selector retirement; no catalog writes."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.half_weight_mux_recoding import recognize, compile_recoding
from compiler.majority_cell_orientation import extract_circuit, optimize, optimize_global_gauge, reconstruct
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, complement_shared_leaf
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(report, *, audit=True):
    parent = report['verified_candidate_parent_portfolio'][0]
    row = report['records'][0]
    circuit = extract_circuit(parent)
    if recognize(parent, circuit) != row['rule']:
        raise ValueError('selector source rule changed')
    expanded, dag = compile_recoding(parent, row['rule'], circuit)
    if inverse_leaf_fingerprint(expanded) != inverse_leaf_fingerprint(row['expanded_baseline']) or dag != row['expanded_dag']:
        raise ValueError('selector compiler reconstruction changed')
    orientation = row['orientation']
    expected = reconstruct(expanded, dag, orientation['selected_phases'])
    if 'selected_complement_gauge_word' not in orientation:
        raise ValueError('global-gauge replay requires an explicit coordinate word')
    expected = complement_shared_leaf(expected, orientation['selected_complement_gauge_word'])
    point = row['candidate']
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(point):
        raise ValueError('coefficient or decoder reconstruction changed')
    if audit:
        scalar, vector = independent_check(point, maximum_variables=24)
        canonical = lambda x: json.dumps(x, sort_keys=True, separators=(',', ':'))
        if canonical((scalar, vector)) != canonical((row['independent_scalar_audit'], point['verification'])):
            raise ValueError('independent scalar/vector witness replay changed')
    return dict(source_bound_rule_and_global_energy_reconstructed=True,
                independent_full_cube_audit_performed=audit, uniform_linear_recurrence_proved=False)


def run(output, modulus=4096, seconds=20, zero_input_word=0, global_gauge=False):
    if output.exists():
        raise ValueError('fresh immutable recoding artifact required')
    raw = SHARED_CATALOG.read_bytes()
    parent = next(e for e in json.loads(raw)['entries'] if e['modulus'] == modulus)
    circuit = extract_circuit(parent)
    rule = recognize(parent, circuit)
    if rule is None:
        raise ValueError('no half-weight equal-selector recognized')
    expanded, dag = compile_recoding(parent, rule, circuit)
    print('RECODING', modulus, rule, 'baseline', metrics(expanded), flush=True)
    result = (optimize_global_gauge(expanded, dag, seconds) if global_gauge else
              optimize(expanded, dag, seconds, zero_input_word=zero_input_word))
    point = result.pop('candidate', None)
    if point is None:
        raise ValueError('finite terminal orientation did not produce a candidate')
    point.update(source_variables=parent['variables'],
        source_variable_count_meaning='shared original parent, one net selector-expansion coordinate added',
        source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent)),
        selector_recoding=rule,
        construction='half_weight_selector_retirement_then_terminal_MAJ3_orientation')
    row = dict(parent_fingerprint=inverse_leaf_fingerprint(parent), rule=rule,
        expanded_dag=dag, expanded_baseline=expanded, orientation=result,
        constructed_metrics=metrics(point), candidate=None)
    report = dict(status='finite_half_weight_mux_constructed_audit_pending',
        source_catalog_sha256=hashlib.sha256(raw).hexdigest(),
        verified_candidate_parent_portfolio=[parent], records=[row], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    atomic_json(output, report)
    print('CONSTRUCTED', metrics(point), result['stages'], flush=True)
    began = time.monotonic()
    scalar, vector = independent_check(point, maximum_variables=24)
    point.update(verification=vector, metrics=metrics(point))
    row.update(candidate=point, independent_scalar_audit=scalar,
        independent_full_cube_audit_seconds=time.monotonic() - began)
    report['status'] = 'finite_half_weight_mux_independently_verified'
    atomic_json(output, report)
    print('VERIFIED', modulus, metrics(point), 'unit_pairs', vector['unit_pairs'],
          'cube', vector['complete_cube_assignments'], flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--modulus', type=int, default=4096)
    p.add_argument('--seconds', type=float, default=20)
    p.add_argument('--zero-input-word', type=int, default=0)
    p.add_argument('--global-gauge', action='store_true')
    a = p.parse_args()
    run(a.output, a.modulus, a.seconds, a.zero_input_word, a.global_gauge)
