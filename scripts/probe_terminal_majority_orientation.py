"""Finite exact terminal-MAJ3 rewrites with independent full-cube audits."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.majority_cell_orientation import extract_circuit, optimize, reconstruct
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(report):
    parents = {inverse_leaf_fingerprint(p): p for p in report['verified_candidate_parent_portfolio']}
    count = 0
    for row in report['records']:
        parent = parents[row['parent_fingerprint']]
        circuit = extract_circuit(parent)
        if circuit != row['circuit']:
            raise ValueError('majority circuit recognition changed')
        point = row.get('candidate')
        if point is None:
            continue
        expected = reconstruct(parent, circuit, row['orientation']['selected_phases'])
        if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(point):
            raise ValueError('terminal orientation reconstruction changed')
        scalar, vector = independent_check(point)
        # Witness triples are tuples in the live oracle and lists after JSON
        # transport. Normalize containers, not any numerical proof fields.
        canonical = lambda v: json.dumps(v, sort_keys=True, separators=(',', ':'))
        if canonical((scalar, vector)) != canonical((row['independent_scalar_audit'], point['verification'])):
            raise ValueError('independent full-cube replay changed')
        count += 1
    return dict(verified_strict_improvements=count, source_bound_reconstructions=True,
                full_cube_scalar_and_vector_replay=True, uniform_linear_recurrence_proved=False)


def run(output, moduli, seconds=15):
    if output.exists():
        raise ValueError('fresh immutable majority orientation report required')
    raw = SHARED_CATALOG.read_bytes()
    catalog = json.loads(raw)
    parents = [next(p for p in catalog['entries'] if p['modulus'] == m) for m in moduli]
    report = dict(status='finite_terminal_majority_orientation_in_progress',
        source_catalog_sha256=hashlib.sha256(raw).hexdigest(),
        verified_candidate_parent_portfolio=parents, records=[], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    for parent in parents:
        circuit = extract_circuit(parent)
        result = optimize(parent, circuit, seconds)
        point = result.pop('candidate', None)
        row = dict(modulus=parent['modulus'], parent_fingerprint=inverse_leaf_fingerprint(parent),
            circuit=circuit, orientation=result, old_rank=shared_leaf_rank(parent), candidate=None)
        if point is not None:
            row['constructed_rank'] = shared_leaf_rank(point)
            if shared_leaf_rank(point) < shared_leaf_rank(parent):
                scalar, vector = independent_check(point)
                point.update(verification=vector, metrics=metrics(point))
                row.update(candidate=point, independent_scalar_audit=scalar)
        report['records'].append(row)
        atomic_json(output, report)
        print('MAJORITY', parent['modulus'], result['status'], row.get('constructed_rank'),
              'strict_gain', row['candidate'] is not None, flush=True)
    report['status'] = 'finite_terminal_majority_orientation_complete'
    report['independent_replay'] = replay(report)
    atomic_json(output, report)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--moduli', type=int, nargs='+', default=[128, 256, 512, 1024, 2048, 4096])
    p.add_argument('--seconds', type=float, default=15)
    a = p.parse_args()
    run(a.output, a.moduli, a.seconds)
