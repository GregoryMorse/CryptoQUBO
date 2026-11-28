"""Independent native-core/orbit replay of a symbolic integer-root compiler proof."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import verify as verify_roots
from compiler.free_high_orbit_proof import verify as verify_orbit
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds=150):
    if output.exists():
        raise ValueError('fresh immutable independent compiler-core audit required')
    report = json.loads(source.read_bytes()); point = copy.deepcopy(min((r['candidate'] for r in report['records'] if r.get('candidate')), key=shared_leaf_rank))
    root = verify_roots(point); n = point['variables']; _, linear, pairs = _zero_auxiliary_terms(point['coefficients'], n)
    free = [i for i in range(n) if not linear[i] and not any(v for (a, b), v in pairs.items() if i in (a, b))]
    point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=free)
    began = time.monotonic(); native = verify_orbit(point, deadline=began + seconds)
    if root['all_zero_words'] != native['all_zero_words'] or root['unit_pairs'] != native['unit_pairs']:
        raise ValueError('independent integer-root and complete native-core proofs disagree')
    point['verification'] = root
    result = dict(status='finite_affine_count_and_independent_core_verified', records=[dict(candidate=point)],
        verified_candidate_parent_portfolio=report['verified_candidate_parent_portfolio'],
        source_orientation_report=source.as_posix(), root_proof=root, independent_native_core_proof=native,
        audit_seconds=time.monotonic() - began, public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    atomic_json(output, result)
    print('INDEPENDENT_COUNT_CORE', n, native['core_assignments_enumerated'], native['unit_pairs'], 'seconds', result['audit_seconds'], flush=True)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=150); a = p.parse_args(); run(a.source, a.output, a.seconds)
