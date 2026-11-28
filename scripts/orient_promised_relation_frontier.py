"""Source-bound exact coordinate-gauge polish of verified relation-cell leaves."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.audit_8192_native_quotient import choose_gauge
from compiler.promised_terminal_relation import audit
from compiler.free_high_orbit_proof import verify
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, inverse_leaf_fingerprint, metrics
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(report):
    parents = {inverse_leaf_fingerprint(p): p for p in report['verified_candidate_parent_portfolio']}
    for row in report['records']:
        source = parents[row['source_fingerprint']]
        expected = complement_shared_leaf(source, row['gauge_word'])
        if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(row['candidate']):
            raise ValueError('source-bound relation coordinate gauge changed')
        verify(row['candidate'])
    return dict(source_bound_coordinate_reconstructions=len(report['records']), exact_global_proofs_replayed=True)


def run(source, output):
    if output.exists():
        raise ValueError('fresh immutable relation gauge report required')
    data = json.loads(source.read_bytes()); original = data['verified_candidate_parent_portfolio'][0]
    report = dict(status='finite_promised_relation_gauge_in_progress', records=[],
        verified_candidate_parent_portfolio=[], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    for row in data['records']:
        parent = row['candidate']; proof = audit(original, parent)
        score, cases = choose_gauge(parent, proof['all_zero_words'])
        point = complement_shared_leaf(parent, score[-1])
        point.update(relation_cell_metadata_is_before_complement=True,
            source_ungauged_relation_fingerprint=inverse_leaf_fingerprint(parent),
            selected_relation_complement_gauge_word=score[-1],
            global_minimality_proved=False, uniform_linear_recurrence_proved=False)
        point['verification'] = verify(point); point['metrics'] = metrics(point)
        report['verified_candidate_parent_portfolio'].append(parent)
        report['records'].append(dict(candidate=point, source_fingerprint=inverse_leaf_fingerprint(parent),
            gauge_word=score[-1], zero_and_single_flip_gauges_tested=cases,
            fixed_coupling_lower_bound=4 * metrics(parent)['maxJ'],
            globally_optimal_raw_cap_within_this_exact_energy_gauge_class=(metrics(point)['maxQ'] == 4 * metrics(parent)['maxJ'])))
        atomic_json(output, report)
        print('RELATION_GAUGE', point['variables'], point['metrics'], 'cases', cases, flush=True)
    report['status'] = 'finite_promised_relation_gauge_verified'; atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output)
