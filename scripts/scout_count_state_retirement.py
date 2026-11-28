"""Finite one/two-state intervention and exact observable refitting tournament."""
from pathlib import Path
import argparse
import collections
import itertools
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import verify
from compiler.count_state_retirement import trial
from sat_qubo.shared_inverse_leaf import binary_unit_decoder_ports
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds):
    if output.exists() or not 1 <= seconds <= 90:
        raise ValueError('fresh bounded state-retirement report required')
    parent = json.loads(source.read_bytes())['records'][0]['candidate']
    verify(parent); ports = binary_unit_decoder_ports(parent, 'right')
    if set(i for _, i, _ in ports) != set(range(parent['affine_count_dag']['free_inputs'])):
        raise ValueError('right input must remain a complete signed binary unit parameter')
    report = dict(status='finite_collective_count_retirement_in_progress', records=[],
        verified_candidate_parent_portfolio=[parent], attempts=0, outcomes={},
        public_catalog_mutated=False, solver_invoked=False, uniform_linear_recurrence_proved=False)
    deadline = time.monotonic() + seconds; outcomes = collections.Counter()
    axes = [g['carry_axes'][0] for g in parent['affine_count_dag']['gates']]
    completed = 0
    for size in (1, 2):
        exhausted = True
        for selected in itertools.combinations(axes, size):
            for bits in itertools.product((0, 1), repeat=size):
                if time.monotonic() >= deadline:
                    exhausted = False; break
                row = trial(parent, dict(zip(selected, bits))); outcomes[row['status']] += 1
                report['attempts'] += 1
                if row.get('candidate'):
                    report['records'].append(row)
                    print('COUNT_RETIREMENT_HIT', selected, bits, row['candidate']['variables'], row['candidate']['metrics'], flush=True)
            if not exhausted:
                break
        if exhausted:
            completed = size
        else:
            break
    report.update(status='finite_collective_count_retirement_complete' if completed == 2 else 'finite_collective_count_retirement_budget',
        outcomes=dict(outcomes), completely_enumerated_intervention_sizes=completed,
        global_infeasibility_proved=False)
    atomic_json(output, report)
    print('RETIREMENT_SUMMARY', report['attempts'], report['outcomes'], completed, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60); a = p.parse_args()
    run(a.source, a.output, a.seconds)
