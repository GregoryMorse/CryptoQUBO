"""Census exact residual prefixes, then resynthesize targeted collective windows."""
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
from compiler.collective_count_replacement import repair
from sat_qubo.shared_inverse_leaf import shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds=90):
    if output.exists() or not 1 <= seconds <= 120:
        raise ValueError('fresh bounded collective replacement report required')
    parent = json.loads(source.read_bytes())['records'][0]['candidate']; verify(parent)
    report = dict(status='finite_collective_replacement_in_progress', records=[],
        verified_candidate_parent_portfolio=[parent], census_attempts=0,
        census_outcomes={}, prefix_histogram={}, near_misses=[], repair_windows=[],
        public_catalog_mutated=False, solver_invoked=False, uniform_linear_recurrence_proved=False)
    deadline = time.monotonic() + seconds; outcomes = collections.Counter(); histogram = collections.Counter()
    axes = [g['carry_axes'][0] for g in parent['affine_count_dag']['gates']]
    misses = []; complete = 0
    for size in (1, 2):
        exhausted = True
        for selected in itertools.combinations(axes, size):
            for bits in itertools.product((0, 1), repeat=size):
                if time.monotonic() >= deadline:
                    exhausted = False; break
                forced = dict(zip(selected, bits)); row = trial(parent, forced)
                report['census_attempts'] += 1; outcomes[row['status']] += 1
                if row.get('candidate'):
                    report['records'].append(row)
                elif row.get('represented_low_bits') is not None:
                    histogram[row['represented_low_bits']] += 1
                    misses.append(dict(forced=sorted(forced.items()), bits=row['represented_low_bits'], variables=row['rebuilt_variables']))
            if not exhausted:
                break
        if not exhausted:
            break
        complete = size
    misses.sort(key=lambda x: (x['variables'], -x['bits'], x['forced']))
    report.update(census_outcomes=dict(outcomes), prefix_histogram=dict(histogram),
        near_misses=misses, completed_census_sizes=complete)
    atomic_json(output, report)
    print('PREFIX_CENSUS', report['census_attempts'], histogram, 'complete', complete, flush=True)
    seen_pairs = set()
    for near in sorted(misses, key=lambda x: (-x['bits'], x['variables'], x['forced'])):
        if time.monotonic() >= deadline or len(report['repair_windows']) >= 32:
            break
        if near['variables'] + 1 >= parent['variables']:
            continue
        pair = tuple(i for i, _ in near['forced'])
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)
        result = repair(parent, dict(near['forced']), deadline=min(deadline, time.monotonic() + 4))
        report['records'].extend(result.pop('records'))
        report['repair_windows'].append(result)
        atomic_json(output, report)
        print('REPLACEMENT_WINDOW', near, result, flush=True)
    report.update(status='finite_collective_replacement_verified' if report['records'] else 'finite_collective_replacement_no_positive',
        global_infeasibility_proved=False, seconds_budget=seconds)
    if report['records']:
        report['best_candidate'] = min((row['candidate'] for row in report['records']), key=shared_leaf_rank)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90); a = p.parse_args()
    run(a.source, a.output, a.seconds)
