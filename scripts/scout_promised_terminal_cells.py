"""One-shot local LPs for combined terminal observables, with context and gauges."""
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
from compiler.promised_terminal_relation import terminal_groups, context, care_for, local_cell, construct, audit
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds=90, states=2, base_gauges='all'):
    if output.exists() or not 1 <= seconds <= 120:
        raise ValueError('fresh bounded promised-cell report required')
    parent = json.loads(source.read_bytes())['records'][0]['candidate']; verify(parent)
    report = dict(status='finite_promised_terminal_cells_in_progress',
        verified_candidate_parent_portfolio=[parent], records=[], attempts=0, outcomes={},
        cuts=[], public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    deadline = time.monotonic() + seconds; counts = collections.Counter(); seen = set()
    cases = [context(parent, p) for p in terminal_groups(parent, states)]
    report.update(terminal_states_per_group=states, base_gauge_policy=base_gauges)
    cases.sort(key=lambda c: (len(c['base_axes']), c['source_pair']))
    cache = {}
    # Exhaust all base-cut affine output gauges first. Then add one/two
    # existing context coordinates, with zero/single-coordinate gauges.
    for extra_count in (0, 1, 2):
        for case in cases:
            base = case['base_axes']; pool = [i for i in range(case['builder'].width)
                if i not in base and i not in case['high_axes']]
            pool.sort(key=lambda i: (i < case['builder'].inputs, i))
            if len(base) + extra_count > 10:
                continue
            for extra in itertools.combinations(pool, extra_count):
                axes = [*base, *extra]
                gauges = [0, *(1 << j for j in range(len(axes)))]
                if base_gauges == 'small':
                    gauges.extend((1 << a) | (1 << b) for a, b in itertools.combinations(range(len(axes)), 2))
                elif extra_count == 0 and base_gauges == 'all':
                    gauges = range(1 << len(axes))
                for gauge in gauges:
                    if time.monotonic() >= deadline or len(report['records']) >= 4:
                        break
                    care = care_for(case, axes, gauge); key = (len(axes), tuple(sorted(care.items())))
                    report['attempts'] += 1
                    if key not in cache:
                        cache[key] = local_cell(len(axes), care, seconds=min(1, max(.01, deadline - time.monotonic())))
                    result = cache[key]; counts[result['status']] += 1
                    if result.get('candidate') is None:
                        continue
                    cell = dict(result['candidate'], output_affine_gauge=gauge)
                    point = construct(parent, case, axes, cell); identity = inverse_leaf_fingerprint(point)
                    if identity in seen:
                        continue
                    seen.add(identity)
                    point['verification'] = audit(parent, point, deadline=deadline + 12)
                    report['records'].append(dict(candidate=point, source_pair=case['source_pair'],
                        context_axes=list(extra), affine_output_gauge=gauge))
                    print('PROMISED_RELATION_HIT', case['source_pair'], axes, gauge,
                        point['variables'], point['metrics'], flush=True)
                    atomic_json(output, report)
                report['cuts'].append(dict(source_pair=case['source_pair'], axes=axes,
                    extra_context_count=extra_count))
                if time.monotonic() >= deadline or len(report['records']) >= 4:
                    break
            if time.monotonic() >= deadline or len(report['records']) >= 4:
                break
        if time.monotonic() >= deadline or len(report['records']) >= 4:
            break
    report.update(status='finite_promised_terminal_cells_verified' if report['records'] else 'finite_promised_terminal_cells_no_positive',
        outcomes=dict(counts), cached_distinct_local_problems=len(cache),
        numerical_LP_screens_are_NOT_exact_infeasibility_proofs=True,
        global_infeasibility_proved=False)
    if report['records']:
        report['best_candidate'] = min((r['candidate'] for r in report['records']), key=shared_leaf_rank)
    atomic_json(output, report)
    print('PROMISED_CELL_SUMMARY', report['attempts'], dict(counts), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    p.add_argument('--states', type=int, choices=(2, 3, 4), default=2)
    p.add_argument('--base-gauges', choices=('all', 'single', 'small'), default='all'); a = p.parse_args()
    run(a.source, a.output, a.seconds, a.states, a.base_gauges)
