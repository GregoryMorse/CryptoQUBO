"""Finite 8192-to16384 compiler probe with typed proof replay and hard guards."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import recognize
from compiler.count_program_dyadic_lift import lower
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds, pair_mib=384):
    if output.exists():
        raise ValueError('fresh immutable finite count lift report required')
    report = json.loads(source.read_bytes())
    parent = report['records'][0]['candidate']
    if parent['modulus'] != 8192 or parent['variables'] != 30:
        raise ValueError('reviewed finite8192 count-DAG parent required')
    if pair_mib not in (384, 1536):
        raise ValueError('explicit finite pair-table budget required')
    result = recognize(parent, seconds=seconds, maximum_cells=4, four_cell_bytes=pair_mib * 2**20)
    child = result.pop('candidate')
    point = lower(parent, child) if child is not None else None
    atomic_json(output, dict(status='finite_count_lift_verified' if point else 'finite_count_lift_no_positive',
        verified_candidate_parent_portfolio=[parent], records=[dict(candidate=point)],
        recognition=result, solver_invoked=False, public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False))
    print('COUNT_LIFT', point['metrics'] if point else result, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--pair-mib', type=int, choices=(384, 1536), default=384); a = p.parse_args()
    run(a.source, a.output, a.seconds, a.pair_mib)
