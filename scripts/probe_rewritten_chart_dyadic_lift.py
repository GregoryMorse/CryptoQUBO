"""Test the changed, certified 29-port inverse basis at the next precision.

The old 30-port Count-DAG basis has already been exhausted in this cell
alphabet. This probe deliberately uses only the newly rewritten basis.
No catalog writes, raised native-cube guards, or coefficient solves.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.butterfly_rewriter import replay
from compiler.zero_chart_dyadic_lift import recognize
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, seconds):
    if output.exists():
        raise ValueError('fresh immutable rewritten-basis lift report required')
    report = json.loads(source.read_bytes())
    candidates = [row for row in report['records']
                  if row['candidate']['modulus'] == 8192
                  and row['candidate']['variables'] == 29]
    if len(candidates) != 1:
        raise ValueError('one independently audited changed 29-port basis required')
    row = candidates[0]
    for step in row['source_bound_steps']:
        replay(step['parent'], step['candidate'])
    parent = row['candidate']
    parent['verification'] = verify_shared_leaf_certificate(parent)
    result = recognize(parent, seconds=seconds, maximum_cells=4,
                       four_cell_bytes=1536 * 2**20)
    atomic_json(output, dict(status='changed_basis_lift_probe_complete',
        verified_parent=parent, recognition=result,
        public_catalog_mutated=False, uniform_linear_recurrence_proved=False))
    print('REWRITTEN_BASIS_LIFT', {k:v for k,v in result.items()
                                  if k != 'candidate'}, flush=True)
    if result['candidate'] is not None:
        print('POSITIVE', result['candidate']['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=55)
    a = p.parse_args()
    run(a.source, a.output, a.seconds)
