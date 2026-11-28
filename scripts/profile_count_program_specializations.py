"""Measure a finite count compiler's actual width profile, without extrapolation."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_program_specialization import specialize
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output):
    if output.exists():
        raise ValueError('fresh immutable finite specialization profile required')
    parent = json.loads(source.read_bytes())['records'][0]['candidate']
    report = dict(status='finite_count_specialization_profile_in_progress', records=[],
        verified_candidate_parent_portfolio=[parent], public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    for r in range(3, parent['modulus'].bit_length()):
        point = specialize(parent, 1 << r)
        report['records'].append(dict(exponent=r, candidate=point,
            free_inputs=point['affine_count_dag']['free_inputs'], cells=len(point['affine_count_dag']['gates'])))
        atomic_json(output, report)
        print('SPECIALIZE', r, point['variables'], len(point['affine_count_dag']['gates']), point['metrics'], flush=True)
    report['status'] = 'finite_count_specialization_profile_verified'
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output)
