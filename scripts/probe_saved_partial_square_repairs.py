#!/usr/bin/env python3
"""Finite repairs of saved almost-covered nonzero square curves.

Keep existing zero representatives, reopen only a small neighboring context,
and leave input zero for the independently audited <=1-bit completion. These
are restricted coefficient/chart tests, never general radix UNSAT claims.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_square_energy_descent import repair_point


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--release-groups', type=int, default=2)
    parser.add_argument('--seconds-per-point', type=float, default=20)
    parser.add_argument('--maximum-points', type=int, default=3)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if min(args.seconds_per_point, args.maximum_points, args.threads) <= 0 or args.release_groups < 0:
        parser.error('invalid finite budgets')
    data = json.loads(args.input.read_text())
    p = int(data['modulus'])
    candidates = [row for row in data['records'] if row.get('best_point')
                  and row['best_point'].get('approximately_zero_fibers', 0) >= p-3]
    candidates.sort(key=lambda row: row['best_sum_fiber_minima'])
    report = {'format': 'cryptoqubo.compact-square-probe.v1', 'modulus': p,
              'status': 'running', 'exhaustive': False, 'records': [], 'certificates': []}
    atomic_json(args.output, report)
    for row in candidates[:args.maximum_points]:
        certificate, diagnostic = repair_point(p, row['input_basis'], row['output_basis'],
            row['best_point'], timeout=args.seconds_per_point, threads=args.threads,
            release_groups=args.release_groups, omit_zero_fiber=True)
        report['records'].append({'input_basis': row['input_basis'],
                                  'output_basis': row['output_basis'], **diagnostic})
        if certificate is not None:
            report['certificates'].append(certificate)
            print(json.dumps({'event': 'verified_partial_repair', 'modulus': p,
                'total_variables': len(row['input_basis']) + len(row['output_basis'])
                                   + certificate['auxiliary_bits'],
                'maxQ': certificate['max_abs_coefficient']}), flush=True)
        atomic_json(args.output, report)
    report['status'] = 'finished_sample'
    atomic_json(args.output, report)


if __name__ == '__main__':
    main()
