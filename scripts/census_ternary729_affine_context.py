#!/usr/bin/env python3
"""Exact read-port quotient of the 729 Hensel correction, before QUBO search.

Find C = affine(existing Boolean coordinates) + f(read ports) over GF(3).
This is tiny exact linear algebra, not a search over quadratic coefficients.
ALL 256 inherited aliases are retained: a negative census is restricted to
this stronger context grammar, not the ANY-162 contract or general leaves.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_ternary729_joint_lift_cell import prefix_table
from scripts.polish_streaming_fixed_leaf import atomic_json

PORT_NAMES = ('a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i',
              'Mt', 'Mu', 'Ztu', 'H1', 'H2')


def solve_mod3(matrix, target):
    """Canonical particular solution and nullspace, integer elimination only."""
    matrix = np.asarray(matrix, dtype=np.int64)
    target = np.asarray(target, dtype=np.int64)
    if matrix.ndim != 2 or target.shape != (len(matrix),):
        raise ValueError('malformed finite-field system')
    width = matrix.shape[1]
    work = np.column_stack((matrix % 3, target % 3))
    pivots = []
    row = 0
    for col in range(width):
        candidates = np.flatnonzero(work[row:, col])
        if not len(candidates):
            continue
        chosen = row + int(candidates[0])
        work[[row, chosen]] = work[[chosen, row]]
        work[row] = (work[row] * int(work[row, col])) % 3
        factors = work[:, col].copy()
        factors[row] = 0
        work = (work - factors[:, None] * work[row]) % 3
        pivots.append(col)
        row += 1
        if row == len(work):
            break
    if np.any((np.all(work[:, :width] == 0, axis=1)) & (work[:, width] != 0)):
        return None
    particular = np.zeros(width, dtype=np.int64)
    particular[pivots] = work[:len(pivots), width]
    nullspace = []
    for free in (col for col in range(width) if col not in pivots):
        vector = np.zeros(width, dtype=np.int64)
        vector[free] = 1
        vector[pivots] = (-work[:len(pivots), free]) % 3
        nullspace.append(vector)
    if np.any((matrix @ particular - target) % 3):
        raise AssertionError('particular solution failed independent substitution')
    if any(np.any(matrix @ vector % 3) for vector in nullspace):
        raise AssertionError('nullspace failed independent substitution')
    return particular, nullspace


def context_model(inputs, target, read_ports):
    inputs = np.asarray(inputs, dtype=np.int64)
    target = np.asarray(target, dtype=np.int64)
    if inputs.ndim != 2 or target.shape != (len(inputs),):
        raise ValueError('malformed correction chart')
    if tuple(sorted(set(read_ports))) != tuple(read_ports):
        raise ValueError('read ports must be distinct and increasing')
    features = np.column_stack((np.ones(len(inputs), dtype=np.int64), inputs))
    codes = inputs[:, read_ports] @ (1 << np.arange(len(read_ports)))
    observed, first, inverse = np.unique(codes, return_index=True, return_inverse=True)
    anchors = first[inverse]
    result = solve_mod3(features - features[anchors], target - target[anchors])
    if result is None:
        return None
    labels, nullspace = result
    residual = (target - features @ labels) % 3
    table = [-1] * (1 << len(read_ports))
    for code, index in zip(observed, first):
        table[int(code)] = int(residual[index])
    if not np.array_equal(residual, np.asarray(table)[codes]):
        raise AssertionError('context function is not constant on its fibers')
    return dict(read_ports=list(read_ports), affine_labels=labels.tolist(),
                context_values=table, affine_nullspace=[v.tolist() for v in nullspace],
                observed_context_words=len(observed), exact_rows_verified=len(inputs))


def census(seconds=40, max_ports=6, max_models=64):
    if not 0 < seconds <= 90 or not 0 <= max_ports <= 8 or not 1 <= max_models <= 4096:
        raise ValueError('bounded context census required')
    began = time.monotonic()
    inputs, target, _features, groups = prefix_table()
    report = dict(format='cryptoqubo.ternary729-affine-context.v1', status='unknown',
                  scope='ALL256 aliases of the frozen243 prefix, modulo GF3 affine context',
                  parent_semantic_groups=len(groups), levels=[], models=[],
                  global_leaf_infeasibility_proved=False, uniform_recurrence_proved=False)
    for width in range(max_ports + 1):
        level = dict(read_ports=width, tested=0, feasible=0, complete=True)
        for ports in itertools.combinations(range(inputs.shape[1]), width):
            if time.monotonic() - began >= seconds:
                level['complete'] = False
                break
            model = context_model(inputs, target, ports)
            level['tested'] += 1
            if model is not None:
                level['feasible'] += 1
                if len(report['models']) < max_models:
                    model['port_names'] = [PORT_NAMES[i] for i in ports]
                    report['models'].append(model)
        report['levels'].append(level)
        if level['feasible']:
            report.update(status='exact_context_found', minimum_read_ports=width,
                          minimum_read_ports_proved=level['complete'],
                          all_minimum_contexts_stored=level['complete'] and level['feasible'] <= max_models)
            break
        if not level['complete']:
            break
    else:
        report['status'] = 'no_context_in_specified_ALL_alias_read_port_grammar'
    report['seconds'] = time.monotonic() - began
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds', type=float, default=40)
    parser.add_argument('--max-ports', type=int, default=6)
    parser.add_argument('--max-models', type=int, default=64)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = census(args.seconds, args.max_ports, args.max_models)
    atomic_json(args.output, result)
    print({key: result[key] for key in ('status', 'seconds')})
