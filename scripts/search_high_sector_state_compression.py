"""Collectively replace equal half-modulus states by parity coordinates.

This is an arithmetic identity, not a QUBO-feasibility theorem. All thirteen
two/three-block partitions of four2048 states are tested with unbounded LP
feasibility first. Every port and affine offset stays counted. No old state is
silently retained and no hidden auxiliary or fixed-graph timeout proves UNSAT.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf, verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features, atomic_json
from scripts.search_trace_relation_window import solve_window, assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality


def sector_partitions():
    """Unlabelled set partitions: seven two-block and six three-block cases."""
    rows = []
    def visit(index, blocks):
        if index == 4:
            if len(blocks) in (2, 3):
                rows.append(tuple(tuple(block) for block in blocks))
            return
        for block in blocks:
            block.append(index); visit(index+1, blocks); block.pop()
        blocks.append([index]); visit(index+1, blocks); blocks.pop()
    visit(0, [])
    return tuple(sorted(rows, key=lambda row: (len(row), row)))


def grouped_case(partition):
    parent = class_problem(11, folded_high=True)
    m = parent['modulus']; half = m//2; k = parent['k']
    top = tuple(i for i in range(k, len(parent['masks'])) if parent['trace_weights'][i] == half)
    if len(top) != 4 or tuple(sorted(v for group in partition for v in group)) != tuple(range(4)):
        raise ValueError('an exact partition of the four half-modulus output states is required')
    if len(partition) not in (2, 3) or any(not group for group in partition):
        raise ValueError('only the thirteen finite two/three-block compression windows are allowed')
    keep = tuple(i for i in range(len(parent['masks'])) if i not in top)
    rows = []
    for old in parent['zero_rows']:
        row = [old[i] for i in keep]
        row += [sum(old[top[i]] for i in group) % 2 for group in partition]
        rows.append(row)
    g = len(rows[0]); trace = tuple(parent['trace_weights'][i] for i in keep)+(half,)*len(partition)
    right = tuple(parent['right_weights'][i] for i in keep)+(0,)*len(partition)
    for old, new in zip(parent['zero_rows'], rows):
        before = sum(a*b for a, b in zip(old, parent['trace_weights'])) % m
        after = sum(a*b for a, b in zip(new, trace)) % m
        if before != after:
            raise AssertionError('collective parity compression changed the decoded trace')
    selected = np.asarray([sum(int(v) << i for i, v in enumerate(row)) for row in rows], dtype=np.int64)
    if len(set(map(int, selected))) != 1 << k:
        raise AssertionError('compression merged distinct input witnesses')
    bits, F = features(np.arange(1 << g, dtype=np.uint64), g)
    u = (1+bits.astype(np.int64) @ np.asarray(right)) % m
    t = (parent['trace_offset']+bits.astype(np.int64) @ np.asarray(trace)) % m
    valid = (t-u)*u % m == 1
    if not np.all(valid[selected]):
        raise AssertionError('compressed teacher lost a modular inverse witness')
    # Zero coefficients are a container only, never offered as a feasible seed.
    problem = dict(parent, masks=tuple(range(g)), coefficients=(0,)*(g*(g+1)//2+1),
        zero_rows=rows, trace_weights=trace, right_weights=right,
        state_truth_words=tuple(sum(int(row[i]) << j for j, row in enumerate(rows)) for i in range(g)))
    case = dict(problem=problem, bits=bits, F=F.astype(float), integerF=F.astype(np.int64),
        valid=valid, selected=selected, family='collective_half_modulus_parity_state_compression',
        partition=tuple(map(tuple, partition)), removed_product_masks=tuple(parent['masks'][i] for i in top),
        arithmetic_source_dimension=len(parent['masks']))
    assert_counted_geometry(problem, 0)
    if copied_quality(compile_leaf(problem))[0] != 28+len(partition):
        raise AssertionError('compressed port count was misreported')
    verify_sector_witnesses(problem, compile_leaf(problem))
    return case


def run(shard, output, seconds=60, maximum_gauges=24):
    import gurobipy as gp
    if shard not in (0, 1) or not 1 <= seconds <= 90 or not 1 <= maximum_gauges <= 64:
        raise ValueError('finite guarded compression shard required')
    started = time.monotonic(); deadline = started+seconds; records = []; best = None
    proposals = [p for p in sector_partitions() if len(p) == shard+2]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for partition in proposals:
            if time.monotonic() >= deadline:
                break
            case = grouped_case(partition)
            limit = min(deadline, time.monotonic()+seconds/len(proposals))
            leaf, solves, proof = solve_window(case, env, limit, maximum_gauges=maximum_gauges)
            row = dict(partition=partition, fully_counted_variables=28+len(partition),
                       solves=solves, fixed_graph_negative_proof=proof)
            if leaf is not None:
                leaf['class_product_masks'] = []
                leaf['compressed_partition'] = partition
                row['COPY_quality'] = leaf['COPY_quality']
                if best is None or tuple(leaf['COPY_quality']) < tuple(best['COPY_quality']):
                    best = leaf
                    print(dict(event='verified_collective_state_compression', partition=partition,
                               quality=leaf['COPY_quality']), flush=True)
            records.append(row)
    result = dict(format='cryptoqubo.collective-sector-compression.v1', modulus=2048,
        shard=shard, records=records, tested=len(records), proposed=len(proposals),
        best_certificate=best, seconds=time.monotonic()-started,
        public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
        scope='Only fixed arithmetic-valid teacher graphs from two/three-block XOR groupings of the four equal half-modulus states. Absence of a positive is not global infeasibility.')
    atomic_json(output, result)
    print(dict(shard=shard, tested=len(records), best=best['COPY_quality'] if best else None), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shard', type=int, choices=(0, 1), required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--maximum-gauges', type=int, default=24)
    args = parser.parse_args()
    run(args.shard, args.output, args.seconds, args.maximum_gauges)
