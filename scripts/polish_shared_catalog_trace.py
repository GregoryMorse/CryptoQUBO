"""Optimize the shared finite core separately from its optional COPY wrapper.

Full cube audits, offsets, unit coverage and every original source port remain
mandatory. A better shared core never masquerades as a better disjoint entry.
"""
from pathlib import Path
import argparse
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_catalog_trace_window import catalog_folded_case
from scripts.search_trace_relation_window import solve_window
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(modulus, output, seconds=60):
    import gurobipy as gp
    if modulus not in (1024, 2048) or not 1 <= seconds <= 90:
        raise ValueError('finite shared1024/2048 objective probe required')
    started = time.monotonic(); case = catalog_folded_case(modulus)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        leaf, solves, proof = solve_window(case, env, started+seconds,
            maximum_gauges=128, integer_seconds=5, objective='shared')
    report = dict(format='cryptoqubo.shared-trace-objective.v1', modulus=modulus,
        best_certificate=leaf, solves=solves, fixed_graph_negative_proof=proof,
        seconds=time.monotonic()-started, public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,
        scope='One audited shared catalog teacher graph. COPY/offset wrapper quality recorded separately; not a disjoint-radix or complete factoring count.')
    atomic_json(output, report)
    print(dict(modulus=modulus, shared_variables=leaf['variables'] if leaf else None,
        metrics=leaf['metrics'] if leaf else None,
        COPY_quality=leaf['COPY_quality'] if leaf else None), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(1024, 2048), required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60)
    a = p.parse_args(); run(a.modulus, a.output, a.seconds)
