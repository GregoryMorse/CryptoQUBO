"""Recover and exactly replay a physical max-Q lower bound on a fixed chart."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.fixed_chart_coefficient_dual import certificate, verify
from scripts.polish_streaming_fixed_leaf import atomic_json, features, side_residues, thresholds


def run(source, output):
    import gurobipy as gp
    start = time.monotonic()
    if output.exists():
        raise ValueError('fresh certificate output required')
    d = json.loads(source.read_text()); L = d['left_basis']; R = d['right_basis']
    p = d['modulus']; n = len(L)+len(R); selected = d['selected_words']
    if (n > 20 or d['auxiliary_bits'] or d.get('target', 1) != 1
            or d.get('left_offset', 0) or d.get('right_offset', 0)):
        raise ValueError('reviewed finite native modular inverse chart required')
    words = sorted(set(d['known_constraint_words']))
    if len(words) > 60000:
        raise ValueError('bounded retained-row LP required')
    _, F = features(words, n); _, Z = features(selected, n)
    left = side_residues(L, p); right = side_residues(R, p)
    h = thresholds(words, left, right, len(L), p, 1)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env, gp.Model(env=env) as m:
        m.Params.Threads = 1; m.Params.TimeLimit = 18; m.Params.SoftMemLimit = 3
        m.Params.Method = 1; m.Params.FeasibilityTol = 1e-9
        q = m.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
        radius = m.addVar(lb=0)
        m.addConstr(q[:-1] <= radius); m.addConstr(q[:-1] >= -radius)
        inequalities = m.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, h.astype(float))
        zeros = m.addMConstr(Z.astype(float), q, gp.GRB.EQUAL, np.zeros(len(selected)))
        m.setObjective(radius, gp.GRB.MINIMIZE); m.optimize()
        if m.Status != gp.GRB.OPTIMAL:
            atomic_json(output, dict(status='unresolved_NOT_a_lower_bound', solver_status=m.Status))
            return
        proposed = certificate(list(zip(words, inequalities.Pi)), list(zip(selected, zeros.Pi)))
        exact = verify(proposed, L, R, p, selected)
        report = dict(format='cryptoqubo.exact-fixed-chart-physical-coefficient-bound.v1',
            status='exact_fixed_chart_coefficient_lower_bound_verified',
            modulus=p, left_basis=L, right_basis=R, variables=n,
            source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            required_zero_words=selected, numerical_LP_objective=float(m.ObjVal),
            exact_certificate=proposed, exact_replay=exact,
            solver_status_NOT_used_as_certificate=True,
            applies_to_other_zero_charts_or_radices=False,
            seconds=time.monotonic()-start, public_catalog_mutated=False)
    atomic_json(output, report)
    print(p, exact['rational_lower_bound'], exact['integer_coefficient_lower_bound'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    a = parser.parse_args(); run(a.source, a.output)
