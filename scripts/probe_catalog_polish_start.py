"""Replay a verified catalog MIP start and locate pre-root processing delays."""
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
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import features, side_residues, thresholds, atomic_json


def run(cache, output):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh diagnostic required')
    entries = load_modular_cache(cache)
    result = dict(status='catalog_MIP_start_diagnostic_running', cache_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
                  cases=[], catalog_mutated=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for modulus in (71, 73):
            entry = entries[modulus, 1, False]
            L, R = entry[2], entry[3]
            width = len(L)+len(R)
            q0 = np.asarray(entry[6], dtype=np.int64)
            zero_words = sorted(a | (b << len(L)) for a, b, _ in entry[5])
            _, Z = features(zero_words, width)
            words = np.linspace(0, (1 << width)-1, 2048, dtype=np.uint64)
            _, F = features(words, width)
            rhs = thresholds(words, side_residues(L, modulus), side_residues(R, modulus), len(L), modulus, 1)
            if np.any(Z.astype(np.int64)@q0) or np.any(F.astype(np.int64)@q0 < rhs):
                raise ValueError('catalog start is not actually feasible for the finite model')
            bound = int(np.max(np.abs(q0)))
            for presolve in (-1, 0):
                began = time.monotonic()
                with gp.Model('catalog_exact_incumbent_start_diagnostic', env=env) as model:
                    p = model.Params
                    p.Threads = 1; p.SoftMemLimit = 2; p.Method = 1; p.Seed = 1315; p.MIPFocus = 1
                    p.Presolve = presolve; p.TimeLimit = 3; p.SolutionLimit = 1; p.StartNodeLimit = 0
                    p.OutputFlag = 1; p.LogToConsole = 0
                    p.LogFile = str(output.with_name(f'prime{modulus}_presolve{presolve}.gurobi.log'))
                    q = model.addMVar(len(q0), lb=-bound, ub=bound, vtype=gp.GRB.INTEGER)
                    t = model.addVar(lb=0, ub=bound, vtype=gp.GRB.INTEGER)
                    model.addConstr(q <= t); model.addConstr(q >= -t); model.setObjective(t)
                    model.addMConstr(Z.astype(float), q, gp.GRB.EQUAL, np.zeros(len(Z)))
                    model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, rhs)
                    q.Start = q0; t.Start = bound; model.update()
                    if not np.array_equal(q.Start, q0) or t.Start != bound:
                        raise ValueError('optimizer did not receive every exact integer start value')
                    model.optimize()
                    row = dict(modulus=modulus, presolve=presolve, exact_start_values_received=True,
                               exact_start_finite_feasibility_replayed=True, solver_status=int(model.Status),
                               solutions=int(model.SolCount), model_seconds=float(model.Runtime),
                               total_seconds=time.monotonic()-began, source_maxQ=bound)
                    if model.SolCount:
                        Q = np.rint(q.X).astype(np.int64)
                        if np.any(Z.astype(np.int64)@Q) or np.any(F.astype(np.int64)@Q < rhs):
                            raise ValueError('diagnostic incumbent failed finite exact replay')
                        row['objective'] = float(model.ObjVal)
                    result['cases'].append(row)
                    atomic_json(output, result)
    result['status'] = 'catalog_MIP_start_diagnostic_finished_NOT_global_optimality'
    atomic_json(output, result)
    print(result['status'], [(r['modulus'], r['presolve'], r['solutions'], r['model_seconds']) for r in result['cases']], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    a = parser.parse_args(); run(a.cache, a.output)
