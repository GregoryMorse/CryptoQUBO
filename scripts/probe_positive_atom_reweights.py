"""Cheap coefficient probe inside a verified positive-atom zero-set cone.

Positive integer atom multipliers preserve the whole Boolean zero set.
This scout does NOT attach a stale typed lift to a changed polynomial:
any improved material is explicitly an unpublished reweight proposal.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.certified_cell_program import FORMAT, coefficients
from compiler.butterfly_rewriter import program_for
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics)
from compiler.affine_port_lift_certificate import MATERIAL


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('fresh reviewed source-bound weight probe required')
    import gurobipy as gp
    started = time.monotonic()
    report = dict(status='positive_atom_weight_probe_running', source_catalog_sha256=sha(SHARED_CATALOG),
        cases=[], catalog_mutated=False, uniform_linear_compiler_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for modulus in (16384, 32768):
            leaf = compile_shared_inverse_leaf(modulus)
            n = leaf['variables']
            program = program_for(leaf)
            F = np.asarray([coefficients(dict(format=FORMAT, variables=n, atoms=[atom]))
                            for atom in program['atoms']], dtype=np.int64).T
            if not np.array_equal(F@np.ones(F.shape[1], dtype=np.int64), leaf['coefficients']):
                raise ValueError('per-atom exact polynomial columns do not reconstruct the source')
            row = dict(modulus=modulus, source_fingerprint=inverse_leaf_fingerprint(leaf),
                variables=n, source_metrics=metrics(leaf), atom_count=F.shape[1],
                multiplier_range=[1, 8], unpublished_reweight_proposal=None)
            with gp.Model('positive_atom_coefficient_probe', env=env) as model:
                model.Params.OutputFlag = 0
                model.Params.Threads = 1
                model.Params.TimeLimit = 8
                model.Params.SoftMemLimit = .6
                w = model.addMVar(F.shape[1], lb=1, ub=8, vtype=gp.GRB.INTEGER)
                cap = model.addVar(lb=0, ub=row['source_metrics']['maxQ'], vtype=gp.GRB.INTEGER)
                model.addConstr(F@w <= cap)
                model.addConstr(F@w >= -cap)
                w.Start = np.ones(F.shape[1])
                cap.Start = row['source_metrics']['maxQ']
                model.setObjective((8*F.shape[1]+1)*cap+w.sum())
                model.optimize()
                row.update(solver_status=int(model.Status), solutions=int(model.SolCount),
                           seconds=float(model.Runtime), global_coefficient_optimality_proved=False)
                if model.SolCount:
                    values = np.rint(w.X).astype(np.int64)
                    if np.max(np.abs(w.X-values)) > 1e-5 or np.any((values < 1) | (values > 8)):
                        raise ValueError('weight incumbent is not an exact bounded positive integer vector')
                    q = F@values
                    row.update(best_maxQ=int(np.max(np.abs(q))), multipliers=list(map(int, values)))
                    if row['best_maxQ'] < row['source_metrics']['maxQ']:
                        weighted = copy.deepcopy(program)
                        for atom, factor in zip(weighted['atoms'], values):
                            atom['weight'] = atom.get('weight', 1)*int(factor)
                        if coefficients(weighted) != list(map(int, q)):
                            raise ValueError('weighted positive IR does not reconstruct the exact incumbent')
                        material = {k: copy.deepcopy(leaf[k]) for k in MATERIAL}
                        material['coefficients'] = list(map(int, q))
                        row['unpublished_reweight_proposal'] = dict(material=material,
                            certified_cell_program=weighted, source_zero_set_preserved_by_positive_multipliers=True,
                            requires_portable_reweight_certificate=True, stale_affine_port_lift_NOT_attached=True)
            report['cases'].append(row)
            atomic_json(output, report)
            print('ATOM_WEIGHT_PROBE', modulus, row.get('best_maxQ'), row['source_metrics']['maxQ'], flush=True)
    report.update(status='finite_positive_atom_weight_probe_finished', seconds=time.monotonic()-started)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
