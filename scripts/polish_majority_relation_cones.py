"""LP-first local relation-cone polishing; no full-cube feasibility MILP.

Each fixed majority relation may use ANY quadratic penalty zero on its eight
correct rows and at least one on its eight wrong rows. The assembled QUBO
is integer. Exact common-denominator cell certificates precede two full-cube
oracles. No truth-table change or unverified coefficient rounding is accepted.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import itertools
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from sat_qubo.shared_inverse_leaf import metrics, shared_leaf_rank, inverse_leaf_fingerprint
from compiler.majority_cell_orientation import cell_coefficients
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json


def local_features(arity=4):
    if not 1 <= arity <= 10:
        raise ValueError('explicit local cube budget of at most ten coordinates required')
    return np.asarray([[*((w >> i) & 1 for i in range(arity)),
        *((w >> i & 1) * (w >> j & 1) for i, j in itertools.combinations(range(arity), 2)), 1]
        for w in range(1 << arity)], dtype=np.int64)


def recover(values, q, maps, zeros, F, maximum_denominator=128):
    """Exact local integer inequalities and coefficientwise global assembly."""
    for d in range(1, maximum_denominator + 1):
        if any(not np.all(np.isfinite(row)) or np.max(np.abs(row), initial=0) * d >= 2**50 for row in values):
            continue
        nums = [np.rint(np.asarray(row) * d).astype(np.int64) for row in values]
        if any(np.any(f[z] @ row) or np.any(f[~z] @ row < d) for row, z, f in zip(nums, zeros, F)):
            continue
        assembled = np.zeros(len(q), dtype=np.int64)
        for row, mapping in zip(nums, maps):
            for k, at in enumerate(mapping):
                assembled[at] += row[k]
        if np.array_equal(assembled, np.asarray(q, dtype=np.int64) * d):
            return dict(denominator=d, cell_coefficients_numerators=[row.tolist() for row in nums],
                every_local_cube_row_exact=True, coefficientwise_global_assembly_exact=True)
    return None


def run(source, output, seconds=15, merge_selector_depth=-1):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh immutable cell-cone report required')
    data = json.loads(source.read_bytes()); row = data['records'][0]
    parent = row['candidate']; n = parent['variables']; width = len(parent['coefficients'])
    cells = copy.deepcopy(row['expanded_dag']['cells'])
    for cell in cells:
        cell['phase'] = row['orientation']['gauged_cell_phases'][str(cell['output'])]
    pairs = {pair: n + j for j, pair in enumerate(itertools.combinations(range(n), 2))}
    if merge_selector_depth not in (-1, 0, 1, 2):
        raise ValueError('explicit selector-window depth required')
    groups = [[cell] for cell in cells]
    if merge_selector_depth >= 0:
        selected = {cells[-1]['output'], cells[-2]['output']}
        by_output = {cell['output']: cell for cell in cells}
        for _ in range(merge_selector_depth):
            selected |= {i for at in list(selected) for i in by_output[at]['inputs'] if i in by_output}
        groups = [[cell for cell in cells if cell['output'] in selected]] + [
            [cell] for cell in cells if cell['output'] not in selected]
    maps = []; F = []; zeros = []; windows = []
    baseline = [0] * width
    for cell in cells:
        baseline = [a + b for a, b in zip(baseline,
            cell_coefficients(n, cell['output'], cell['inputs'], cell['phase']))]
    if baseline != parent['coefficients']:
        raise ValueError('source polynomial is not the stated literal cell sum')
    for group in groups:
        axes = sorted({i for cell in group for i in [*cell['inputs'], cell['output']]})
        at = {axis: j for j, axis in enumerate(axes)}
        f = local_features(len(axes)); F.append(f)
        valid = []
        for word in range(1 << len(axes)):
            valid.append(all((word >> at[cell['output']] & 1) == int(sum(
                (word >> at[i] & 1) ^ (cell['phase'] >> j & 1)
                for j, i in enumerate(cell['inputs'])) >= 2) for cell in group))
        zeros.append(np.asarray(valid))
        maps.append([*axes, *[pairs[tuple(sorted((axes[i], axes[j])))]
            for i, j in itertools.combinations(range(len(axes)), 2)], width - 1])
        windows.append(dict(axes=axes, source_cells=group, assignments=len(f), zeros=sum(valid)))
    stages = []; candidate = None; certificate = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model(env=env) as model:
            model.Params.Threads = 1; model.Params.TimeLimit = seconds
            model.Params.FeasibilityTol = 1e-9; model.Params.SoftMemLimit = 1
            local = [model.addMVar(f.shape[1], lb=-gp.GRB.INFINITY) for f in F]
            q = model.addMVar(width, lb=-gp.GRB.INFINITY)
            cap = model.addVar(lb=0)
            for i, (f, z) in enumerate(zip(F, zeros)):
                model.addMConstr(f[z].astype(float), local[i], gp.GRB.EQUAL, np.zeros(int(z.sum())))
                model.addMConstr(f[~z].astype(float), local[i], gp.GRB.GREATER_EQUAL, np.ones(int((~z).sum())))
            for j in range(width):
                model.addConstr(q[j] == gp.quicksum(local[i][k] for i, mapping in enumerate(maps)
                    for k, at in enumerate(mapping) if at == j))
            model.addConstr(q <= cap); model.addConstr(q >= -cap)
            model.setObjective(cap); model.optimize()
            stages.append(dict(stage='continuous_local_relation_cones', solver_status=model.Status,
                numerical_cap=None if not model.SolCount else float(cap.X)))
            if model.SolCount:
                for variable in q.tolist():
                    variable.VType = gp.GRB.INTEGER
                cap.VType = gp.GRB.INTEGER
                model.addConstr(cap <= metrics(parent)['maxQ'])
                model.optimize()
                stages.append(dict(stage='integer_assembled_QUBO', solver_status=model.Status,
                    numerical_cap=None if not model.SolCount else float(cap.X)))
                if model.SolCount:
                    coefficients = list(map(int, np.rint(q.X)))
                    certificate = recover([a.X for a in local], coefficients, maps, zeros, F)
                    if certificate is not None:
                        point = copy.deepcopy(parent)
                        point.update(coefficients=coefficients,
                            source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent)),
                            construction='exact_rational_local_MAJ3_relation_cones_with_integer_global_QUBO')
                        for name in ('verification', 'metrics', 'independent_scalar_audit'):
                            point.pop(name, None)
                        if shared_leaf_rank(point) < shared_leaf_rank(parent):
                            candidate = point
    report = dict(status='finite_majority_relation_cone_polish_complete',
        source_path=source.as_posix(), source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        verified_candidate_parent_portfolio=[parent], stages=stages,
        records=[dict(candidate=None, exact_local_certificate=certificate, windows=windows)],
        merge_selector_depth=merge_selector_depth, public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    if candidate is not None:
        scalar, vector = independent_check(candidate, maximum_variables=24)
        candidate.update(verification=vector, metrics=metrics(candidate))
        report['records'][0].update(candidate=candidate, independent_scalar_audit=scalar)
    atomic_json(output, report)
    print('CONE', stages, 'strict_gain', candidate is not None,
          None if candidate is None else metrics(candidate), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--seconds', type=float, default=15)
    p.add_argument('--merge-selector-depth', type=int, choices=(-1, 0, 1, 2), default=-1)
    a = p.parse_args(); run(a.source, a.output, a.seconds, a.merge_selector_depth)
