"""Prescreen eight low-unit branches for signed-retired-majority carry recipes.

The global carry is restricted to one of eight signed majority functions of
the three retired teacher bits, separately in each low-unit branch. Tiny LPs
screen branch options. Only exact Farkas certificates remove an option.
Branch feasibility is NOT a global joined QUBO or a new modular leaf.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from scripts.retire_shared_half_state_triple import make_case
from scripts.search_functional_two_state_parity import geometry
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict, verify_farkas_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint


def screen(source, env):
    import gurobipy as gp
    case, projected, hints = make_case(source); k = case['raw_width']
    source_axes = projected['prefix_coordinate_source_axes']
    def order(j):
        w = source['right_weights'][source_axes[j]]
        return (w & -w).bit_length() - 1
    controls = sorted(range(k), key=order)[:3]
    branches = case['parents'][:, controls] @ (1 << np.arange(3))
    retired = np.column_stack(hints[1:4])
    pattern = retired @ np.asarray([1, 2, 4]); records = []
    for branch in range(8):
        indices = np.flatnonzero(branches == branch)
        local = geometry(case['parents'][indices], case['labels'][indices], 'first_bit')
        F = local['matrix'].astype(np.int64); rhs = local['threshold'].astype(np.int64)
        rows = len(indices); candidates = {}
        for phase in range(8):
            choices = np.asarray([int((int(w) ^ phase).bit_count() >= 2) for w in pattern[indices]])
            key = tuple(map(int, choices))
            candidates.setdefault(key, []).append(phase)
        rec = dict(branch=branch, full_parent_row_indices=list(map(int, indices)),
            parents=local['parents'].tolist(), labels=local['labels'].tolist(), options=[])
        with gp.Model('signed_majority_branch_option', env=env) as model:
            model.Params.Threads = 1; model.Params.Method = 1; model.Params.TimeLimit = 2
            model.Params.FeasibilityTol = 1e-9; model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
            model.Params.SoftMemLimit = .5
            q = model.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
            gap = model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))
            selected = local['labels'] * rows + np.arange(rows)
            zero = model.addMConstr(F[selected].astype(float), q, gp.GRB.EQUAL, np.zeros(rows))
            model.setObjective(0); model.update(); equations = zero.tolist(); variables = q.tolist()
            for choices, phases in candidates.items():
                new = (local['labels'] + 2 * np.asarray(choices)) * rows + np.arange(rows)
                for i in np.flatnonzero(selected != new):
                    before, after = F[selected[i]], F[new[i]]
                    for j in np.flatnonzero(before != after):
                        model.chgCoeff(equations[i], variables[j], float(after[j]))
                selected = new; model.optimize(); proof = None
                if model.Status == gp.GRB.INFEASIBLE:
                    proof = recover_farkas_conflict(F, rhs, F, selected, gap.FarkasDual, zero.FarkasDual,
                        kernel_support_limit=128, kernel_feature_limit=256)
                    if proof is not None:
                        proof['strict_integer_contradiction'] = verify_farkas_conflict(F, rhs, F, proof,
                            maximum_bigint_features=256)
                rec['options'].append(dict(phases=phases, choices=list(choices), numeric_status=model.Status,
                    exact_negative=proof, allowed_for_global_join=proof is None))
        records.append(rec)
    return dict(status='finite_signed_majority_branch_screen_complete', modulus=source['modulus'],
        source_parent=source, parent_fingerprint=inverse_leaf_fingerprint(source),
        full_parents=case['parents'].tolist(), full_labels=case['labels'].tolist(),
        retired_teacher_patterns=list(map(int, pattern)), raw_width=k, control_parent_axes=controls,
        control_source_axes=[source_axes[j] for j in controls], branch_ids=list(map(int, branches)),
        branches=records, allowed_counts=[sum(o['allowed_for_global_join'] for o in r['options']) for r in records],
        public_catalog_mutated=False, branch_feasibility_is_NOT_global_QUBO_feasibility=True,
        uniform_linear_compiler_proved=False)


def replay(report):
    parents = np.asarray(report['full_parents']); labels = np.asarray(report['full_labels'])
    controls = report['control_parent_axes']; pattern = report['retired_teacher_patterns']
    if inverse_leaf_fingerprint(report['source_parent']) != report['parent_fingerprint']:
        raise ValueError('branch source identity changed')
    if (len(controls) != 3 or len(set(controls)) != 3 or any(not 0 <= i < report['raw_width'] for i in controls)
            or len(pattern) != len(parents) or any(not 0 <= w < 8 for w in pattern)):
        raise ValueError('branch control or retired-state pattern changed')
    branch_ids = parents[:, controls] @ (1 << np.arange(3))
    if branch_ids.tolist() != report['branch_ids'] or [b['branch'] for b in report['branches']] != list(range(8)):
        raise ValueError('branch partition changed')
    for branch in report['branches']:
        ids = branch['full_parent_row_indices']
        if (ids != list(map(int, np.flatnonzero(branch_ids == branch['branch'])))
                or parents[ids].tolist() != branch['parents'] or labels[ids].tolist() != branch['labels']
                or sorted(p for o in branch['options'] for p in o['phases']) != list(range(8))):
            raise ValueError('branch rows or signed-majority grammar narrowed')
        case = geometry(branch['parents'], branch['labels'], 'first_bit')
        F = case['matrix'].astype(np.int64); rhs = case['threshold'].astype(np.int64)
        for option in branch['options']:
            if any(option['choices'] != [int((pattern[i] ^ p).bit_count() >= 2) for i in ids] for p in option['phases']):
                raise ValueError('branch carry is not its stated signed-majority recipe')
            proof = option.get('exact_negative')
            if option['allowed_for_global_join'] != (proof is None):
                raise ValueError('branch option excluded without exact evidence')
            if proof is not None:
                if verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256) != proof['strict_integer_contradiction']:
                    raise ValueError('branch Farkas certificate changed')
                selected = (case['labels'] + 2 * np.asarray(option['choices'])) * case['rows'] + np.arange(case['rows'])
                if not set(proof['zero_rows']) <= set(map(int, selected)):
                    raise ValueError('branch proof rejected a different selected carry recipe')
    return dict(all_branch_option_removals_exact=True, global_join_NOT_proved=True)


def run(modulus, output):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh immutable branch recipe screen required')
    started = time.monotonic(); source = compile_shared_inverse_leaf(modulus)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = screen(source, env)
    result['seconds'] = time.monotonic() - started
    result['replay'] = replay(result); atomic_json(output, result)
    print('BRANCH_RECIPES', modulus, result['allowed_counts'], 'seconds', result['seconds'], flush=True)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, choices=(2048, 4096), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output)
