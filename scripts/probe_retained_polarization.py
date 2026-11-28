"""Linearize two-count geometry by its quadratic-map differential.

For q(a)=sum(i<j) q_ij*a_i*a_j and d=a XOR b,
 q(a) XOR q(b) = q(d) XOR sum_i a_i*sum(j!=i)q_ij*d_j.
Thus fixing d reduces joint geometry to exact GF(2) linear algebra, not a
quadratic SAT solve. The bounded d grammar is explicitly recorded; failure
there is not full-family infeasibility. LP/ILP heights remain separate.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.search_retained_geometry_height import (
    packed, height_system, recover_height_cut, solve_heights)
from scripts.search_retained_joint_geometry import verify_joint_counts
from scripts.polish_streaming_fixed_leaf import atomic_json


def quadratic_value(Q, mask):
    value = 0
    for i in range(len(Q)):
        if mask >> i & 1:
            for j in range(i + 1, len(Q)):
                if mask >> j & 1: value ^= Q[i][j]
    return value


def differential_solution(Q, linear, target, difference):
    n = len(Q); differential = []
    for i in range(n):
        value = 0
        for j in range(n):
            if difference >> j & 1: value ^= Q[i][j]
        differential.append(value)
    columns = [*differential, *linear]
    basis = {}; kernel = []
    for i, column in enumerate(columns):
        vector = column; provenance = 1 << i
        while vector:
            p = vector.bit_length() - 1
            if p not in basis: basis[p] = (vector, provenance); break
            v, code = basis[p]; vector ^= v; provenance ^= code
        if not vector: kernel.append(provenance)
    rhs = target ^ quadratic_value(Q, difference); solution = 0
    while rhs:
        p = rhs.bit_length() - 1
        if p not in basis: return None
        value, code = basis[p]; rhs ^= value; solution ^= code
    return solution, kernel


def odd_mask(form):
    return sum((int(v) & 1) << j for j, v in enumerate(form[1:]))


def candidate_differences(arrays, meta, roots=None):
    n = arrays['inverse_numerator'].shape[1] - 1
    parent = arrays['A'].shape[1]
    bases = {0, *(1 << j for j in range(parent - 1))}
    masks = [odd_mask(row) for row in arrays['teacher_forms']]
    for subset in range(1 << len(masks)):
        value = 0
        for j, mask in enumerate(masks):
            if subset >> j & 1: value ^= mask
        bases.add(value)
    root_sha = None
    if roots is not None:
        bank = json.loads(roots.read_text())
        if bank['source_problem_sha256'] != meta['problem_sha256']:
            raise ValueError('Boolean-affine root catalog belongs to another physical care')
        for form in bank['root_coefficients']:
            if len(form) != parent: raise ValueError('root form width differs')
            bases.add(odd_mask(form))
        root_sha = hashlib.sha256(roots.read_bytes()).hexdigest()
    axes = [int(j) - 1 for j in arrays['retained_coefficient_axes']]
    values = set()
    for base in bases:
        for subset in range(1 << len(axes)):
            value = base
            for j, axis in enumerate(axes):
                if subset >> j & 1: value ^= 1 << axis
            if value >= 1 << n: raise ValueError('difference grammar escaped the actual coordinate space')
            values.add(value)
    return sorted(values, key=lambda v: (v.bit_count(), v)), dict(
        base_masks=len(bases), all_teacher_odd_mask_combinations=True,
        Boolean_affine_root_forms_sha256=root_sha,
        every_retained_coordinate_parity_subset=True,
        candidate_difference_masks=len(values), exhaustive_all_differences=False)


def run(source, output, *, roots=None, seconds=60, maximum_kernel=8):
    import gurobipy as gp
    started = time.monotonic(); deadline = started + seconds
    if not 1 <= seconds <= 150 or not 0 <= maximum_kernel <= 12: raise ValueError('bounded polarization probe required')
    if output.exists(): raise ValueError('fresh immutable polarization run required')
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}; meta = json.loads(str(f['metadata']))
    B = arrays['Bfull'][:, arrays['active_columns']]; M = arrays['inverse_numerator']; C = arrays['C_numerator']; n = len(M) - 1
    if (int(arrays['denominator']) != 1 or not np.array_equal(M @ B[arrays['count_minor']], np.eye(len(M), dtype=np.int64))
            or not np.array_equal(C, B @ M)):
        raise ValueError('exact unimodular count interpolation required')
    Q = [[0] * n for _ in range(n)]
    for (i, j), row in zip(combinations(range(n), 2), arrays['quadratic']): Q[i][j] = Q[j][i] = packed(row)
    linear = [packed(row) for row in arrays['linear']]; target = packed(arrays['target'])
    differences, grammar = candidate_differences(arrays, meta, roots)
    result = dict(format='cryptoqubo.retained-quadratic-polarization.v1',
        status='bounded_polarization_grammar_unfinished_NOT_infeasibility', grammar=grammar,
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), source_metadata=meta,
        statistics={}, feasible_differences=[], exact_height_cuts=[], height_queries=[],
        public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True, exist_ok=True); stats = Counter(); gain = None
    F, _ = height_system(C, np.zeros(len(M), dtype=np.int64)); axis = list(map(int, arrays['retained_coefficient_axes']))
    tested_pairs = set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('polarization_height_LP', env=env) as lp:
            lp.Params.OutputFlag = 0; lp.Params.Threads = 1; lp.Params.SoftMemLimit = .5
            lp.Params.Method = 1; lp.Params.DualReductions = 0; lp.Params.InfUnbdInfo = 1; lp.Params.FeasibilityTol = 1e-9
            H = lp.addMVar(len(M), lb=-gp.GRB.INFINITY); constraints = lp.addConstr(F.astype(float) @ H >= np.zeros(len(F))); lp.setObjective(0)
            for difference in differences:
                if time.monotonic() >= deadline: break
                stats['difference_queries'] += 1
                solved = differential_solution(Q, linear, target, difference)
                if solved is None: continue
                solution, kernel = solved; stats['feasible_difference_systems'] += 1
                result['feasible_differences'].append(dict(difference=difference, particular_solution=solution,
                                                           kernel=kernel, kernel_dimension=len(kernel)))
                if len(kernel) > maximum_kernel: stats['large_kernel_not_enumerated'] += 1; continue
                for subset in range(1 << len(kernel)):
                    if time.monotonic() >= deadline: break
                    vector = solution
                    for j, value in enumerate(kernel):
                        if subset >> j & 1: vector ^= value
                    a = vector & ((1 << n) - 1); b = a ^ difference; total_gamma = vector >> n
                    if a > b or (a, b, total_gamma) in tested_pairs: continue
                    tested_pairs.add((a, b, total_gamma)); stats['geometry_pairs'] += 1
                    expected = quadratic_value(Q, a) ^ quadratic_value(Q, b)
                    for j, value in enumerate(linear):
                        if total_gamma >> j & 1: expected ^= value
                    if expected != target: raise ValueError('polarization witness failed original quadratic equations')
                    parities = [B[arrays['count_minor'], 1:] @ np.asarray([mask >> j & 1 for j in range(n)], dtype=np.int64) % 2 for mask in (a, b)]
                    LP_points = []; range_ok = True
                    for P in parities:
                        if any(sum(w * int(p) for w, p in zip(cut['weights'], P)) > cut['bound'] for cut in result['exact_height_cuts']):
                            stats['exact_cached_height_rejections'] += 1; range_ok = False; break
                        _, rhs = height_system(C, P); constraints.RHS = rhs
                        lp.Params.TimeLimit = min(1, max(.01, deadline - time.monotonic())); lp.optimize(); stats['LP_queries'] += 1
                        if lp.Status == gp.GRB.INFEASIBLE:
                            cut = recover_height_cut(C, P, constraints.FarkasDual)
                            if cut is not None: result['exact_height_cuts'].append(dict(cut, rejected_minor_parities=P.tolist()))
                            range_ok = False; break
                        if not lp.SolCount: stats['LP_unresolved'] += 1; range_ok = False; break
                        LP_points.append(H.X.copy())
                    if not range_ok: continue
                    stats['range_feasible_geometry_pairs'] += 1
                    for first_gamma in range(1 << len(axis)):
                        if time.monotonic() >= deadline: break
                        gs = [first_gamma, first_gamma ^ total_gamma]; forms = []
                        for out in range(2):
                            g = np.asarray([gs[out] >> j & 1 for j in range(len(axis))], dtype=np.int64)
                            form, info = solve_heights(env, M, C, parities[out], g, axis, LP_points[out], seconds=min(.15, max(.01, deadline - time.monotonic())))
                            stats['integer_queries'] += 1
                            if form is None: break
                            forms.append(form)
                        if len(forms) == 2:
                            gain = verify_joint_counts(arrays, meta, forms)
                            result.update(status='exact_polarization_counts_REQUIRES_native_composition', **gain)
                            break
                    if gain is not None: break
                if gain is not None: break
                if stats['difference_queries'] % 1000 == 0:
                    result.update(statistics=dict(stats), seconds=time.monotonic() - started); atomic_json(output, result)
    if gain is None and stats['difference_queries'] == len(differences):
        result['status'] = 'bounded_difference_grammar_complete_NOT_general_count_infeasibility'
    result.update(statistics=dict(stats), seconds=time.monotonic() - started,
                  all_height_and_kernel_assignments_exhaustive=False)
    atomic_json(output, result)
    if meta['control'] and gain is None: raise ValueError('known positive polarization control failed')
    print({k: result.get(k) for k in ('status', 'statistics', 'outputs', 'seconds')}, flush=True); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'): p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--roots', type=Path); p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--maximum-kernel', type=int, default=8)
    a = p.parse_args(); run(a.source, a.output, roots=a.roots, seconds=a.seconds, maximum_kernel=a.maximum_kernel)
