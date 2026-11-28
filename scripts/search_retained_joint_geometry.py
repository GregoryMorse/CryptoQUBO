"""Joint multi-output retained-count geometry, with separate LP/ILP heights.

Unlike independent old-state replacements, the new counts need only sum to
the complete carry modulo the original physical affine phase. No count is
required to equal a particular removed state or a previously found function.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.search_retained_geometry_height import (
    build_joint_geometry, height_system, timed_solve, recover_height_cut,
    add_height_cut, solve_heights)
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def verify_joint_counts(arrays, meta, counts):
    A = arrays['A']; old = arrays['old']; kept = meta['retained_teacher_indices']
    full = np.zeros((len(counts), arrays['Bfull'].shape[1]), dtype=np.int64)
    full[:, arrays['active_columns']] = np.asarray(counts)
    S = arrays['Bfull'] @ full.T
    if np.any((S < 0) | (S > 3)): raise ValueError('joint count range failed on complete care')
    outputs = [old[:, j] for j in kept] + [S[:, i] // 2 for i in range(len(counts))]
    if len(outputs) >= old.shape[1]: raise ValueError('joint count budget does not strictly save states')
    r = np.bitwise_xor.reduce(outputs, axis=0) ^ arrays['carry']
    phase = arrays['parent_inverse'] @ r[arrays['parent_minor']] % 2
    if not np.array_equal(A @ phase % 2, r): raise ValueError('joint count phase lost actual carry')
    inputs = A.shape[1] - 1; width = inputs + len(outputs)
    q = [0] * (width * (width + 1) // 2 + 1); equations = []
    for at, j in enumerate(kept):
        form = arrays['teacher_forms'][j]
        equations.append(dict(constant=int(form[0]), input_coefficients=list(map(int, form[1:])),
                              output_terms=[(at, -2)]))
    for out, form in enumerate(full):
        axes = [(j, int(v)) for j, v in enumerate(form[A.shape[1]:]) if v] + [(len(kept) + out, -2)]
        equations.append(dict(constant=int(form[0]), input_coefficients=list(map(int, form[1:A.shape[1]])),
                              output_terms=axes))
    for eq in equations:
        row = [*eq['input_coefficients'], *([0] * len(outputs))]
        for at, v in eq['output_terms']: row[inputs + at] += v
        q = [a + b for a, b in zip(q, adjacent_root_penalty(eq['constant'], row))]
    return dict(new_joint_counts=full.tolist(), outputs=len(outputs), physical_affine_phase=phase.tolist(),
                integer_equation_terms=equations, integer_cell=dict(coefficients=q),
                all_actual_care_ranges_and_carry_parity_verified=True,
                global_nonnegativity_by_integer_adjacent_root_identities=True,
                all_retained_states_counted_once=True)


def run(source, output, *, outputs=2, seconds=60, sat_seconds=8, integer_seconds=.5):
    import gurobipy as gp
    from pysat.solvers import Solver
    started = time.monotonic(); deadline = started + seconds
    if not 1 <= seconds <= 150 or not 1 <= outputs <= 3 or not .01 <= sat_seconds <= 15 or not .01 <= integer_seconds <= 2:
        raise ValueError('finite joint geometry/height resource budget required')
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}; meta = json.loads(str(f['metadata']))
    B = arrays['Bfull'][:, arrays['active_columns']]; M = arrays['inverse_numerator']; C = arrays['C_numerator']
    if (int(arrays['denominator']) != 1 or not np.array_equal(M @ B[arrays['count_minor']], np.eye(len(M), dtype=np.int64))
            or not np.array_equal(C, B @ M)):
        raise ValueError('exact unimodular count minor and care matrix required')
    if outputs >= meta['removed_mask'].bit_count(): raise ValueError('new cell budget must strictly improve the teacher')
    if output.exists(): raise ValueError('fresh immutable joint geometry/height run required')
    cnf, odd, gammas, parities, info = build_joint_geometry(arrays, meta, outputs=outputs)
    axes = list(map(int, arrays['retained_coefficient_axes']))
    result = dict(format='cryptoqubo.joint-retained-geometry-height.v1',
        status='joint_geometry_height_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), source_metadata=meta,
        new_count_cells=outputs, geometry=info, queries=[], exact_height_cuts=[], provisional_geometry_blockers=[],
        no_coefficient_cap_imposed=True, public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True, exist_ok=True); F, _ = height_system(C, np.zeros(len(M), dtype=np.int64)); gain = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('joint_height_LP', env=env) as lp, Solver(name='g4', bootstrap_with=cnf.clauses, with_proof=True) as sat:
            lp.Params.OutputFlag = 0; lp.Params.Threads = 1; lp.Params.SoftMemLimit = .5
            lp.Params.Method = 1; lp.Params.DualReductions = 0; lp.Params.InfUnbdInfo = 1; lp.Params.FeasibilityTol = 1e-9
            H = lp.addMVar(len(M), lb=-gp.GRB.INFINITY)
            constraints = lp.addConstr(F.astype(float) @ H >= np.zeros(len(F))); lp.setObjective(0)
            while time.monotonic() < deadline:
                before = time.monotonic(); state = timed_solve(sat, min(sat_seconds, max(.01, deadline - before)))
                record = dict(SAT_seconds=time.monotonic() - before, SAT_status='SAT' if state is True else 'UNSAT' if state is False else 'UNKNOWN')
                if state is not True:
                    result['queries'].append(record)
                    if state is False:
                        result['status'] = ('joint_geometry_master_exhausted_WITH_provisional_blocks_NOT_infeasibility'
                            if result['provisional_geometry_blockers'] else 'solver_reported_joint_geometry_UNSAT_REQUIRES_proof_replay')
                        file = output.with_suffix('.drup'); file.write_text('\n'.join(sat.get_proof()) + '\n')
                        result['proof_sha256'] = hashlib.sha256(file.read_bytes()).hexdigest()
                    break
                assignment = {abs(v): v > 0 for v in sat.get_model()}
                lit = lambda v: int(assignment[abs(v)] == (v > 0))
                records = []; forms = []; cut = None; pending = []
                for out in range(outputs):
                    a = np.asarray([lit(v) for v in odd[out]], dtype=np.int64)
                    g = np.asarray([lit(v) for v in gammas[out]], dtype=np.int64)
                    P = np.asarray([lit(v) for v in parities[out]], dtype=np.int64)
                    if not np.array_equal(M @ P % 2, np.r_[0, a]): raise ValueError('joint master minor parity mismatch')
                    item = dict(output=out, odd_coefficients=a.tolist(), retained_bit1=g.tolist(), minor_parities=P.tolist())
                    _, rhs = height_system(C, P); constraints.RHS = rhs
                    lp.Params.TimeLimit = min(2, max(.01, deadline - time.monotonic()))
                    before = time.monotonic(); lp.optimize(); item.update(LP_status=int(lp.Status), LP_seconds=time.monotonic() - before)
                    form = None
                    if lp.Status == gp.GRB.INFEASIBLE:
                        cut = recover_height_cut(C, P, constraints.FarkasDual)
                        if cut is not None: cut = dict(cut, rejected_minor_parities=P.tolist())
                    elif lp.SolCount:
                        before = time.monotonic(); form, ip = solve_heights(env, M, C, P, g, axes, H.X,
                            seconds=min(integer_seconds, max(.01, deadline - time.monotonic())))
                        item.update(ip, integer_seconds=time.monotonic() - before)
                    records.append(item); forms.append(form)
                    if form is None: pending.append((out, a, g))
                    if cut is not None or time.monotonic() >= deadline: break
                record['count_oracles'] = records
                if len(forms) == outputs and all(form is not None for form in forms):
                    gain = verify_joint_counts(arrays, meta, forms)
                    result.update(status='exact_joint_geometry_counts_REQUIRES_native_composition', **gain)
                elif cut is not None:
                    result['exact_height_cuts'].append(cut)
                    top = len(cnf.clauses)
                    try:
                        for out in range(outputs): add_height_cut(cnf, parities[out], cut)
                    except MemoryError:
                        result['status'] = 'joint_geometry_CNF_guard_NOT_infeasibility'; break
                    for clause in cnf.clauses[top:]: sat.add_clause(clause)
                else:
                    # Diversify one unresolved output, symmetrically on every
                    # output index. Such blockers NEVER support exact UNSAT.
                    if not pending: break
                    out, a, g = pending[0]; bits = [*a, *g]
                    for target in range(outputs):
                        blocker = [-v if b else v for v, b in zip(odd[target] + gammas[target], bits)]
                        cnf.clauses.append(blocker); sat.add_clause(blocker)
                    result['provisional_geometry_blockers'].append(dict(odd_coefficients=a.tolist(), retained_bit1=g.tolist()))
                result['queries'].append(record)
                result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses))
                atomic_json(output, result)
                if gain is not None: break
    file = output.with_suffix('.cnf')
    with file.open('w') as stream:
        stream.write(f'p cnf {cnf.top} {len(cnf.clauses)}\n')
        for clause in cnf.clauses: stream.write(' '.join(map(str, clause)) + ' 0\n')
    result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses),
                  final_CNF_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    atomic_json(output, result)
    if meta['control'] and gain is None: raise ValueError('known multi-output geometry control failed')
    print({k: result.get(k) for k in ('status', 'outputs', 'seconds')}, flush=True); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'): p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--outputs', type=int, default=2); p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--sat-seconds', type=float, default=8); p.add_argument('--integer-seconds', type=float, default=.5)
    a = p.parse_args(); run(a.source, a.output, outputs=a.outputs, seconds=a.seconds,
                          sat_seconds=a.sat_seconds, integer_seconds=a.integer_seconds)
