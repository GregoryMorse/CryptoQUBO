"""Low-dimensional necessary geometry for a one-carry QUBO cell.

For E(x,p,c)=A(x)+p*B(x)+c*C(x)+p*c*D, A is quadratic but
B and C are affine. Eliminating c cancels A from the output-energy gap:

  min_c E(x,1,c)-min_c E(x,0,c)
      = B + min(0,C+D)-min(0,C).

After a global carry NOT makes D>=0, this is median(B,B-C,B+D).
The search below does NOT mistake this necessary classifier for a QUBO:
every proposed carry section still needs a separate full coefficient LP.
Only exact full-QUBO Farkas conflicts are used as Benders cuts.
"""
import time
import numpy as np

from compiler.binary_fiber_cell_lp import context, reject_clause
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict, verify_farkas_conflict
from scripts.search_functional_two_state_parity import normalize_fixed_chart


def response_gap(b, c, d):
    return b + min(0, c + d) - min(0, c)


def band_rows(parents, labels, choices, output_rule='first_bit'):
    """Three exact linear inequalities for each fixed minimizing carry.

    Vector order is (B constant, B inputs, C constant, C inputs, D).
    Carry1 has response <=-1; carry0 has response >=0 (consistent ties0).
    The other two rows separate BOTH incorrect-output carry values by1.
    """
    case, _, _, _ = context(parents, labels, output_rule)
    choices = np.asarray(choices, dtype=np.int64)
    if choices.shape != (case['rows'],) or np.any((choices != 0) & (choices != 1)):
        raise ValueError('one Boolean carry choice per promised row required')
    width = case['d'] + 1
    rows, rhs = [], []
    for parent, f, carry in zip(case['parents'], case['labels'], choices):
        x = np.asarray([1, *map(int, parent)], dtype=np.int64)
        b = np.r_[x, np.zeros(width + 1, dtype=np.int64)]
        c = np.r_[np.zeros(width, dtype=np.int64), x, 0]
        d = np.zeros(2 * width + 1, dtype=np.int64); d[-1] = 1
        p = int(f) ^ int(carry) if output_rule == 'xor' else int(f)
        other_p = 1 - p if output_rule == 'xor' else p
        # The other correct pair has the opposite carry. Consistent ties0
        # allow equality only when the selected carry is0.
        rows.append((other_p - p) * b + (1 - 2 * int(carry)) * c
                    + (other_p * (1 - int(carry)) - p * int(carry)) * d)
        rhs.append(int(carry))
        for wrong_carry in (0, 1):
            wrong_p = (1 - int(f)) ^ wrong_carry if output_rule == 'xor' else 1 - int(f)
            rows.append((wrong_p - p) * b + (wrong_carry - int(carry)) * c
                        + (wrong_p * wrong_carry - p * int(carry)) * d)
            rhs.append(1)
    return np.asarray(rows), np.asarray(rhs)


def verify_band(parents, labels, choices, coefficients, output_rule='first_bit'):
    matrix, rhs = band_rows(parents, labels, choices, output_rule)
    values = tuple(coefficients)
    if len(values) != matrix.shape[1] or any(type(v) is not int for v in values):
        raise ValueError('complete integer affine-response witness required')
    if max(map(abs, values), default=0) >= 2**50:
        raise ValueError('explicit small-cell integer response budget exceeded')
    # Python integers: no coefficient-overflow assumptions in the certificate.
    if any(sum(int(a) * b for a, b in zip(row, values)) < int(bound)
           for row, bound in zip(matrix, rhs)):
        raise ValueError('affine-response witness violates an exact inequality')
    return dict(exact_integer_response_band=True, inequalities=len(rhs),
                common_quadratic_input_potential_NOT_proved=True)


def search(parents, labels, env, *, seeds=(), seconds=60, maximum_candidates=32,
           checkpoint=None, output_rule='first_bit'):
    """Band-master / full-QUBO-subproblem search, feasibility before polish.

    No coefficient bounds, no big-M constants, no circuit/Sidon restrictions.
    Numeric master negatives are NOT advertised as exact infeasibility.
    """
    import gurobipy as gp
    if not 1 <= seconds <= 120 or not 1 <= maximum_candidates <= 128:
        raise ValueError('finite one-carry band search budget required')
    case, F, rhs, digest = context(parents, labels, output_rule)
    rows, width = case['rows'], case['d'] + 1
    report = dict(status='response_band_budget_NOT_infeasibility',
        parents=case['parents'].tolist(), labels=case['labels'].tolist(),
        context_sha256=digest, output_rule=output_rule, affine_response_parameters=2 * width + 1,
        full_quadratic_parameters=F.shape[1], coefficients_unbounded=True,
        exact_Farkas_conflicts=[], iterations=[], functional_result=None,
        scope='necessary one-carry response geometry plus full promised-domain QUBO LP',
        uniform_compiler_NOT_proved=True)
    deadline = time.monotonic() + seconds; started = time.monotonic()
    with gp.Model('one_carry_affine_response_master', env=env) as master, gp.Model('full_quadratic_potential', env=env) as lp:
        for model in (master, lp):
            model.Params.Threads = 1; model.Params.SoftMemLimit = 1
            model.Params.FeasibilityTol = 1e-9
        master.Params.IntFeasTol = 1e-9; master.Params.PreSOS1BigM = 0
        master.Params.SolutionLimit = 1
        parameters = master.addMVar(2 * width + 1, lb=-gp.GRB.INFINITY)
        if output_rule == 'first_bit':
            parameters[-1].LB = 0  # Carry NOT fixes D's sign, NOT its first label.
        choices = master.addVars(rows, vtype=gp.GRB.BINARY)
        if output_rule == 'xor':
            choices[0].UB = 0  # Simultaneous NOT of BOTH outputs preserves XOR.
        variables = parameters.tolist()
        for carry in (0, 1):
            matrix, bounds = band_rows(parents, labels, [carry] * rows, output_rule)
            for i in range(rows):
                for j in range(3):
                    row = matrix[3 * i + j]; indices = np.flatnonzero(row)
                    expr = gp.LinExpr(row[indices].astype(float).tolist(), [variables[k] for k in indices])
                    master.addGenConstrIndicator(choices[i], carry, expr, gp.GRB.GREATER_EQUAL, int(bounds[3 * i + j]))
        master.setObjective(0)
        def add_cut(proof, origin):
            verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256)
            clause = reject_clause(proof, case)
            # Both clauses are valid: globally complementing the unused carry
            # is an exact full-QUBO symmetry. Unlike classifier proxy cuts,
            # these are universal for arbitrary zero sections.
            for sign in (1, -1):
                master.addConstr(gp.quicksum(choices[abs(v) - 1] if sign * v > 0
                    else 1 - choices[abs(v) - 1] for v in clause) >= 1)
            report['exact_Farkas_conflicts'].append(dict(proof=proof, origin=origin))
        for proof in seeds:
            add_cut(proof, 'source_bound_universal_QUBO_conflict')
        lp.Params.Method = 1; lp.Params.InfUnbdInfo = 1; lp.Params.DualReductions = 0
        q = lp.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
        gap = lp.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))
        selected = case['labels'] * rows + np.arange(rows)
        zero = lp.addMConstr(F[selected].astype(float), q, gp.GRB.EQUAL, np.zeros(rows))
        lp.setObjective(0); lp.update(); equations = zero.tolist(); qvars = q.tolist()
        for iteration in range(maximum_candidates):
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                break
            master.Params.TimeLimit = min(20, remaining)
            master.optimize()
            item = dict(iteration=iteration, master_status=int(master.Status),
                master_seconds=float(master.Runtime), master_nodes=float(master.NodeCount))
            report['iterations'].append(item)
            if not master.SolCount:
                report['status'] = ('numeric_response_master_infeasible_NOT_exact_global_proof'
                    if master.Status == gp.GRB.INFEASIBLE else 'response_master_deadline_NOT_infeasibility')
                break
            choice = np.asarray([int(choices[i].X > .5) for i in range(rows)], dtype=np.int64)
            matrix, bounds = band_rows(parents, labels, choice, output_rule)
            item['carry_choices'] = choice.tolist()
            for values in common_denominator_candidates(parameters.X,
                    np.zeros((0, 2 * width + 1), dtype=np.int64), maximum=10**8, denominator_limit=256):
                try:
                    audit = verify_band(parents, labels, choice, values, output_rule)
                except ValueError:
                    continue
                item.update(integer_response_coefficients=values, integer_response_audit=audit); break
            normalized = choice ^ choice[0]
            codes = (np.bitwise_xor(case['labels'], normalized) + 2 * normalized
                     if output_rule == 'xor' else case['labels'] + 2 * normalized)
            new = codes * rows + np.arange(rows)
            for i in np.flatnonzero(new != selected):
                before, after = F[selected[i]], F[new[i]]
                for j in np.flatnonzero(before != after):
                    lp.chgCoeff(equations[i], qvars[j], float(after[j]))
            selected = new; lp.Params.TimeLimit = min(4, max(.01, deadline - time.monotonic()))
            lp.optimize(); item.update(QUBO_LP_status=int(lp.Status), QUBO_LP_seconds=float(lp.Runtime))
            if lp.SolCount:
                result = normalize_fixed_chart(case, normalized, env, values=q.X)
                report['functional_result'] = result
                report['status'] = ('integer_promised_domain_cell_found' if result.get('status') == 'integer_functional_sat'
                                    else 'continuous_QUBO_without_integer_recovery')
                break
            if lp.Status != gp.GRB.INFEASIBLE:
                report['status'] = 'QUBO_LP_deadline_NOT_infeasibility'; break
            proof = recover_farkas_conflict(F, rhs, F, selected, gap.FarkasDual, zero.FarkasDual,
                kernel_support_limit=128, kernel_feature_limit=256)
            if proof is None:
                report['status'] = 'numeric_QUBO_negative_without_exact_conflict_NOT_a_proof'; break
            add_cut(proof, 'new_exact_full_QUBO_conflict')
            item['exact_rejected_choices'] = len(reject_clause(proof, case))
            report['seconds'] = time.monotonic() - started
            if checkpoint is not None:
                checkpoint(report)
    report['seconds'] = time.monotonic() - started
    return report
