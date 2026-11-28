"""LP-first, source-seeded witness exchanges in a zero-field QUBO family.

Centered disjoint radices make simultaneous complement an exact symmetry of
the arithmetic predicate. Zero Ising fields make it a symmetry of the energy.
One half cube therefore suffices for the SEARCH, not independent publication.
At most B chosen source witnesses may be retired; each retired semantic orbit
still needs an exactly selected alternative zero. This is a local family,
not an exclusion of all radices or all (possibly nonzero-field) QUBOs.
"""
from __future__ import annotations
import math
import time
import numpy as np
from scipy import sparse
from scripts.polish_streaming_fixed_leaf import (
    features, side_residues, thresholds, physical_score, common_denominator_candidates)
from scripts.exactify_fixed_modular_candidate import qubo_energies


def is_zero_field(coefficients, n):
    fields = [2 * int(v) for v in coefficients[:n]]
    at = n
    for i in range(n):
        for j in range(i + 1, n):
            fields[i] += int(coefficients[at]); fields[j] += int(coefficients[at]); at += 1
    return not any(fields)


def geometry(modulus, left, right, source):
    """Complete half-cube geometry and independently checked source care."""
    L, R = tuple(left), tuple(right); n = len(L) + len(R)
    if (type(modulus) is not int or modulus < 3 or not modulus % 2
            or not 2 <= n <= 18 or sum(L) % modulus or sum(R) % modulus
            or len(source) != n * (n + 1) // 2 + 1
            or any(type(v) is not int for v in source)
            or not is_zero_field(source, n)):
        raise ValueError('bounded centered odd-modulus zero-field source required')
    A, B = side_residues(L, modulus), side_residues(R, modulus)
    if set(map(int, A)) != set(range(modulus)) or set(map(int, B)) != set(range(modulus)):
        raise ValueError('both ports must cover every residue')
    words = np.arange(1 << (n - 1), dtype=np.uint64)
    bits, F = features(words, n)
    rhs = thresholds(words, A, B, len(L), modulus, 1)
    energy = qubo_energies(bits, source)
    if np.any(energy < rhs):
        raise ValueError('source is not nonnegative with a strict arithmetic gap')
    groups = {}
    for word in map(int, np.flatnonzero(rhs == 0)):
        a = int(A[word & ((1 << len(L)) - 1)]); b = int(B[word >> len(L)])
        key = min((a, b), (-a % modulus, -b % modulus))
        groups.setdefault(key, []).append(word)
    expected = {min((a, pow(a, -1, modulus)), (-a % modulus, -pow(a, -1, modulus) % modulus))
                for a in range(1, modulus) if math.gcd(a, modulus) == 1}
    if set(groups) != expected:
        raise ValueError('half cube is missing an inverse-pair orbit')
    care = []
    for key in sorted(groups):
        zeros = [w for w in groups[key] if energy[w] == 0]
        if not zeros:
            raise ValueError('source misses a semantic inverse-pair orbit')
        care.append(min(zeros, key=lambda w: (w.bit_count(), w)))
    return dict(modulus=modulus, left=L, right=R, n=n, source=tuple(source),
                bits=bits, F=F, rhs=rhs,
                groups=[groups[k] for k in sorted(groups)], care=care,
                source_half_zero_words=list(map(int, np.flatnonzero(energy == 0))))


def build_model(g, cap, known, *, integer=False, release_budget=0):
    """Return a model whose only discrete witness choices lie in B orbits."""
    import gurobipy as gp
    if type(release_budget) is not int or not 0 <= release_budget <= len(g['groups']):
        raise ValueError('bounded source-orbit release count required')
    if release_budget and not integer:
        raise ValueError('the LP-first phase fixes the source care')
    n, F = g['n'], g['F']; source = g['source']
    model = gp.Model('antipodal_source_witness_neighborhood')
    model.Params.OutputFlag = 0; model.Params.Threads = 1; model.Params.SoftMemLimit = 2
    model.Params.Method = 1; model.Params.FeasibilityTol = 1e-9; model.Params.IntFeasTol = 1e-9
    model.Params.Seed = g['modulus']; model.Params.MIPFocus = 1
    bounds = np.full(F.shape[1], cap, dtype=float)
    bounds[-1] = max(abs(source[-1]), cap * n * (n + 1) // 2)
    vtype = gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS
    q = model.addMVar(F.shape[1], lb=-bounds, ub=bounds, vtype=vtype)
    maximum = model.addVar(lb=0, ub=cap, vtype=vtype)
    model.addConstr(q[:-1] <= maximum); model.addConstr(q[:-1] >= -maximum)
    incidence = np.zeros((n, F.shape[1]), dtype=np.int8)
    for i in range(n):
        incidence[i, i] = 2
    at = n
    for i in range(n):
        for j in range(i + 1, n):
            incidence[i, at] = incidence[j, at] = 1; at += 1
    model.addMConstr(sparse.csr_matrix(incidence), q, '=', np.zeros(n))
    selectors = []
    if not release_budget:
        model.addMConstr(sparse.csr_matrix(F[g['care']]), q, '=', np.zeros(len(g['care'])))
    else:
        qlist = q.tolist(); keeps = []
        for index, (words, old) in enumerate(zip(g['groups'], g['care'])):
            keep = model.addVar(vtype=gp.GRB.BINARY, name=f'keep_source_{index}')
            keep.Start = 1; keeps.append(keep)
            expression = gp.LinExpr([1.] * int(F[old].sum()),
                                    [qlist[i] for i in np.flatnonzero(F[old])])
            model.addGenConstrIndicator(keep, True, expression, '=', 0)
            alternatives = []
            for word in words:
                if word == old:
                    continue
                z = model.addVar(vtype=gp.GRB.BINARY, name=f'alternative_{index}_{word}')
                z.Start = 0; alternatives.append(z); selectors.append((z, word))
                expression = gp.LinExpr([1.] * int(F[word].sum()),
                                        [qlist[i] for i in np.flatnonzero(F[word])])
                model.addGenConstrIndicator(z, True, expression, '=', 0)
            model.addConstr(gp.quicksum(alternatives) == 1 - keep)
        model.addConstr(gp.quicksum(keeps) >= len(keeps) - release_budget)
    initial = sorted(set(known) | {w for group in g['groups'] for w in group})
    model.addMConstr(sparse.csr_matrix(F[initial]), q, '>', g['rhs'][initial].astype(float))
    model.setObjective(maximum)
    model.update()
    if integer:
        q.Start = np.asarray(source, dtype=float)
        maximum.Start = physical_score(source)[0]
    return model, q, maximum, set(initial)


def deficits(g, q, *, integer):
    if integer:
        return g['rhs'].astype(np.int64) - qubo_energies(g['bits'], q)
    result = np.empty(len(g['rhs']), dtype=float)
    for start in range(0, len(result), 4096):
        stop = min(start + 4096, len(result))
        result[start:stop] = g['rhs'][start:stop] - g['F'][start:stop].astype(float) @ q
    return result


def verify_half_candidate(g, q):
    """Exact cube symmetry plus half-cube energy and semantic completeness."""
    if len(q) != g['F'].shape[1] or any(type(v) is not int for v in q) or not is_zero_field(q, g['n']):
        return False
    energy = qubo_energies(g['bits'], q)
    return bool(not np.any(energy < g['rhs']) and
                all(any(energy[w] == 0 for w in group) for group in g['groups']))


def run_neighborhood(g, *, seconds=70, checkpoint=None, load_full_half_cube=False):
    import gurobipy as gp
    began = time.monotonic(); deadline = began + seconds
    incumbent = g['source']; trace = []
    known = (set(range(len(g['rhs']))) if load_full_half_cube else
             set(map(int, np.linspace(0, len(g['rhs']) - 1, min(512, len(g['rhs'])), dtype=np.int64))))
    result = dict(status='bounded_local_witness_search_running', trace=trace,
                  source_physical_score=list(physical_score(incumbent)),
                  zero_field_constraint=True, simultaneous_complement_quotient=True,
                  all_half_cube_constraints_loaded_before_solve=bool(load_full_half_cube),
                  unverified_integer_candidates=[],
                  family_NOT_a_full_radix_or_all_QUBO_census=True)

    def save():
        result.update(seconds=time.monotonic() - began, coefficients=list(incumbent),
                      physical_score=list(physical_score(incumbent)),
                      known_constraint_words=sorted(known),
                      strict_peak_gain=physical_score(incumbent)[0] < physical_score(g['source'])[0])
        if checkpoint:
            checkpoint(result)

    save()
    for integer, budget, phase_seconds in ((False, 0, 12), (True, 0, 10), (True, 1, 22), (True, 2, 24)):
        remaining = deadline - time.monotonic()
        if remaining < 4:
            break
        phase_end = min(deadline - 1, time.monotonic() + min(phase_seconds, remaining - 1))
        # Keep the audited SOURCE admissible in every neighborhood. A gain
        # from budget2 need not satisfy a later budget0 source-care model.
        model, q, maximum, active = build_model(g, physical_score(g['source'])[0], known,
                                                integer=integer, release_budget=budget)
        # A previous gain need not preserve the OLD care: only use it as a
        # start if it obeys this model's explicit neighborhood constraints.
        with model:
            for iteration in range(24):
                remaining = phase_end - time.monotonic()
                if remaining < .1:
                    break
                model.Params.TimeLimit = remaining; model.optimize()
                row = dict(integer=integer, release_budget=budget, iteration=iteration,
                           solver_status=int(model.Status), solutions=int(model.SolCount),
                           active_rows=len(active), runtime=float(model.Runtime))
                trace.append(row)
                if not model.SolCount:
                    row['scope'] = 'bounded local family unresolved or numerically rejected; NOT a global exclusion'
                    save(); break
                point = np.asarray(q.X)
                row['objective'] = float(maximum.X)
                if integer:
                    candidate = tuple(map(int, np.rint(point)))
                    if np.max(np.abs(point - np.asarray(candidate))) > 1e-6:
                        raise ValueError('integer solver point is not integral')
                    residual = deficits(g, candidate, integer=True)
                    candidates = [candidate]
                else:
                    residual = deficits(g, point, integer=False)
                    candidates = []
                bad = np.flatnonzero(residual > (0 if integer else 1e-6))
                row['violated_half_cube_rows'] = len(bad)
                if integer and physical_score(candidate)[0] < physical_score(incumbent)[0]:
                    result['unverified_integer_candidates'].append(dict(
                        coefficients=list(candidate), physical_score=list(physical_score(candidate)),
                        violated_half_cube_rows=int(len(bad)),
                        violating_words=list(map(int, bad[:512])),
                        retired_source_orbits=int(sum(int(qubo_energies([g['bits'][w]], candidate)[0] != 0)
                                                       for w in g['care'])),
                        requires_complete_audit_and_NOT_a_feasible_incumbent=True))
                    save()
                if len(bad):
                    fresh = [int(i) for i in bad if int(i) not in active]
                    fresh.sort(key=lambda i: (-residual[i], i)); fresh = fresh[:512]
                    if not fresh:
                        row['numeric_active_row_stall'] = True; save(); break
                    active.update(fresh); known.update(fresh)
                    model.addMConstr(sparse.csr_matrix(g['F'][fresh]), q, '>', g['rhs'][fresh].astype(float))
                    model.update(); save(); continue
                if not integer:
                    candidates = common_denominator_candidates(point, g['F'][g['care']],
                        maximum=max(1, g['n'] * (g['n'] + 1) // 2) * physical_score(incumbent)[0],
                        denominator_limit=256)
                for candidate in candidates:
                    if physical_score(candidate) < physical_score(incumbent) and verify_half_candidate(g, candidate):
                        incumbent = tuple(candidate)
                        row['verified_half_cube_gain'] = list(physical_score(incumbent))
                        save(); break
                save(); break
    result['status'] = 'finite_local_neighborhood_search_finished_NOT_general_infeasibility'
    result['retired_source_orbits'] = int(sum(int(qubo_energies([g['bits'][w]], incumbent)[0] != 0)
                                             for w in g['care']))
    save()
    return result
