"""Two-outside-point real-band cuts, independently checked over integers.

For |F|<=6 globally, |F|<=2 on inside points and |F|>=4 outside,
fix F(a)>=4 without loss by sign reversal. A second outside b must have
F(b)>=4 OR -F(b)>=4. Two exact Farkas contradictions therefore reject
the labels without choosing integer coefficients or a coefficient cap.
Neither a branch survivor nor an optimizer timeout is a cell/exclusion.
"""
import numpy as np
from scripts.probe_conditional_scalar_charts import compact_farkas


def _spins(spins):
    Z = np.asarray(spins)
    if (Z.ndim != 2 or not 1 <= len(Z) <= 8192 or not 1 <= Z.shape[1] <= 48
            or np.any((Z != -1) & (Z != 1))):
        raise ValueError('bounded exact spin matrix required')
    return Z.astype(np.int64)


def verify_branch(spins, proof):
    Z = _spins(spins)
    N = len(Z)
    a, b, sign = proof['anchor'], proof['other'], proof['other_sign']
    inside, weights = tuple(proof['inside_rows']), proof['weights']
    if (type(a) is not int or type(b) is not int or not 0 <= a < N or not 0 <= b < N or a == b
            or type(sign) is not int or sign not in (-1, 1)
            or len(inside) != len(set(inside)) or a in inside or b in inside
            or any(type(i) is not int or not 0 <= i < N for i in inside)
            or not weights or len({i for i, _ in weights}) != len(weights)
            or any(type(i) is not int or not 0 <= i < 4*N or type(w) is not int or w >= 0 for i, w in weights)
            or sum(abs(w) for _, w in weights) >= 2**40):
        raise ValueError('aligned exact two-point branch and negative GE weights required')
    total, rhs = np.zeros(Z.shape[1], dtype=np.int64), 0
    inside = set(inside)
    for index, weight in weights:
        block, point = divmod(index, N)
        row = Z[point] if block in (0, 2) else -Z[point]
        bound = -2 if block < 2 and point in inside else -6
        if block == 2 and point == a:
            bound = 4
        if point == b and block == (2 if sign == 1 else 3):
            bound = 4
        total += weight*row
        rhs += weight*bound
    if np.any(total) or rhs >= 0 or rhs != proof['exact_right_hand_sum']:
        raise ValueError('two-point Farkas proof failed independent integer replay')
    return dict(all_coefficients_cancel_exactly=True, exact_negative_rhs=rhs,
                no_integer_or_physical_coefficient_cap_used=True)


def verify_pair_cut(spins, proof):
    branches = proof['branches']
    if (len(branches) != 2 or {p['other_sign'] for p in branches} != {-1, 1}
            or any(p['anchor'] != proof['anchor'] or p['other'] != proof['other'] for p in branches)):
        raise ValueError('BOTH opposite orientations of the same two outside points are required')
    checked = [verify_branch(spins, p) for p in branches]
    inside = sorted(set(i for p in branches for i in p['inside_rows']))
    if proof['inside_rows'] != inside:
        raise ValueError('pair cut must retain the union of branch label assumptions')
    return dict(branches=checked, both_outside_orientations_exhausted=True,
                implication='outside(a) AND outside(b) AND all named inside labels are impossible for ANY real centered bridge band')


def verify_multi_branch(spins, proof):
    Z = _spins(spins)
    N = len(Z)
    anchor, inside = proof['anchor'], tuple(proof['inside_rows'])
    directions, weights = proof['directions'], proof['weights']
    if (type(anchor) is not int or not 0 <= anchor < N
            or not 1 <= len(directions) <= 32
            or len({p for p, _ in directions}) != len(directions)
            or any(type(p) is not int or not 0 <= p < N or p == anchor or type(s) is not int or s not in (-1, 1) for p, s in directions)
            or len(inside) != len(set(inside))
            or any(type(i) is not int or not 0 <= i < N for i in inside)
            or set(inside) & {anchor, *(p for p, _ in directions)}
            or not weights or len({i for i, _ in weights}) != len(weights)
            or any(type(i) is not int or not 0 <= i < 4*N or type(w) is not int or w >= 0 for i, w in weights)
            or sum(abs(w) for _, w in weights) >= 2**40):
        raise ValueError('exact bounded multi-anchor branch support required')
    special = {2*N+anchor, *((2 if sign == 1 else 3)*N+p for p, sign in directions)}
    inside = set(inside)
    total, rhs = np.zeros(Z.shape[1], dtype=np.int64), 0
    for index, weight in weights:
        block, point = divmod(index, N)
        row = Z[point] if block in (0, 2) else -Z[point]
        bound = 4 if index in special else (-2 if block < 2 and point in inside else -6)
        total += weight*row
        rhs += weight*bound
    if np.any(total) or rhs >= 0 or rhs != proof['exact_right_hand_sum']:
        raise ValueError('multi-anchor Farkas proof failed exact replay')
    return dict(all_coefficients_cancel_exactly=True, exact_negative_rhs=rhs)


def verify_forced_cut(spins, proof):
    terminal = proof['terminal']
    if proof['anchor'] != terminal['anchor']:
        raise ValueError('one common normalized outside anchor required')
    verify_multi_branch(spins, terminal)
    directions = dict(terminal['directions'])
    branches = proof['forced_branches']
    if (len(branches) != len(directions) or {p['other'] for p in branches} != set(directions)
            or any(p['anchor'] != proof['anchor'] or p['other_sign'] != -directions[p['other']] for p in branches)):
        raise ValueError('every terminal direction needs its exact opposite-branch contradiction')
    for branch in branches:
        verify_branch(spins, branch)
    inside = sorted(set(terminal['inside_rows']) | {i for p in branches for i in p['inside_rows']})
    outside = sorted({proof['anchor'], *directions})
    if proof['inside_rows'] != inside or proof['outside_rows'] != outside or set(inside) & set(outside):
        raise ValueError('forced-cut label assumptions must be the exact consistent union')
    return dict(all_opposite_branches_integer_verified=True, terminal_joint_contradiction_verified=True,
                implication='named outside/inside labels admit no real centered bridge band',
                no_integer_or_coefficient_cap_used=True)


def cut_clause(spins, labels, record):
    labels = tuple(labels)
    if len(labels) != len(spins) or len(set(labels)) != len(labels) or any(type(v) is not int or v <= 0 for v in labels):
        raise ValueError('distinct aligned positive SAT label variables required')
    proof = record['certificate']
    if record.get('kind', 'single') == 'forced':
        verify_forced_cut(spins, proof)
        clause = [labels[i] for i in proof['outside_rows']]
    elif record.get('kind', 'single') == 'pair':
        verify_pair_cut(spins, proof)
        clause = [labels[proof['anchor']], labels[proof['other']]]
    elif record.get('kind', 'single') == 'single':
        from compiler.bridge_band_oracle import verify_cut
        verify_cut(spins, proof)
        clause = [labels[proof['anchor']]]
    else:
        raise ValueError('known single/pair/forced exact label-cut format required')
    clause += [-labels[i] for i in proof['inside_rows']]
    if 'learned_clause' in record and record['learned_clause'] != clause:
        raise ValueError('saved SAT clause differs from its independently replayed label proof')
    return clause


def replay_checkpoint(spins, labels, saved, current):
    for key in ('modulus', 'source_catalog_sha256', 'source_fingerprint', 'parent_fingerprint',
                'complete_parent_rows', 'old_states', 'master_variables', 'master_clauses', 'parameter_variables'):
        if key not in saved or saved[key] != current[key]:
            raise ValueError('source-bound exact phase checkpoint differs: '+key)
    if len(saved['cuts']) > 2000:
        raise ValueError('bounded phase checkpoint required')
    clauses, seen = [], set()
    for record in saved['cuts']:
        clause = cut_clause(spins, labels, record)
        key = tuple(sorted(clause))
        if key in seen:
            raise ValueError('checkpoint repeats a certified clause')
        seen.add(key)
        clauses.append(clause)
    return clauses


def candidate_other_rows(spins, labels, weights, anchor, complement, maximum=16):
    Z, labels, weights = _spins(spins), np.asarray(labels), np.asarray(weights)
    comp = np.asarray(complement)
    N = len(Z)
    if (labels.shape != (N,) or weights.shape != (Z.shape[1],) or not np.all(np.isfinite(weights))
            or np.any((labels != 0) & (labels != 1)) or type(anchor) is not int or not 0 <= anchor < N
            or labels[anchor] or comp.shape != (N,) or comp.dtype.kind not in 'iu'
            or np.any((comp < 0) | (comp >= N)) or np.any(comp[comp] != np.arange(N))
            or np.any(Z[comp] != -Z) or np.any(labels[comp] != labels) or not 1 <= maximum <= 32):
        raise ValueError('aligned finite band point, labels and exact complement involution required')
    projection = Z @ weights
    bad = np.flatnonzero((labels == 0) & (np.abs(projection) < 4-1e-7))
    bad = np.asarray([i for i in bad if i != anchor and i < comp[i] and i != comp[anchor]], dtype=np.int64)
    if not len(bad):
        return []
    half = max(1, maximum//2)
    spread = bad[np.linspace(0, len(bad)-1, min(half, len(bad)), dtype=int)]
    deepest = bad[np.argsort(np.abs(projection[bad]), kind='stable')[:half]]
    return list(dict.fromkeys(map(int, np.r_[spread, deepest])))[:maximum]


class BridgePairOracle:
    def __init__(self, environment, spins):
        import gurobipy as gp
        self.Z = _spins(spins)
        self.matrix = np.vstack((self.Z, -self.Z, self.Z, -self.Z))
        self.model = gp.Model('two_point_centered_bridge_band', env=environment)
        self.model.Params.OutputFlag = 0
        self.model.Params.Threads = 1
        self.model.Params.SoftMemLimit = .6
        self.model.Params.Method = 1
        self.model.Params.FeasibilityTol = 1e-9
        self.model.Params.DualReductions = 0
        self.model.Params.InfUnbdInfo = 1
        self.w = self.model.addMVar(self.Z.shape[1], lb=-gp.GRB.INFINITY)
        self.constraints = self.model.addMConstr(self.matrix, self.w, gp.GRB.GREATER_EQUAL,
                                               np.full(len(self.matrix), -6))
        self.model.setObjective(0)

    def close(self):
        self.model.dispose()

    def query(self, labels, anchor, other, *, seconds=.5):
        import gurobipy as gp
        labels = np.asarray(labels)
        N = len(self.Z)
        if (labels.shape != (N,) or np.any((labels != 0) & (labels != 1))
                or type(anchor) is not int or type(other) is not int
                or not 0 <= anchor < N or not 0 <= other < N or anchor == other
                or labels[anchor] or labels[other] or not .01 <= seconds <= 2):
            raise ValueError('Boolean labels and distinct outside points with finite branch budget required')
        common = np.r_[np.where(labels, -2, -6), np.where(labels, -2, -6), np.full(2*N, -6)]
        common[2*N+anchor] = 4
        branches = []
        for sign in (1, -1):
            rhs = common.copy()
            rhs[(2 if sign == 1 else 3)*N+other] = 4
            self.constraints.RHS = rhs
            self.model.Params.TimeLimit = seconds
            self.model.optimize()
            result = dict(other_sign=sign, LP_status=int(self.model.Status),
                          status='branch_budget_or_numerical_NOT_a_decision')
            if self.model.Status == gp.GRB.INFEASIBLE:
                ray = np.asarray(self.constraints.FarkasDual)
                recovered = compact_farkas(self.matrix, rhs, len(rhs), ray)
                if recovered is not None:
                    inside = sorted({i % N for i, _ in recovered['weights'] if i < 2*N and labels[i % N]})
                    certificate = dict(anchor=anchor, other=other, other_sign=sign, inside_rows=inside,
                                       weights=recovered['weights'], exact_right_hand_sum=recovered['exact_right_hand_sum'])
                    result.update(status='exact_real_branch_excluded', certificate=certificate,
                                  independent_integer_replay=verify_branch(self.Z, certificate))
            elif self.model.SolCount:
                weights = np.asarray(self.w.X)
                if np.max(rhs-self.matrix@weights) > 1e-7:
                    raise ValueError('two-point LP survivor violates its necessary branch constraints')
                result.update(status='continuous_branch_survivor_NOT_cell', weights=list(map(float, weights)))
            branches.append(result)
        report = dict(status='two_point_test_unresolved_NOT_infeasibility', anchor=anchor, other=other,
                      branches=branches, certificate=None)
        if all(b['status'] == 'exact_real_branch_excluded' for b in branches):
            proofs = [b['certificate'] for b in branches]
            certificate = dict(anchor=anchor, other=other, branches=proofs,
                               inside_rows=sorted({i for p in proofs for i in p['inside_rows']}))
            report.update(status='exact_two_point_bridge_label_cut', certificate=certificate,
                          independent_integer_replay=verify_pair_cut(self.Z, certificate))
        return report

    def query_forced(self, labels, anchor, forced_branches, *, seconds=.5):
        import gurobipy as gp
        labels = np.asarray(labels)
        N = len(self.Z)
        if (labels.shape != (N,) or np.any((labels != 0) & (labels != 1))
                or type(anchor) is not int or not 0 <= anchor < N or labels[anchor]
                or not 1 <= len(forced_branches) <= 32 or not .01 <= seconds <= 2):
            raise ValueError('bounded exact forced directions and Boolean labels required')
        by_point = {}
        for proof in forced_branches:
            verify_branch(self.Z, proof)
            if (proof['anchor'] != anchor or labels[proof['other']]
                    or any(labels[i] != 1 for i in proof['inside_rows']) or proof['other'] in by_point):
                raise ValueError('forced direction does not match the actual current labels')
            by_point[proof['other']] = proof
        directions = [[p, -proof['other_sign']] for p, proof in sorted(by_point.items())]
        rhs = np.r_[np.where(labels, -2, -6), np.where(labels, -2, -6), np.full(2*N, -6)]
        rhs[2*N+anchor] = 4
        for point, sign in directions:
            rhs[(2 if sign == 1 else 3)*N+point] = 4
        self.constraints.RHS = rhs
        self.model.Params.TimeLimit = seconds
        self.model.optimize()
        report = dict(status='forced_direction_joint_test_unresolved_NOT_infeasibility',
                      LP_status=int(self.model.Status), certificate=None, directions=directions)
        if self.model.Status == gp.GRB.INFEASIBLE:
            recovered = compact_farkas(self.matrix, rhs, len(rhs), np.asarray(self.constraints.FarkasDual))
            if recovered is not None:
                used = {i for i, _ in recovered['weights']}
                directions = [[p, s] for p, s in directions if (2 if s == 1 else 3)*N+p in used]
                if not directions:
                    report['status'] = 'joint_conflict_without_forced_direction_use_NOT_exported'
                    return report
                inside = sorted({i % N for i, _ in recovered['weights'] if i < 2*N and labels[i % N]})
                terminal = dict(anchor=anchor, directions=directions, inside_rows=inside,
                                weights=recovered['weights'], exact_right_hand_sum=recovered['exact_right_hand_sum'])
                branches = [by_point[p] for p, _ in directions]
                certificate = dict(anchor=anchor, terminal=terminal, forced_branches=branches,
                    inside_rows=sorted(set(inside) | {i for p in branches for i in p['inside_rows']}),
                    outside_rows=sorted({anchor, *(p for p, _ in directions)}))
                report.update(status='exact_forced_direction_bridge_label_cut', certificate=certificate,
                              independent_integer_replay=verify_forced_cut(self.Z, certificate))
        elif self.model.SolCount:
            weights = np.asarray(self.w.X)
            if np.max(rhs-self.matrix@weights) > 1e-7:
                raise ValueError('joint forced-direction survivor violates its necessary constraints')
            report.update(status='continuous_forced_direction_survivor_NOT_cell', weights=list(map(float, weights)))
        return report
