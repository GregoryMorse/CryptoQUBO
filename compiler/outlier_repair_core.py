"""Warm LP-first cores for one unit-priced direction plus a small residual.

All fixing, covers, and slack upper bounds follow from an exact nonnegative
dual certificate. Numerical LP/MIP failures are never external proofs.
"""
import time
import numpy as np
from scipy import sparse
from compiler.lattice_mass_dual import integer_bounds


def specification(rows, slack, proof, residual_limit=6):
    pruning = integer_bounds(rows, slack, proof, residual_limit)
    denominator = proof['denominator']
    budget = pruning['residual_budget']
    if not 0 <= budget < denominator:
        raise ValueError('a residual budget below one exact unit price is required')
    active = [i for i, v in enumerate(pruning['variable_upper_bounds']) if v]
    lookup = {j: i for i, j in enumerate(active)}
    return dict(residual_limit=residual_limit, denominator=denominator, residual_budget=budget,
                active_columns=active, upper=[pruning['variable_upper_bounds'][i] for i in active],
                costs=[pruning['reduced_cost_numerators'][i] for i in active],
                covers=[dict(indices=[lookup[j] for j in c['indices']], upper=c['upper']) for c in pruning['cover_cuts']],
                dual_rows=[row for row, weight in proof['weights']],
                dual_slack_upper=[budget // weight for row, weight in proof['weights']],
                unit_outliers=[i for i, cost in enumerate(pruning['reduced_cost_numerators']) if cost == denominator])


class OutlierCore:
    def __init__(self, env, rows, slack, proof, residual_limit=6, required_mass=None):
        import gurobipy as gp
        self.gp = gp
        self.spec = specification(rows, slack, proof, residual_limit)
        self.R = np.asarray(rows, dtype=np.int64).copy()
        self.slack = np.asarray(slack, dtype=np.int64).copy()
        self.n = self.R.shape[1]
        self.active = np.asarray(self.spec['active_columns'], dtype=np.int64)
        self.signs = np.where(self.active < self.n, 1, -1)
        self.A = self.R[:, self.active % self.n] * self.signs
        self.required_mass = required_mass
        if required_mass is not None and not 0 <= required_mass <= residual_limit:
            raise ValueError('invalid required residual mass')
        self.model = gp.Model('warm_unit_outlier_residual_core', env=env)
        p = self.model.Params
        p.OutputFlag = 0; p.Threads = 1; p.SoftMemLimit = 2
        p.Method = 1; p.LPWarmStart = 2; p.DualReductions = 0
        p.FeasibilityTol = 1e-9; p.IntFeasTol = 1e-9
        self.x = self.model.addMVar(len(self.active), lb=0, ub=self.spec['upper'])
        handle = self.model.addMConstr(sparse.csr_matrix(self.A), self.x, gp.GRB.GREATER_EQUAL, -self.slack)
        self.lower_groups = [(handle, 0, len(self.R))]
        mass = self.x.sum()
        self.model.addConstr(mass == required_mass if required_mass is not None else mass <= residual_limit)
        costs = np.asarray(self.spec['costs'], dtype=float) / self.spec['denominator']
        self.model.addConstr(costs @ self.x <= self.spec['residual_budget'] / self.spec['denominator'])
        for cover in self.spec['covers']:
            self.model.addConstr(self.x[cover['indices']].sum() <= cover['upper'])
        dual_rows = np.asarray(self.spec['dual_rows'], dtype=int)
        slack_caps = np.asarray(self.spec['dual_slack_upper'], dtype=np.int64)
        self.slack_groups = []
        for mask, sense in ((slack_caps == 0, gp.GRB.EQUAL), (slack_caps > 0, gp.GRB.LESS_EQUAL)):
            selected = dual_rows[mask]
            caps = slack_caps[mask]
            if len(selected):
                handle = self.model.addMConstr(sparse.csr_matrix(self.A[selected]), self.x, sense, caps - self.slack[selected])
                self.slack_groups.append((handle, selected, caps))
        self.model.setObjective(costs @ self.x)
        self.current = None
        self.model.update()

    def close(self):
        self.model.dispose()

    def shift(self, outlier):
        if outlier not in self.spec['unit_outliers']:
            raise ValueError('outlier must have exact unit reduced cost')
        return self.R[:, outlier % self.n] * (1 if outlier < self.n else -1)

    def check(self, values, outlier, tolerance=0):
        x = np.asarray(values)
        residual = self.slack + self.shift(outlier) + self.A @ x
        valid = (np.all(x >= -tolerance) and np.all(x <= np.asarray(self.spec['upper']) + tolerance)
                 and x.sum() <= self.spec['residual_limit'] + tolerance and np.all(residual >= -tolerance)
                 and np.asarray(self.spec['costs'], dtype=np.int64) @ x <= self.spec['residual_budget'] + tolerance * self.spec['denominator'])
        if self.required_mass is not None:
            valid &= abs(float(x.sum()) - self.required_mass) <= tolerance
        for row, cap in zip(self.spec['dual_rows'], self.spec['dual_slack_upper']):
            valid &= residual[row] <= cap + tolerance
        for cover in self.spec['covers']:
            valid &= x[cover['indices']].sum() <= cover['upper'] + tolerance
        return bool(valid)

    def add_rows(self, rows, slack):
        rows = np.asarray(rows, dtype=np.int64)
        slack = np.asarray(slack, dtype=np.int64)
        if rows.ndim != 2 or rows.shape[1] != self.n or slack.shape != (len(rows),):
            raise ValueError('matching exact new arithmetic facets required')
        start = len(self.R)
        A = rows[:, self.active % self.n] * self.signs
        self.R = np.vstack((self.R, rows))
        self.slack = np.r_[self.slack, slack]
        self.A = np.vstack((self.A, A))
        shifts = self.shift(self.current)[start:] if self.current is not None else 0
        handle = self.model.addMConstr(sparse.csr_matrix(A), self.x, self.gp.GRB.GREATER_EQUAL, -slack - shifts)
        self.lower_groups.append((handle, start, len(rows)))
        self.model.update()

    def solve(self, outlier, lp_seconds=.5, integer_seconds=1):
        gp = self.gp
        began = time.monotonic()
        shift = self.shift(outlier)
        self.current = outlier
        constant_rows = np.flatnonzero(np.max(np.abs(self.A), axis=1, initial=0) == 0)
        bad = constant_rows[(self.slack + shift)[constant_rows] < 0]
        result = dict(outlier=outlier, rows=len(self.R), numeric_negative_NOT_external_proof=True)
        if len(bad):
            result.update(status='exact_zero_core_row_exclusion', exclusion_row=int(bad[0]),
                          constant_slack=int((self.slack + shift)[bad[0]]), seconds=time.monotonic() - began)
            return result
        for row, cap in zip(self.spec['dual_rows'], self.spec['dual_slack_upper']):
            if row in constant_rows and self.slack[row] + shift[row] > cap:
                result.update(status='exact_zero_core_slack_upper_exclusion', exclusion_row=row,
                              constant_slack=int(self.slack[row] + shift[row]), slack_upper=cap,
                              seconds=time.monotonic() - began)
                return result
        for handle, start, size in self.lower_groups:
            handle.RHS = -self.slack[start:start + size] - shift[start:start + size]
        for handle, rows, caps in self.slack_groups:
            handle.RHS = caps - self.slack[rows] - shift[rows]
        self.model.Params.TimeLimit = max(.01, lp_seconds)
        self.model.optimize()
        result['LP'] = dict(status=int(self.model.Status), solutions=int(self.model.SolCount), seconds=float(self.model.Runtime))
        if not self.model.SolCount:
            result.update(status='LP_numeric_negative_OR_unknown_NOT_proof', seconds=time.monotonic() - began)
            return result
        point = np.asarray(self.x.X)
        if not self.check(point, outlier, 1e-6):
            raise ValueError('outlier LP failed finite primal replay')
        rounded = np.rint(point).astype(np.int64)
        if self.check(rounded, outlier):
            result.update(status='exact_integer_point_from_LP_rounding', values=rounded.tolist(),
                          integer_mass=int(rounded.sum()), seconds=time.monotonic() - began)
            return result
        with self.model.copy() as integer:
            variables = integer.getVars()
            if len(variables) != len(self.active):
                raise ValueError('unexpected auxiliary optimizer variables')
            integer.setAttr('VType', variables, [gp.GRB.INTEGER] * len(variables))
            integer.setAttr('VarHintVal', variables, rounded.tolist())
            integer.Params.TimeLimit = max(.01, integer_seconds)
            integer.Params.SolutionLimit = 1; integer.Params.MIPFocus = 1; integer.Params.Heuristics = .5
            integer.optimize()
            result['integer'] = dict(status=int(integer.Status), solutions=int(integer.SolCount),
                                     seconds=float(integer.Runtime), nodes=float(integer.NodeCount))
            if integer.SolCount:
                values = np.rint(integer.getAttr('X', variables)).astype(np.int64)
                if not self.check(values, outlier):
                    raise ValueError('outlier integer copy failed exact original rows or dual cuts')
                result.update(status='exact_integer_point_from_core_MIP', values=values.tolist(), integer_mass=int(values.sum()))
            else:
                result['status'] = 'integer_numeric_negative_OR_unknown_NOT_proof'
        result['seconds'] = time.monotonic() - began
        return result
