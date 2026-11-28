"""Repeated literal threshold screens using one LP and its reusable basis.

Only row bounds change with H; all physical-coordinate coefficients stay
fixed. Native negatives are screens, not independent infeasibility proofs.
Positive rationalization and complete-care replay are backend independent.
"""
import time
import numpy as np
from compiler.prescribed_count_top import _data, count_from_separator


class ThresholdBank:
    def __init__(self, problem, environment):
        import gurobipy as gp
        A = problem['A']
        if not 1 <= len(A) <= 8192 or not 2 <= A.shape[1] <= 41:
            raise ValueError('bounded complete-care threshold bank required')
        self.problem = problem; self.model = gp.Model('reused_literal_threshold_bank', env=environment)
        self.model.Params.OutputFlag = 0; self.model.Params.Threads = 1
        self.model.Params.SoftMemLimit = .5; self.model.Params.Method = 1
        self.model.Params.DualReductions = 0; self.model.Params.LPWarmStart = 2
        self.model.Params.InfUnbdInfo = 1
        self.f = self.model.addMVar(A.shape[1], lb=-gp.GRB.INFINITY, ub=gp.GRB.INFINITY)
        self.lower = self.model.addMConstr(A, self.f, gp.GRB.GREATER_EQUAL, np.full(len(A), -gp.GRB.INFINITY))
        self.upper = self.model.addMConstr(A, self.f, gp.GRB.LESS_EQUAL, np.full(len(A), gp.GRB.INFINITY))
        self.model.setObjective(0); self.model.update(); self.calls = 0

    def close(self):
        self.model.dispose()

    def solve(self, high, *, seconds=.4):
        import gurobipy as gp
        if not .05 <= seconds <= 3:
            raise ValueError('bounded warm LP budget required')
        _A, _N, _C, H = _data(self.problem, high, require_unimodular=False)
        started = time.monotonic()
        self.lower.RHS = np.where(H == 1, 1, -gp.GRB.INFINITY)
        self.upper.RHS = np.where(H == 0, -1, gp.GRB.INFINITY)
        self.model.Params.TimeLimit = seconds
        self.model.optimize(); self.calls += 1
        result = dict(status='warm_threshold_unknown_NOT_infeasibility',
            native_solver_status=int(self.model.Status), separator_form=None, count_form=None,
            output_bits=None, model_reused_calls=self.calls, arbitrary_output_phase_searched=False)
        if self.model.Status == gp.GRB.OPTIMAL:
            exact = count_from_separator(self.problem, H, self.f.X)
            if exact is not None:
                result.update(exact)
        elif self.model.Status == gp.GRB.INFEASIBLE:
            result['status'] = 'native_warm_threshold_LP_screen_NOT_exact_exclusion'
            from compiler.threshold_trade_cache import recover
            try:
                candidate = self.lower.FarkasDual+self.upper.FarkasDual
                exact = recover(self.problem['A'], H, candidate)
            except gp.GurobiError:
                exact = None
            if exact is not None:
                result.update(status='exact_fixed_label_threshold_trade_exclusion', threshold_trade=exact)
        result['seconds'] = time.monotonic()-started
        return result
