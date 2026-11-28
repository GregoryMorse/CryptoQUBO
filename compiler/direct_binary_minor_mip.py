"""Reusable, full-care binary range oracle with no PB-to-CNF construction.

The exact unimodular reduction is shared with binary_minor_count_range.
Only RHS changes between masks: 0 <= h + C*z <= 1, z binary. A positive
is replayed in original integer coordinates. Native INFEASIBLE is recorded
as a solver claim, NOT an independently certified exclusion.
"""
import time
import numpy as np
from compiler.binary_minor_count_range import binary_problem, from_bits


class BinaryMinorMIP:
    def __init__(self, problem, environment):
        import gurobipy as gp
        C = problem['C']
        if (problem['denominator'] != 1 or not 1 <= len(C) <= 8192
                or not 2 <= C.shape[1] <= 49 or np.max(np.abs(C), initial=0) > 100000):
            raise ValueError('bounded complete unimodular binary minor required')
        self.problem = problem
        self.model = gp.Model('reusable_full_care_binary_minor', env=environment)
        self.model.Params.OutputFlag = 0
        self.model.Params.Threads = 1
        self.model.Params.SoftMemLimit = .6
        self.model.Params.SolutionLimit = 1
        self.model.Params.MIPFocus = 1
        self.model.Params.Seed = 0
        self.z = self.model.addMVar(C.shape[1], vtype=gp.GRB.BINARY, name='minor_high')
        self.lo = self.model.addMConstr(C, self.z, gp.GRB.GREATER_EQUAL, np.zeros(len(C)))
        self.hi = self.model.addMConstr(C, self.z, gp.GRB.LESS_EQUAL, np.ones(len(C)))
        self.model.setObjective(0)
        self.model.update()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.model.dispose()

    def solve(self, parity, *, seconds=2):
        import gurobipy as gp
        if not .1 <= seconds <= 20:
            raise ValueError('finite direct binary range budget required')
        started = time.monotonic()
        data = binary_problem(self.problem, parity)
        self.lo.RHS = -data['h']
        self.hi.RHS = 1-data['h']
        self.model.Params.TimeLimit = seconds
        self.model.optimize()
        r = dict(status='direct_binary_minor_budget_NOT_infeasibility', form=None,
            solver_status=int(self.model.Status), solutions=int(self.model.SolCount),
            binary_unknowns=self.z.size, complete_care_rows=len(data['C']),
            PB_to_CNF_construction=False, arbitrary_coefficient_cap_used=False,
            constant_parity_zero_WLOG_by_count_reflection=True,
            nodes=float(self.model.NodeCount), native_runtime=float(self.model.Runtime))
        if self.model.SolCount:
            bits = np.rint(self.z.X).astype(np.int64)
            form = from_bits(self.problem, parity, bits)
            if form is None:
                raise ValueError('direct binary MIP positive failed original full-care integer replay')
            r.update(status='exact_full_care_count_from_direct_binary_MIP', form=list(form),
                     minor_high_bits=list(map(int, bits)), integer_range_and_parity_replayed=True)
        elif self.model.Status == gp.GRB.INFEASIBLE:
            r['status'] = 'native_MIP_parity_range_UNSAT_NEEDS_independent_proof'
        r['seconds'] = time.monotonic()-started
        return r
