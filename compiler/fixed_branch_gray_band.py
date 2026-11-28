"""LP-first Gray count synthesis AFTER choosing the two outer-band signs.

The only integer unknowns are0..7 values on an exact unimodular minor.
All complete-care ranges and Gray labels are independently replayed.
Failure excludes no other branch assignment or affine output phase.
"""
import time
import numpy as np


def fit(problem, H, branches, *, environment=None, seconds=1,large_weight=4,fix_inner_branches=False):
    from scipy.optimize import linprog
    A, N, C = (problem[k] for k in ('A','numerator','C'))
    H = np.asarray(H, dtype=np.int64); branches = np.asarray(branches, dtype=np.int64)
    if (problem['denominator'] != 1 or len(A) > 8192 or not 2 <= A.shape[1] <= 41
            or H.shape != (len(A),) or branches.shape != H.shape
            or np.any((H != 0) & (H != 1)) or np.any((branches != 0) & (branches != 1))
            or not .1 <= seconds <= 4 or type(large_weight)is not int or not 4<=large_weight<=16):
        raise ValueError('bounded Boolean labels/branches on a unimodular full-care chart required')
    started = time.monotonic(); d = A.shape[1]
    q=large_weight;cap=q+3
    if q>4 or fix_inner_branches:
        lower=q*branches+2*(H^branches);upper=lower+1
    else:
        lower=np.where(H==1,2,6*branches);upper=np.where(H==1,5,6*branches+1)
    report = dict(status='fixed_branch_band_unknown_NOT_infeasibility', form=None,
        physical_output_cost=2, weights=[2,q],fix_inner_branches=q>4 or fix_inner_branches,
        arbitrary_coefficient_cap_used=False,
        scope='THIS fixed outer-band branch assignment and literal labels,not all count forms/phases.')
    def accept(values):
        values = np.asarray(values, dtype=np.int64)
        if values.shape != (d,) or np.any((values < 0) | (values > cap)):
            return False
        f = N @ values; S = A @ f
        v=(S>=q).astype(np.int64);u=(S-q*v)//2;remainder=S-2*u-q*v
        if (np.any((S<lower)|(S>upper)) or np.any((u<0)|(u>1))
                or np.any((remainder<0)|(remainder>1)) or not np.array_equal(u^v,H)):
            return False
        report.update(status='exact_full_care_integer_Gray_band', form=list(map(int,f)),
            complete_care_integer_range_and_Gray_labels_verified=True,
            complete_care_unique_binary_output_codes_verified=True)
        return True
    lp = linprog(np.zeros(d), A_ub=np.vstack((C, -C)), b_ub=np.concatenate((upper, -lower)),
                 bounds=(0, cap), method='highs',
                 options={'threads':1, 'time_limit':min(.25,seconds/2)})
    report['LP_status'] = int(lp.status)
    if lp.success and accept(np.rint(lp.x)):
        report['backend'] = 'rounded_integer_minor_LP'
    elif lp.status == 2:
        report['status'] = 'native_fixed_branch_LP_screen_NOT_global_exclusion'
    elif environment is not None and seconds-(time.monotonic()-started) >= .05:
        import gurobipy as gp
        with gp.Model('fixed_outer_branch_Gray_band', env=environment) as model:
            model.Params.OutputFlag=0; model.Params.Threads=1; model.Params.SoftMemLimit=.5
            model.Params.TimeLimit=seconds-(time.monotonic()-started); model.Params.SolutionLimit=1
            u=model.addMVar(d,lb=0,ub=cap,vtype=gp.GRB.INTEGER)
            model.addMConstr(C,u,gp.GRB.GREATER_EQUAL,lower)
            model.addMConstr(C,u,gp.GRB.LESS_EQUAL,upper)
            model.setObjective(0); model.optimize()
            report.update(solver_status=int(model.Status),solutions=int(model.SolCount))
            if model.SolCount:
                if not accept(np.rint(u.X)):
                    raise ValueError('fixed-branch Gray positive failed exact complete-care replay')
                report['backend']='direct_minor_integer_MIP'
    report['seconds']=time.monotonic()-started
    return report
