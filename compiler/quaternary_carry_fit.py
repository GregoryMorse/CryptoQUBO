"""Fit ONE general count digit against a complete finite care column.

Find integer-affine S with 0<=S-2*z<=1. The adjacent root P(S-2*u)
then enforces u=z uniquely on care, and is globally nonnegative for ALL
integer off-care values. LP screens first; integer candidates are always
replayed exactly. Neither an LP rejection nor a bounded MILP timeout is an
all-encoding infeasibility result. This module does not prove care complete.
"""
import math
from fractions import Fraction
import numpy as np


def data(B,target,outputs=1):
    B=np.asarray(B);target=np.asarray(target)
    if (type(outputs)is not int or not 1<=outputs<=3 or B.ndim!=2 or not 1<=B.shape[0]<=8192 or not 1<=B.shape[1]<=48
            or B.dtype.kind not in'iub'or np.any((B!=0)&(B!=1))
            or target.shape!=(B.shape[0],)or target.dtype.kind not in'iub'
            or np.any((target<0)|(target>=1<<outputs))):
        raise ValueError('bounded exact Boolean care matrix and output required')
    return np.column_stack((np.ones(len(B),dtype=np.int64),B.astype(np.int64))),target.astype(np.int64)


def verify_form(B,target,form,*,outputs=1):
    A,z=data(B,target,outputs)
    if len(form)!=A.shape[1]or any(type(v)is not int for v in form)or sum(map(abs,form))>=2**40:
        raise ValueError('aligned bounded integer count form required')
    residual=A@np.asarray(form,dtype=np.int64)-2*z
    return bool(np.all((residual==0)|(residual==1)))


def relaxed_fit(B,target,*,seconds=.5,outputs=1,complement_sum=None):
    from scipy.optimize import linprog
    if not .01<=seconds<=2:raise ValueError('bounded LP screen time required')
    A,z=data(B,target,outputs);d=A.shape[1]
    inequalities=np.vstack((np.column_stack((A,np.zeros(len(A)))),
        np.column_stack((-A,np.zeros(len(A)))),np.column_stack((np.eye(d),-np.ones(d))),
        np.column_stack((-np.eye(d),-np.ones(d)))))
    rhs=np.concatenate((2*z+1,-2*z,np.zeros(2*d)))
    equality=None if complement_sum is None else np.asarray([[2,*([1]*(d-1)),0]],dtype=np.int64)
    result=linprog([*([0]*d),1],A_ub=inequalities,b_ub=rhs,A_eq=equality,
        b_eq=None if complement_sum is None else [complement_sum],
        bounds=[(None,None)]*d+[(0,None)],method='highs',options={'time_limit':seconds,'threads':1})
    report=dict(status='LP_screen_no_positive_NOT_exact_UNSAT',LP_status=int(result.status),
        form=None,exact_unsatisfiability_proved=False)
    if not result.success:return report
    rounded=tuple(map(int,np.rint(result.x[:d])));report['relaxed_radius']=float(result.x[-1])
    if verify_form(B,target,rounded,outputs=outputs)and(complement_sum is None or 2*rounded[0]+sum(rounded[1:])==complement_sum):
        report.update(status='exact_integer_quaternary_form_from_LP',form=list(rounded))
    else:report.update(status='LP_feasible_integer_recovery_needed')
    return report


def integer_fit(B,target,environment,*,seconds=2,coefficient_cap=16,outputs=1,complement_sum=None):
    import gurobipy as gp
    if not .01<=seconds<=3 or not 1<=coefficient_cap<=128:
        raise ValueError('bounded integer count-form scout required')
    A,z=data(B,target,outputs)
    with gp.Model('one_quaternary_count_digit',env=environment)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=seconds
        model.Params.SoftMemLimit=.5;model.Params.SolutionLimit=1;model.Params.MIPFocus=1
        w=model.addMVar(A.shape[1],lb=-coefficient_cap,ub=coefficient_cap,vtype=gp.GRB.INTEGER)
        model.addMConstr(A,w,gp.GRB.GREATER_EQUAL,2*z)
        model.addMConstr(A,w,gp.GRB.LESS_EQUAL,2*z+1)
        if complement_sum is not None:model.addConstr(2*w[0]+w[1:].sum()==complement_sum)
        model.setObjective(0);model.optimize()
        report=dict(status='bounded_integer_count_search_no_incumbent_NOT_infeasibility',
            solver_status=int(model.Status),seconds=float(model.Runtime),form=None,coefficient_cap=coefficient_cap)
        if model.SolCount:
            form=tuple(map(int,np.rint(w.X)))
            if (not verify_form(B,target,form,outputs=outputs)or
                    complement_sum is not None and 2*form[0]+sum(form[1:])!=complement_sum):
                raise ValueError('integer count-form incumbent failed exact full-care replay')
            report.update(status='exact_integer_quaternary_form_from_MILP',form=list(form))
        return report


def verify_threshold_obstruction(B,target,certificate):
    """Exact signed convex-hull contradiction for ANY one-output QUBO.

    E(x,1)-E(x,0) is affine. Correct unique output on each cared row forces
    (1-2*z)*that affine value>0. A positive integer combination of these
    signed affine rows equal to zero is an exact contradiction, independent
    of coefficient size or the energy assigned to uncared input tuples.
    """
    A,z=data(B,target);rows=certificate.get('rows',[])
    if (not rows or len(rows)>A.shape[1]+1 or len({i for i,_ in rows})!=len(rows)
            or any(type(i)is not int or not 0<=i<len(A)or type(w)is not int or w<=0 for i,w in rows)
            or sum(w for _,w in rows)>=2**40):
        raise ValueError('bounded positive integer threshold-contradiction weights required')
    total=np.zeros(A.shape[1],dtype=np.int64)
    for i,w in rows:total+=w*(1-2*z[i])*A[i]
    if np.any(total):raise ValueError('signed affine rows do not cancel exactly')
    return dict(exact_one_output_quadratic_relation_obstruction=True,
        support_rows=len(rows),scope='this_fixed_input_cut_and_output_gauge_only')


def threshold_diagnostic(B,target,*,seconds=.5):
    """Cheap necessary test; verify a rationalized exact dual when possible."""
    from scipy.optimize import linprog
    if not .01<=seconds<=2:raise ValueError('bounded threshold diagnostic time required')
    A,z=data(B,target);signed=(1-2*z[:,None])*A
    primal=linprog(np.zeros(A.shape[1]),A_ub=-signed,b_ub=-np.ones(len(A)),
        bounds=[(None,None)]*A.shape[1],method='highs',options={'threads':1,'time_limit':seconds})
    report=dict(status='threshold_diagnostic_unresolved_NOT_infeasibility',primal_status=int(primal.status))
    if primal.success:
        for limit in(128,4096,65536):
            values=[Fraction(float(v)).limit_denominator(limit)for v in primal.x]
            denominator=math.lcm(*(v.denominator for v in values))
            if denominator.bit_length()>40:continue
            form=tuple(int(v*denominator)for v in values)
            if sum(map(abs,form))>=2**40:continue
            if np.all(signed@np.asarray(form,dtype=np.int64)>0):
                return dict(status='exact_threshold_possible_NOT_a_QUBO_certificate',integer_separator=list(form))
        return report
    if primal.status!=2:return report
    dual=linprog(np.zeros(len(A)),A_eq=np.vstack((signed.T,np.ones(len(A)))),
        b_eq=np.asarray([*([0]*A.shape[1]),1]),bounds=(0,None),method='highs',
        options={'threads':1,'time_limit':seconds})
    report['dual_status']=int(dual.status)
    if not dual.success:return report
    support=np.flatnonzero(dual.x>1e-10)
    if not len(support)or len(support)>A.shape[1]+1:return report
    # Rationalizing each floating weight separately can create an enormous
    # spurious LCM. A basic dual support instead defines a tiny exact integer
    # circuit. Recover its nullvector, then verify the whole signed identity.
    certificate=recover_threshold_dual(B,target,list(map(int,support)))
    if certificate is not None:
        return dict(status='exact_one_output_quadratic_obstruction',certificate=certificate,
            proof=verify_threshold_obstruction(B,target,certificate),
            recovery_method='exact_integer_nullvector_of_LP_support')
    for limit in(128,4096,65536):
        values=[Fraction(float(dual.x[i])).limit_denominator(limit)for i in support]
        denominator=math.lcm(*(v.denominator for v in values))
        if denominator.bit_length()>40:continue
        weights=[int(v*denominator)for v in values]
        if any(w<=0 for w in weights)or sum(weights)>=2**40:continue
        cert=dict(rows=[[int(i),w]for i,w in zip(support,weights)])
        try:proof=verify_threshold_obstruction(B,target,cert)
        except ValueError:continue
        return dict(status='exact_one_output_quadratic_obstruction',certificate=cert,proof=proof)
    return report


def recover_threshold_dual(B,target,support):
    from sympy import Matrix,ilcm
    A,z=data(B,target)
    if (not support or len(support)>A.shape[1]+1 or len(set(support))!=len(support)
            or any(type(i)is not int or not 0<=i<len(A)for i in support)):
        raise ValueError('bounded distinct exact dual support required')
    signed=(1-2*z[:,None])*A
    null=Matrix(signed[support].T.tolist()).nullspace()
    if len(null)!=1:return None
    values=list(null[0]);denominator=1
    for v in values:denominator=int(ilcm(denominator,int(v.q)))
    weights=[int(v*denominator)for v in values]
    if all(v<0 for v in weights):weights=[-v for v in weights]
    if any(v<=0 for v in weights):return None
    divisor=math.gcd(*weights);weights=[v//divisor for v in weights]
    if sum(weights)>=2**40:return None
    certificate=dict(rows=[[i,v]for i,v in zip(support,weights)])
    verify_threshold_obstruction(B,target,certificate)
    return certificate
