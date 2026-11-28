"""Direct two-output count fitting without prescribing either output table.

For S in0..7, parity(floor(S/2)) is1 precisely on S in[2,5]. Thus
P(S-2u-4v) can represent a parity by an affine BAND, rather than an affine
threshold. Odd gauges make the target complement-even; impose sum7.
Spectral contrast between outside/inside spin second moments seeds the
otherwise discrete choice of which side each outside point occupies.
Each LP fixes those sides only. Every positive is replayed as exact integers;
failed directions are NOT infeasibility. Output bits may depend on ALL
retained coordinates, not just a chosen three-state truth table.
"""
import numpy as np
from compiler.quaternary_carry_fit import data


def verify_slab_form(B,target,form):
    A,z=data(B,target)
    if (len(form)!=A.shape[1]or any(type(v)is not int for v in form)
            or sum(map(abs,form))>=2**40):raise ValueError('bounded exact slab count form required')
    S=A@np.asarray(form,dtype=np.int64)
    return bool(2*form[0]+sum(form[1:])==7 and np.all((S>=0)&(S<=7))
                and np.array_equal(((S//2)&1)^((S//4)&1),z))


def spectral_directions(B,target,maximum=3):
    A,z=data(B,target);spins=2*A[:,1:]-1
    if not np.any(z==0)or not np.any(z==1):return []
    outside=spins[z==0];inside=spins[z==1]
    contrast=outside.T@outside/len(outside)-inside.T@inside/len(inside)
    values,vectors=np.linalg.eigh(contrast)
    return [vectors[:,i]for i in np.argsort(values)[::-1][:maximum]if values[i]>1e-10]


def bounds_for(B,target,direction):
    A,z=data(B,target);direction=np.asarray(direction,dtype=np.float64)
    if direction.shape!=(A.shape[1]-1,)or not np.all(np.isfinite(direction)):
        raise ValueError('aligned finite spectral direction required')
    high=(2*A[:,1:]-1)@direction>=0
    low=np.where(z==1,2,np.where(high,6,0));upper=np.where(z==1,5,np.where(high,7,1))
    return A,low,upper


def fit_slab(B,target,direction,*,seconds=.3,environment=None,integer_seconds=2):
    from scipy.optimize import linprog
    A,low,upper=bounds_for(B,target,direction);d=A.shape[1]
    inequalities=np.vstack((np.column_stack((A,np.zeros(len(A)))),np.column_stack((-A,np.zeros(len(A)))),
        np.column_stack((np.eye(d),-np.ones(d))),np.column_stack((-np.eye(d),-np.ones(d)))))
    result=linprog([*([0]*d),1],A_ub=inequalities,b_ub=np.concatenate((upper,-low,np.zeros(2*d))),
        A_eq=[[2,*([1]*(d-1)),0]],b_eq=[7],bounds=[(None,None)]*d+[(0,None)],
        method='highs',options={'threads':1,'time_limit':seconds})
    report=dict(status='fixed_sides_LP_no_positive_NOT_infeasibility',LP_status=int(result.status),form=None)
    if not result.success:return report
    rounded=tuple(map(int,np.rint(result.x[:d])))
    if verify_slab_form(B,target,rounded):
        return dict(status='exact_two_output_count_from_LP',form=list(rounded))
    report['status']='real_slab_found_integer_recovery_needed'
    if environment is None:return report
    import gurobipy as gp
    with gp.Model('integer_two_output_slab',env=environment)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=integer_seconds
        model.Params.SoftMemLimit=.5;model.Params.SolutionLimit=1;model.Params.MIPFocus=1
        w=model.addMVar(d,vtype=gp.GRB.INTEGER,lb=-16,ub=16)
        model.addMConstr(A,w,gp.GRB.GREATER_EQUAL,low);model.addMConstr(A,w,gp.GRB.LESS_EQUAL,upper)
        model.addConstr(2*w[0]+w[1:].sum()==7);model.setObjective(0);model.optimize()
        report.update(integer_status=int(model.Status),coefficient_scout_cap=16)
        if model.SolCount:
            form=tuple(map(int,np.rint(w.X)))
            if not verify_slab_form(B,target,form):raise ValueError('integer slab failed exact full-care count replay')
            report.update(status='exact_two_output_count_from_MILP',form=list(form))
    return report
