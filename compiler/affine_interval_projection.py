"""Bounded Douglas-Rachford seeds for an affine promised-count labeling.

Projection onto the affine value space alternates with a nonconvex union
of allowed count intervals. This is a heuristic continuous seed method,
NOT integer feasibility or an infeasibility certificate. Every admission
must go through exact integer full-care range/output replay afterwards.
"""
import time
import numpy as np


def prepare(B):
    B=np.asarray(B,dtype=np.int64)
    if (B.ndim!=2 or not 1<=len(B)<=8192 or not 1<=B.shape[1]<=40
            or np.any((B!=0)&(B!=1))):raise ValueError('bounded literal Boolean chart required')
    A=np.column_stack((np.ones(len(B)),B));Q,R=np.linalg.qr(A,mode='reduced')
    if np.min(np.abs(np.diag(R)))<=1e-10*np.max(np.abs(np.diag(R))):
        raise ValueError('numerically deficient affine chart;not infeasibility')
    return dict(A=A,Q=Q,R=R)


def search(problem,H,seed,*,large_weight=4,iterations=250,seconds=1,relaxation=1):
    H=np.asarray(H,dtype=np.int64);z=np.asarray(seed,dtype=float).copy();A=problem['A'];Q=problem['Q']
    q=large_weight
    if (H.shape!=(len(A),) or z.shape!=H.shape or np.any((H!=0)&(H!=1))
            or not np.all(np.isfinite(z)) or type(q)is not int or not 4<=q<=16
            or not 1<=iterations<=1000 or not .05<=seconds<=5 or not .5<=relaxation<=1.5):
        raise ValueError('bounded continuous interval-projection seed required')
    if q==4:
        lo=np.column_stack((np.where(H==1,2,0),np.where(H==1,2,6)))
        hi=np.column_stack((np.where(H==1,5,1),np.where(H==1,5,7)))
    else:
        lo=np.column_stack((2*H,q+2*(1-H)));hi=lo+1
    started=time.monotonic();best=None;best_score=(float('inf'),float('inf'));used=0
    def project(values):
        clipped=np.maximum(lo,np.minimum(hi,values[:,None]));distance=np.abs(clipped-values[:,None])
        branch=np.argmin(distance,axis=1);chosen=clipped[np.arange(len(values)),branch]
        return chosen,branch,np.min(distance,axis=1)
    for used in range(1,iterations+1):
        affine=Q@(Q.T@z);_domain,branch,distance=project(affine)
        score=(float(distance.max()),float(distance.mean()))
        if score<best_score:
            best_score=score;best=(affine.copy(),branch.copy())
        if score[0]<=1e-7 or time.monotonic()-started>=seconds:break
        reflected=2*affine-z;domain,_branch,_distance=project(reflected)
        z+=relaxation*(domain-affine)
        if not np.all(np.isfinite(z)) or float(np.max(np.abs(z)))>1e7:break
    values,branch=best;coefficients=np.linalg.solve(problem['R'],Q.T@values)
    return dict(status='continuous_interval_seed_NOT_integer_feasibility',branches=branch,
        coefficients=list(map(float,coefficients)),best_max_interval_distance=best_score[0],
        best_mean_interval_distance=best_score[1],continuous_fit_found=best_score[0]<=1e-7,
        iterations=used,seconds=time.monotonic()-started)
