"""Recover a rational LP vertex from its active INTEGER equations.

Floating energies only propose tight rows. A full-rank modular minor is
solved over the integers, then the resulting primitive integer polynomial
must pass ALL original inequalities and required zeros exactly. There is
no denominator1024 guess and no numerical-only acceptance.
"""
import math
import numpy as np


def independent_rows(A):
    if A.ndim!=2 or not 1<=len(A)<=4096 or not 1<=A.shape[1]<=160 or A.dtype.kind not in 'biu':
        raise ValueError('explicit160-feature exact vertex-row profile required')
    prime=65521;basis={};selected=[]
    for i,row in enumerate(A):
        vector=np.asarray(row,dtype=np.int64)%prime
        for j in range(A.shape[1]):
            if not vector[j]:continue
            if j in basis:vector=(vector-int(vector[j])*basis[j])%prime
            else:
                vector=vector*pow(int(vector[j]),-1,prime)%prime
                basis[j]=vector;selected.append(i);break
        if len(selected)==A.shape[1]:break
    return selected


def recover(F,bounds,care,values,*,active_words=None,extra_equations=()):
    if (F.ndim!=2 or F.dtype.kind not in 'biu' or not 1<=F.shape[1]<=160 or not 1<=len(F)<=131072
            or F.nbytes>32*(1 << 20) or any(type(w) is not int or not 0<=w<len(F) for w in care)):
        raise ValueError('bounded original Boolean quadratic feature cone required')
    values=np.asarray(values,dtype=float);bounds=np.asarray(bounds)
    if values.shape!=(F.shape[1],) or bounds.shape!=(len(F),) or not np.all(np.isfinite(values)):
        raise ValueError('literal aligned finite LP point and bounds required')
    feature_bound=max(abs(int(F.min())),abs(int(F.max())))
    if feature_bound>100000 or bounds.dtype.kind not in 'biu':
        raise ValueError('bounded literal integer feature/equation heights required')
    d=F.shape[1];words=list(range(len(F))) if active_words is None else sorted(set(map(int,active_words)))
    if any(not 0<=w<len(F) for w in words):raise ValueError('original active-row indices required')
    energy=F[words]@values;gap=np.abs(energy-bounds[words])
    from sympy import Matrix
    from sympy.polys.matrices import DomainMatrix
    reports=[]
    if (len(extra_equations)>160 or any(len(row)!=d or any(type(v) is not int or abs(v)>100000 for v in row)
            or type(rhs) is not int or abs(rhs)>100000 for row,rhs in extra_equations)):
        raise ValueError('bounded literal extra active equations required')
    for tolerance in (1e-8,1e-6):
        tight=[words[i] for i in np.argsort(gap,kind='stable') if gap[i]<=tolerance][:2048]
        zero_axes=np.flatnonzero(np.abs(values)<=tolerance)
        A=np.vstack((F[care],F[tight],np.eye(d,dtype=np.int8)[zero_axes]))
        b=np.concatenate((np.zeros(len(care),dtype=np.int64),bounds[tight],np.zeros(len(zero_axes),dtype=np.int64)))
        if extra_equations:
            A=np.vstack((A,np.asarray([row for row,rhs in extra_equations],dtype=np.int64)))
            b=np.concatenate((b,np.asarray([rhs for row,rhs in extra_equations],dtype=np.int64)))
        selected=independent_rows(A)
        report=dict(tolerance=tolerance,candidate_rows=len(A),exact_modular_rank=len(selected));reports.append(report)
        if len(selected)!=d:continue
        M=DomainMatrix.from_Matrix(Matrix(A[selected].tolist()))
        R=DomainMatrix.from_Matrix(Matrix(b[selected].tolist()))
        numerator,denominator=M.solve_den(R)
        integers=list(map(int,list(numerator.to_Matrix())));D=int(denominator)
        if D<0:integers=[-v for v in integers];D=-D
        divisor=math.gcd(*integers) or 1;integers=[v//divisor for v in integers]
        report.update(exact_vertex_denominator=D,primitive_divisor=divisor,
            primitive_maxQ=max(map(abs,integers),default=0))
        if sum(map(abs,integers))*max(1,feature_bound)>=2**60:report['integer_height_guard']=True;continue
        q=np.asarray(integers,dtype=np.int64)
        if np.any(F[care]@q):report['exact_zero_equations_failed']=True;continue
        minimum=2**62;valid=True
        for start in range(0,len(F),4096):
            margin=F[start:start+4096]@q-bounds[start:start+4096]
            minimum=min(minimum,int(margin.min()))
            if np.any(margin<0):valid=False;break
        report['exact_full_original_cube_minimum_margin']=minimum
        if valid:
            return dict(status='exact_integer_full_cone_vertex_recovered',coefficients=tuple(map(int,q)),
                selected_active_equations=selected,original_tight_words=tight,zero_coefficient_axes=zero_axes.tolist(),
                exact_vertex_denominator=D,primitive_divisor=divisor,attempts=reports)
    return dict(status='exact_vertex_recovery_unresolved_NOT_infeasibility',coefficients=None,attempts=reports)
