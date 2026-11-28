"""Exhaust the evaluation functions of affine square-root sign recharts."""
from itertools import product
import numpy as np


def rref(matrix,p):
    A=np.asarray(matrix,dtype=np.int64).copy()%p;row=0;pivots=[]
    for col in range(A.shape[1]):
        candidates=np.flatnonzero(A[row:,col])
        if not len(candidates):continue
        at=row+int(candidates[0]);A[[row,at]]=A[[at,row]];A[row]=A[row]*pow(int(A[row,col]),-1,p)%p
        for i in range(len(A)):
            if i!=row and A[i,col]:A[i]=(A[i]-A[i,col]*A[row])%p
        pivots.append(col);row+=1
        if row==len(A):break
    return A,pivots


def nullspace(matrix,p):
    A,pivots=rref(matrix,p);free=[i for i in range(A.shape[1])if i not in pivots];N=np.zeros((A.shape[1],len(free)),dtype=np.int64)
    for j,col in enumerate(free):
        N[col,j]=1
        for i,pivot in enumerate(pivots):N[pivot,j]=-A[i,col]%p
    return N


def inverse(matrix,p):
    n=len(matrix);A,pivots=rref(np.column_stack([matrix,np.eye(n,dtype=np.int64)]),p)
    if pivots[:n]!=list(range(n)):raise ValueError('finite field minor singular')
    return A[:,n:]


def enumerate_sign_recharts(design,old_values,p,maximum_rank=19):
    D=np.asarray(design,dtype=np.int64)%p;old=np.asarray(old_values,dtype=np.int64)%p
    if D.ndim!=2 or len(D)!=len(old):raise ValueError('aligned affine design required')
    zero=old==0;N=nullspace(D[zero],p);nonzero=~zero
    H=(D[nonzero]@N)*np.asarray([pow(int(v),-1,p)for v in old[nonzero]],dtype=np.int64)[:,None]%p
    _,columns=rref(H,p);rank=len(columns)
    if not rank or rank>maximum_rank:raise ValueError('bounded nonzero evaluation rank required')
    _,rows=rref(H[:,columns].T,p);minor=H[rows][:,columns];V=inverse(minor,p);K=N@nullspace(H,p)%p
    complete=True;out=[];valid_evaluations=0;tested=0
    for code in range(1<<(rank-1)):
        signs=np.asarray([1,*[1 if code>>i&1 else p-1 for i in range(rank-1)]],dtype=np.int64)
        t=np.zeros(H.shape[1],dtype=np.int64);t[columns]=V@signs%p;values=H@t%p;tested+=1
        if np.any((values!=1)&(values!=p-1)):continue
        valid_evaluations+=1;alpha=N@t%p
        if np.any((D@alpha%p)**2%p!=old*old%p):raise ValueError('sign rechart violated a complete source zero row')
        if K.shape[1]and p**K.shape[1]>4096:
            # Every evaluation function was exhausted,not every coefficient
            # representative of a large nullspace. Never call this UNSAT.
            rng=np.random.default_rng(1200+code);choices=[np.zeros(K.shape[1],dtype=np.int64),*rng.integers(0,p,size=(64,K.shape[1]))];complete=False
        else:choices=product(range(p),repeat=K.shape[1])
        for delta in choices:
            candidate=(alpha+K@np.asarray(delta,dtype=np.int64))%p
            out.append(dict(coefficients=list(map(int,candidate)),evaluation_code=code,
                zero_digit_columns=list(map(int,np.flatnonzero(candidate[1:]==0))) ))
    return dict(evaluation_rank=rank,affine_parameter_dimension=N.shape[1],coefficient_nullity=K.shape[1],
        sign_patterns_tested=tested,global_sign_quotiented=True,valid_evaluation_functions_up_to_sign=valid_evaluations,
        coefficient_realizations_exhaustive=complete,candidates=out)
