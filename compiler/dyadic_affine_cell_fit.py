"""Exact affine quotient and batched one-new-Boolean-column readout fitting.

An odd-determinant pivot minor makes the quotient exact over Z/2^r. Singular
mod-2 bases fail closed; they need a separate torsion profile. Candidate
column multipliers include nonunits: no illegal division modulo2^r.
"""
import numpy as np


def prepare(matrix,targets,modulus):
    A=np.asarray(matrix);T=np.asarray(targets)
    if (type(modulus)is not int or not 4<=modulus<=4096 or modulus&(modulus-1)
            or A.ndim!=2 or not 1<=A.shape[1]<=24 or not 1<=len(A)<=2048
            or T.shape!=(len(A),2)or A.dtype.kind not in'biu'or T.dtype.kind not in'biu'):
        raise ValueError('bounded exact two-port affine readout system required')
    A=A.astype(np.int64)%modulus;T=T.astype(np.int64)%modulus;basis={};pivots=[];d=A.shape[1]
    for i,row in enumerate(A):
        word=sum((int(v)&1)<<j for j,v in enumerate(row))
        for j,b in sorted(basis.items()):
            if word>>j&1:word^=b
        if word:
            j=(word&-word).bit_length()-1;basis[j]=word;pivots.append(i)
        if len(pivots)==d:break
    if len(pivots)!=d:raise ValueError('nonunit affine basis needs a separate torsion profile')
    M=np.column_stack((A[pivots],np.eye(d,dtype=np.int64)))
    for j in range(d):
        at=next(i for i in range(j,d)if M[i,j]&1)
        if at!=j:M[[j,at]]=M[[at,j]]
        M[j]=M[j]*pow(int(M[j,j]),-1,modulus)%modulus
        for i in range(d):
            if i!=j:M[i]=(M[i]-M[i,j]*M[j])%modulus
    inverse=M[:,d:]
    if np.any(A[pivots]@inverse%modulus!=np.eye(d,dtype=np.int64)):
        raise ValueError('exact affine pivot inverse failed replay')
    K=A@inverse%modulus;residual=(T-K@T[pivots])%modulus
    return dict(A=A,T=T,modulus=modulus,pivots=pivots,inverse=inverse,K=K,residual_targets=residual)


def fit(prepared,columns):
    F=np.asarray(columns);A,T,m=prepared['A'],prepared['T'],prepared['modulus']
    if (F.ndim!=2 or F.shape[0]!=len(A)or not 1<=F.shape[1]<=128
            or F.dtype.kind not in'biu'or np.any((F!=0)&(F!=1))):
        raise ValueError('bounded batch of literal Boolean cell columns required')
    F=F.astype(np.int64);p=prepared['pivots'];R=(F-prepared['K']@F[p])%m;R=R.T
    wanted=prepared['residual_targets'];width=m.bit_length()-1
    valuation=np.asarray([width if v==0 else(v&-v).bit_length()-1 for v in range(m)])
    orders=valuation[R];at=np.argmin(orders,axis=1);power=orders[np.arange(len(R)),at]
    divisors=1<<power;orders=m//divisors
    inverses=np.asarray([pow(int(R[i,j]//d),-1,int(o))if o>1 else 0
                         for i,(j,d,o)in enumerate(zip(at,divisors,orders))],dtype=np.int64)
    multipliers=(wanted[at]//divisors[:,None]*inverses[:,None])%orders[:,None]
    good=np.all(wanted[None,:,:]%divisors[:,None,None]==0,axis=(1,2))
    good&=np.all((R[:,:,None]*multipliers[:,None,:]-wanted[None,:,:])%m==0,axis=(1,2))
    answers=[]
    for i in map(int,np.flatnonzero(good)):
        b=multipliers[i];base=prepared['inverse']@(T[p]-F[p,i,None]*b[None,:])%m
        if np.any((A@base+F[:,i,None]*b[None,:]-T)%m):raise ValueError('new-cell affine readout failed all original rows')
        answers.append(dict(column=i,base_coefficients=base.tolist(),new_column_coefficients=b.tolist()))
    return answers
