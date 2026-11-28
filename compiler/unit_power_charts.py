"""Unit-group power relabelings and exact prime-power affine readout fits.

If gcd(u,lambda(m))=1, (x,y)->(x**u,y**u) permutes the complete
inverse-unit relation. These are label changes, not discrete logarithms,
new physical variables, or promises of an efficient factor/range adapter.
Unit-scaled powers give the same affine feasibility, and u/-u differ only
by swapping ports, so neither redundant orbit is searched.
"""
import math
import numpy as np


def prime_power(modulus):
    if type(modulus)is not int or not 2<=modulus<=4096:
        raise ValueError('bounded prime-power modulus required')
    prime=next((p for p in range(2,math.isqrt(modulus)+1)if modulus%p==0),modulus)
    power=0;rest=modulus
    while rest%prime==0:rest//=prime;power+=1
    if rest!=1:raise ValueError('mixed-prime composites are outside this leaf experiment')
    exponent=(modulus//4 if power>=3 else modulus//2)if prime==2 else modulus//prime*(prime-1)
    return prime,power,exponent


def powers(modulus):
    _p,_a,exponent=prime_power(modulus)
    if exponent==1:return [1]
    return [u for u in range(1,exponent)if math.gcd(u,exponent)==1 and u<=(-u)%exponent]


def minor(matrix,modulus):
    A=np.asarray(matrix);prime,_power,_exponent=prime_power(modulus)
    if(A.ndim!=2 or not 1<=len(A)<=2048 or not 1<=A.shape[1]<=24 or A.dtype.kind not in'biu'):
        raise ValueError('bounded exact prime-power affine matrix required')
    A=A.astype(np.int64)%modulus;d=A.shape[1];basis={};pivots=[]
    for i,row in enumerate(A):
        value=row.copy()%prime
        for j,old in sorted(basis.items()):
            if value[j]:value=(value-int(value[j])*old)%prime
        nonzero=np.flatnonzero(value)
        if len(nonzero):
            j=int(nonzero[0]);basis[j]=value*pow(int(value[j]),-1,prime)%prime;pivots.append(i)
        if len(pivots)==d:break
    if len(pivots)!=d:raise ValueError('rank-deficient prime-power readouts need a separate torsion profile')
    M=np.column_stack((A[pivots],np.eye(d,dtype=np.int64)))
    for j in range(d):
        at=next(i for i in range(j,d)if math.gcd(int(M[i,j]),modulus)==1)
        if at!=j:M[[at,j]]=M[[j,at]]
        M[j]=M[j]*pow(int(M[j,j]),-1,modulus)%modulus
        for i in range(d):
            if i!=j:M[i]=(M[i]-M[i,j]*M[j])%modulus
    inverse=M[:,d:];identity=np.eye(d,dtype=np.int64)
    if np.any(A[pivots]@inverse%modulus!=identity)or np.any(inverse@A[pivots]%modulus!=identity):
        raise ValueError('two-sided exact unit-minor inverse failed')
    return dict(A=A,pivots=pivots,inverse=inverse,modulus=modulus)


def fit(prepared,targets):
    T=np.asarray(targets);A=prepared['A'];m=prepared['modulus']
    if T.ndim!=2 or T.shape[0]!=len(A)or not 1<=T.shape[1]<=512 or T.dtype.kind not in'biu':
        raise ValueError('bounded exact simultaneous readout target columns required')
    T=T.astype(np.int64)%m;coefficients=prepared['inverse']@T[prepared['pivots']]%m
    good=np.all((A@coefficients-T)%m==0,axis=0)
    return good,coefficients


def labels(parent,words,exponents):
    m=parent['modulus'];_prime,_power,order=prime_power(m)
    if (not exponents or len(exponents)>256 or any(type(u)is not int or u<1 or math.gcd(u,order)!=1 for u in exponents)
            or len(words)>2048 or parent['target']!=1):
        raise ValueError('bounded genuine unit-group automorphisms required')
    raw=np.asarray(words,dtype=np.uint64)
    if any(type(w)is not int or not 0<=w<1<<parent['variables']for w in words):
        raise ValueError('literal parent native words required')
    B=((raw[:,None]>>np.arange(parent['variables'],dtype=np.uint64))&1).astype(np.int64)
    x,y=[(parent[s+'_offset']+B@np.asarray(parent[s+'_weights'],dtype=np.int64))%m for s in('left','right')]
    if np.any(x*y%m!=1):raise ValueError('unit power source label is not a valid inverse')
    tables=np.asarray([[pow(value,u,m)for value in range(m)]for u in exponents],dtype=np.int64)
    return np.stack((tables[:,x].T,tables[:,y].T),axis=2)


def project(parent,axes):
    n=parent['variables'];m=parent['modulus'];axes=list(axes)
    if not axes or len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<n for i in axes):
        raise ValueError('distinct physical projection coordinates required')
    kept=[i for i in range(n)if i not in axes];chosen={}
    for word in parent['verification']['all_zero_words']:
        projected=sum((word>>i&1)<<j for j,i in enumerate(kept))
        if projected in chosen:
            # All bijections preserve an information collision. Retain the
            # exact original pair check, including redundant source zeros.
            original=chosen[projected]
            pair=lambda w:tuple((parent[s+'_offset']+sum(a*(w>>i&1)for i,a in enumerate(parent[s+'_weights'])))%m for s in('left','right'))
            if pair(original)!=pair(word):return dict(status='unit_bijection_cannot_recover_projected_label_collision')
        chosen[projected]=int(word)
    words=sorted(chosen);B=np.asarray([[(w>>j)&1 for j in range(len(kept))]for w in words],dtype=np.int64)
    return dict(status='projected_units_retain_information',kept=kept,words=words,
        source_words=[chosen[w]for w in words],bits=B,A=np.column_stack((np.ones(len(B),dtype=np.int64),B)))
