"""Exact arithmetic subproblems for a binary coordinate-selection master.

Given selected dictionary columns V_S, either return all affine freedom in
V_S W=T, or a functional w with w V_S=0 and w T!=0. Every spanning support
must then include a column j with w V_j!=0. This excludes a whole field
flat, not just one selected set. No integer weights, quotients or Big-M.
"""
import numpy as np
from .modular_boolean_dictionary import (
    rref_mod_prime,nullspace_mod_prime,independent_column_readout)


def selected_readouts(columns,targets,selected,prime):
    V=np.asarray(columns);T=np.asarray(targets);S=list(map(int,selected))
    if (V.ndim!=2 or T.ndim!=2 or len(T)!=len(V)or V.dtype.kind not in 'biu'or
            T.dtype.kind not in 'biu'or len(S)!=len(set(S))or any(not 0<=j<V.shape[1]for j in S)):
        raise ValueError('compatible exact field matrices and distinct support required')
    V=V.astype(np.int64)%prime;T=T.astype(np.int64)%prime;A=V[:,S]
    _,pivots=rref_mod_prime(A,prime);left=nullspace_mod_prime(A.T,prime)
    if np.any(left@T%prime):
        return dict(feasible=False,selected_rank=len(pivots),left_nullspace=left,
            particular=None,nullspace=None)
    W=np.zeros((len(S),T.shape[1]),dtype=np.int64)
    if pivots:
        values=independent_column_readout(A[:,pivots],T,prime)
        if values is None:raise AssertionError('exact span and readout minor disagree')
        W[pivots]=values
    if np.any(A@W%prime!=T):raise AssertionError('selected field readout failed replay')
    kernel=nullspace_mod_prime(A,prime)
    return dict(feasible=True,selected_rank=len(pivots),left_nullspace=left,
        particular=W,nullspace=kernel)


def verify_span_cut(columns,targets,prime,cut):
    V=np.asarray(columns,dtype=np.int64)%prime;T=np.asarray(targets,dtype=np.int64)%prime
    w=cut['annihilating_functional'];S=cut['excluded_selected_support']
    if (len(w)!=len(V)or any(type(v)is not int or not 0<=v<prime for v in w)or
            len(S)!=len(set(S))or any(type(j)is not int or not 0<=j<V.shape[1]for j in S)):
        raise ValueError('exact field functional and support required')
    w=np.asarray(w,dtype=np.int64);products=w@V%prime;target=w@T%prime
    if np.any(products[S])or not np.any(target):raise ValueError('functional does not separate the selected span')
    wanted=np.flatnonzero(products).tolist()
    if not wanted or wanted!=cut['resolving_dictionary_indices']or target.tolist()!=cut['target_products']:
        raise ValueError('field-flat support clause changed')
    return True


def span_cuts(columns,targets,selected,prime,*,maximum=3,seed=20261028):
    """Greedily enlarge nonspanning flats for stronger, still exact clauses."""
    if not 1<=maximum<=4:raise ValueError('bounded field-flat cut portfolio required')
    V=np.asarray(columns,dtype=np.int64)%prime;T=np.asarray(targets,dtype=np.int64)%prime
    S=sorted(map(int,selected));solution=selected_readouts(V,T,S,prime)
    if solution['feasible']:return []
    N=solution['left_nullspace'];U=N@V%prime;H=N@T%prime;t=len(N)
    rng=np.random.default_rng(seed);orders=[np.arange(V.shape[1]),np.arange(V.shape[1])[::-1]]
    orders.extend(rng.permutation(V.shape[1])for _ in range(maximum))
    found={}
    for order in orders[:maximum]:
        R=np.eye(t,dtype=np.int64)
        for j in order:
            value=R@U[:,j]%prime
            if not np.any(value):continue
            K=nullspace_mod_prime(value[None,:],prime);trial=K@R%prime
            if len(trial)and np.any(trial@H%prime):R=trial
            if len(R)==1:break
        for row in R:
            w=row@N%prime
            if not np.any(w@T%prime):continue
            first=int(np.flatnonzero(w)[0]);w=w*pow(int(w[first]),-1,prime)%prime
            resolving=np.flatnonzero(w@V%prime).tolist()
            cut=dict(annihilating_functional=w.tolist(),excluded_selected_support=S,
                resolving_dictionary_indices=resolving,target_products=(w@T%prime).tolist(),
                field_modulus=prime,coefficient_quotient_or_Big_M_used=False)
            verify_span_cut(V,T,prime,cut);found.setdefault(tuple(resolving),cut)
    ordered=sorted(found.values(),key=lambda c:(len(c['resolving_dictionary_indices']),c['resolving_dictionary_indices']))
    retained=[]
    for cut in ordered:
        indices=set(cut['resolving_dictionary_indices'])
        if not any(set(old['resolving_dictionary_indices'])<=indices for old in retained):retained.append(cut)
    if not retained:raise AssertionError('missing exact separation for a nonspanning support')
    return retained[:maximum]


def containing_flat(columns,selected,prime):
    """Exact closure of a selected column span in the finite dictionary."""
    V=np.asarray(columns,dtype=np.int64)%prime;S=list(map(int,selected))
    if len(S)!=len(set(S))or any(not 0<=j<V.shape[1]for j in S):raise ValueError('distinct bounded flat seed required')
    _,pivots=rref_mod_prime(V[:,S],prime)
    basis=[S[j]for j in pivots];normals=nullspace_mod_prime(V[:,basis].T,prime)
    canonical,_=rref_mod_prime(normals,prime)
    allowed=np.flatnonzero(np.all(normals@V%prime==0,axis=0)).tolist()
    if not set(S)<=set(allowed):raise AssertionError('flat closure lost its seed')
    return dict(rank=len(basis),basis_columns=basis,annihilator=canonical.tolist(),
        allowed_dictionary_indices=allowed)
