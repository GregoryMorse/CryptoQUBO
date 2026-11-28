"""Exact arithmetic locality screen BEFORE choosing or synthesizing a gate.

All Boolean functions of d existing inputs lie in the integer span of their
2**d minterms. If even this unconstrained span cannot recover an operand
readout, NO deterministic cell on those inputs can do so, regardless of
output count, coefficient size, or technology alphabet. This is a locality
test on a fixed chart, not a modular-QUBO or asymptotic lower bound.

Smith elimination over Z/2**r retains nonunit pivots. Negative decisions
carry an independently replayed modular left-annihilator witness. Lazy row
generation avoids large dense provenance matrices. Nothing is inferred
from a timeout, deficient field rank, or an unsuccessful gate search.
"""
from itertools import combinations
import numpy as np


def small_module_fit(matrix,targets,modulus):
    A=np.asarray(matrix);T=np.asarray(targets)
    if(type(modulus)is not int or not 2<=modulus<=32768 or modulus&(modulus-1)
            or A.ndim!=2 or not 1<=len(A)<=192 or not 1<=A.shape[1]<=26
            or T.ndim!=2 or T.shape[0]!=len(A)or not 1<=T.shape[1]<=2
            or A.dtype.kind not in'biu'or T.dtype.kind not in'biu'):
        raise ValueError('bounded exact small dyadic module system required')
    original=A.astype(np.int64)%modulus;wanted=T.astype(np.int64)%modulus
    A=original.copy();B=wanted.copy();n,d=A.shape;V=np.eye(d,dtype=np.int64);W=np.eye(n,dtype=np.int64);rank=0
    def negative(row,scale):
        witness=W[row]*scale%modulus;values=witness@wanted%modulus
        if np.any(witness@original%modulus)or not np.any(values):raise ValueError('exact locality annihilator failed replay')
        return dict(status='exact_module_nonmembership',annihilator=witness.tolist(),target_obstruction=values.tolist())
    for k in range(min(n,d)):
        block=A[k:,k:];orders=np.where(block==0,modulus,block&-block);divisor=int(orders.min())
        if divisor==modulus:break
        i,j=map(int,np.argwhere(orders==divisor)[0]);i+=k;j+=k
        A[[k,i]]=A[[i,k]];B[[k,i]]=B[[i,k]];W[[k,i]]=W[[i,k]]
        A[:,[k,j]]=A[:,[j,k]];V[:,[k,j]]=V[:,[j,k]]
        inv=pow(int(A[k,k])//divisor,-1,modulus)
        A[k]=A[k]*inv%modulus;B[k]=B[k]*inv%modulus;W[k]=W[k]*inv%modulus
        factors=A[k+1:,k]//divisor
        A[k+1:]=(A[k+1:]-factors[:,None]*A[k])%modulus
        B[k+1:]=(B[k+1:]-factors[:,None]*B[k])%modulus
        W[k+1:]=(W[k+1:]-factors[:,None]*W[k])%modulus
        factors=A[k,k+1:]//divisor
        V[:,k+1:]=(V[:,k+1:]-V[:,k,None]*factors[None,:])%modulus
        A[k,k+1:]=0;rank+=1
        if np.any(B[k]%divisor):return negative(k,modulus//divisor)
    for row in range(rank,n):
        if np.any(B[row]):return negative(row,1)
    Y=np.zeros((d,T.shape[1]),dtype=np.int64)
    for j in range(rank):Y[j]=B[j]//int(A[j,j])
    X=V@Y%modulus
    if np.any((original@X-wanted)%modulus):raise ValueError('exact module solution failed complete supplied equations')
    return dict(status='exact_module_membership',coefficients=X.tolist(),smith_rank=rank)


def lazy_module_fit(matrix,targets,modulus,*,max_rows=96):
    A=np.asarray(matrix,dtype=np.int64)%modulus;T=np.asarray(targets,dtype=np.int64)%modulus
    if A.ndim!=2 or not 1<=len(A)<=2048 or not 12<=max_rows<=192:raise ValueError('bounded lazy locality system required')
    rows=list(dict.fromkeys(map(int,np.linspace(0,len(A)-1,min(12,len(A)),dtype=np.int64))));iterations=0
    while True:
        result=small_module_fit(A[rows],T[rows],modulus);iterations+=1
        if result['status']=='exact_module_nonmembership':
            w=np.asarray(result['annihilator'],dtype=np.int64)
            if np.any(w@A[rows]%modulus)or not np.any(w@T[rows]%modulus):raise ValueError('source-row locality proof failed')
            return dict(result,rows=rows,iterations=iterations,all_source_equations_checked=True)
        X=np.asarray(result['coefficients'],dtype=np.int64);bad=np.flatnonzero(np.any((A@X-T)%modulus,axis=1))
        if not len(bad):return dict(result,rows=rows,iterations=iterations,all_source_equations_checked=True)
        if len(rows)>=max_rows:return dict(status='row_budget_unresolved_NOT_nonmembership',rows=rows,iterations=iterations)
        # One real source equation is a rigorous new constraint, not a heuristic rejection.
        rows.append(int(bad[0]))


def function_scope(prepared,input_values):
    values=np.asarray(input_values)
    if(values.ndim!=2 or not 1<=values.shape[1]<=5 or values.shape[0]!=len(prepared['A'])
            or values.dtype.kind not in'biu'or np.any((values!=0)&(values!=1))):
        raise ValueError('one through five existing Boolean-valued inputs on the complete care required')
    values=values.astype(np.int64);d=values.shape[1]
    m=prepared['modulus'];p=prepared['pivots']
    if np.any((values-prepared['K']@values[p])%m):
        raise ValueError('input coordinates must already be in the retained affine readout module')
    # Constant and literal monomials are already in the retained affine module.
    # This holds for Boolean-AFFINE virtual input forms as well as native bits.
    columns=[]
    for size in range(2,d+1):
        for axes in combinations(range(d),size):columns.append(np.prod(values[:,axes],axis=1))
    if not columns:
        return dict(status='exact_affine_only_scope',target_already_affine=not np.any(prepared['residual_targets']))
    F=np.column_stack(columns)
    residual=(F-prepared['K']@F[p])%m;wanted=prepared['residual_targets']
    result=lazy_module_fit(residual,wanted,m)
    if result['status']=='exact_module_nonmembership':
        w=np.asarray(result['annihilator'],dtype=np.int64);rows=result['rows']
        if np.any(w@residual[rows]%m)or not np.any(w@wanted[rows]%m):raise ValueError('any-function locality witness failed')
    return dict(result,nonlinear_function_basis_columns=len(columns),input_variables=d)


def dyadic_row_span_inclusion(generators, queries, modulus):
    """Test all rows against a dyadic row module, retaining even pivots."""
    A=np.array(generators,dtype=np.int64,copy=True)%modulus
    B=np.array(queries,dtype=np.int64,copy=True)%modulus
    if (modulus<2 or modulus&(modulus-1) or A.ndim!=2 or B.ndim!=2 or
            A.shape[1]!=B.shape[1] or max(len(A),len(B))>2048 or A.shape[1]>64):
        raise ValueError('bounded dyadic row-module comparison required')
    rank=0
    for k in range(min(A.shape)):
        block=A[k:,k:];orders=np.where(block==0,modulus,block&-block)
        divisor=int(orders.min())
        if divisor==modulus:break
        i,j=map(int,np.argwhere(orders==divisor)[0]);i+=k;j+=k
        A[[k,i]]=A[[i,k]];A[:,[k,j]]=A[:,[j,k]];B[:,[k,j]]=B[:,[j,k]]
        A[k]=A[k]*pow(int(A[k,k])//divisor,-1,modulus)%modulus
        A[k+1:]=(A[k+1:]-(A[k+1:,k]//divisor)[:,None]*A[k])%modulus
        factors=A[k,k+1:]//divisor
        B[:,k+1:]=(B[:,k+1:]-B[:,k,None]*factors)%modulus
        A[k,k+1:]=0;rank+=1
    return ((np.all(B[:,:rank]%A.diagonal()[:rank]==0,axis=1) if rank else np.ones(len(B),dtype=bool))
            & np.all(B[:,rank:]==0,axis=1))


def constant_slice_reduction(projection, inputs, extra_input):
    """Certify a sound reduction of a five-input problem to an old four-input one.

    The old target is a function of only the four inputs. If a constant
    slice covers every old input word and spans all within-word affine
    differences after dropping the fifth column, its restricted QUBO can
    be used at the old scope. Any contribution of the dropped bit on the
    slice is constant and can be absorbed in the affine offset.
    """
    bits=projection['bits'];P=projection['prepared'];m=P['modulus']
    if len(inputs)!=4 or len(set([*inputs,extra_input]))!=5:
        raise ValueError('five distinct retained inputs required')
    labels=bits[:,inputs]@(1<<np.arange(4));z=bits[:,extra_input]
    A=np.delete(P['A'],extra_input+1,axis=1)
    result=[]
    for value in range(2):
        indices=np.flatnonzero(z==value);first=np.full(16,-1,dtype=np.int64)
        first[labels[indices]]=indices
        missing=np.flatnonzero(first<0).tolist()
        if missing:
            result.append(dict(slice=value,missing_input_words=missing,transfer_proved=False));continue
        differences=A-A[first[labels]]
        relevant=np.any(differences,axis=0)
        slice_rows=np.unique(differences[indices][:,relevant],axis=0)
        query_rows=np.unique(differences[:,relevant],axis=0)
        included=dyadic_row_span_inclusion(slice_rows,query_rows,m)
        # Stronger pullback: allow a DIFFERENT affine coefficient vector
        # on the complete chart. Any slice-local readout is A_refs*D, with
        # slice_rows*D=0. It extends iff all affine-quotient rows annihilate
        # every such D. Over this finite dyadic ring, double annihilation
        # recovers the row module exactly.
        pulled=A[first[labels]];pivots=P['pivots']
        quotient=(pulled-P['K']@pulled[pivots])%m
        quotient=np.unique(quotient[:,relevant],axis=0)
        adjusted=dyadic_row_span_inclusion(slice_rows,quotient,m)
        result.append(dict(slice=value,slice_rows=len(slice_rows),query_rows=len(query_rows),
                           unmatched_rows=int(np.count_nonzero(~included)),
                           affine_pullback_unmatched_rows=int(np.count_nonzero(~adjusted)),
                           transfer_proved=bool(np.all(included)or np.all(adjusted))))
    return result
