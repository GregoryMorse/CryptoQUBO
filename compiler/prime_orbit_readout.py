"""Fit two affine prime-field readouts after a coverage-preserving orbit switch."""
from itertools import product

import numpy as np


def _eliminate(table,columns,p):
    matrix=np.asarray(table,dtype=np.int64).copy()%p;rows=len(matrix);pivots=[]
    for j in range(columns):
        k=len(pivots);head=np.flatnonzero(matrix[k:,j]);
        if not len(head):continue
        i=k+int(head[0]);matrix[[k,i]]=matrix[[i,k]]
        matrix[k]=matrix[k]*pow(int(matrix[k,j]),-1,p)%p
        v=matrix[:,j].copy();v[k]=0
        matrix=(matrix-v[:,None]*matrix[k])%p;pivots.append(j)
    return matrix,pivots


def _signed_channel(A,value,orbit,p,free_limit,solution_limit):
    reps=sorted({int(o) for o,v in zip(orbit,value) if v%p});keys={o:i for i,o in enumerate(reps[1:])}
    changes=np.zeros((len(A),len(keys)),dtype=np.int64)
    for i,o in enumerate(orbit):
        if int(o) in keys:changes[i,keys[int(o)]]=-2*value[i]
    d=A.shape[1];g=len(keys);table,pivots=_eliminate(np.column_stack((A,value,changes)),d,p)
    k=len(pivots)
    rules,chosen=_eliminate(np.column_stack((table[k:,d+1:],-table[k:,d])),g,p)
    q=len(chosen);unused=[i for i in range(g) if i not in chosen]
    if np.any(rules[q:,-1]):return [],False,len(unused)
    if len(unused)>free_limit:return [],True,len(unused)
    out=[]
    for free in product((0,1),repeat=len(unused)):
        bits=np.zeros(g,dtype=np.int64);bits[unused]=free
        v=(rules[:q,-1]-rules[:q,:g]@bits)%p
        if np.any(v>1):continue
        bits[chosen]=v
        C=np.zeros(d,dtype=np.int64);C[pivots]=(table[:k,d]+table[:k,d+1:]@bits)%p
        if np.any((A@C-value-changes@bits)%p):raise ValueError('signed scalar affine readout failed')
        out.append((C,[reps[i+1] for i in np.flatnonzero(bits)]))
        if len(out)>=solution_limit:return out,True,len(unused)
    return out,False,len(unused)


def _fit_klein(A,T,p,free_limit,solution_limit):
    """Fit the sum and difference channels independently (2 is a unit)."""
    x,y=T.T;trace=(x+y)%p;difference=(x-y)%p
    orbit=np.minimum.reduce((x,y,(-x)%p,(-y)%p))
    sums,limit_s,free_s=_signed_channel(A,trace,orbit,p,free_limit,solution_limit)
    diffs,limit_d,free_d=_signed_channel(A,difference,orbit,p,free_limit,solution_limit)
    result=dict(orbits=len(set(map(int,orbit))),free=[free_s,free_d],solutions=[])
    if (not sums and not limit_s) or (not diffs and not limit_d):
        return dict(result,status='exact_no_klein_orbit_readout')
    if not sums or not diffs:return dict(result,status='unresolved_free_orbit_budget')
    half=pow(2,-1,p)
    for (S,s),(D,t) in product(sums,diffs):
        C=half*np.column_stack((S+D,S-D))%p;R=A@C%p
        if set(map(int,R[:,0]))!=set(range(1,p)) or np.any(R[:,0]*R[:,1]%p!=1):
            raise ValueError('combined trace/difference readout failed coverage')
        result['solutions'].append(dict(coefficients=C.tolist(),switched=dict(trace=s,difference=t)))
        if len(result['solutions'])>=solution_limit:return dict(result,status='orbit_solution_cap')
    return dict(result,status='orbit_solution_cap' if limit_s or limit_d else 'orbit_readouts_complete')


def fit(A,T,p,operation,*,free_limit=10,solution_limit=8):
    """Exact within one involution's orbit grammar, unless a limit is reported.

    The orbit choice is a bit per two-element orbit. Eliminating the affine
    coefficients produces a linear system over the PRIME field in those
    bits. Enumerate only the free orbit coordinates, whose domain is {0,1}.
    """
    from sat_qubo.modular_qubo import _is_prime

    A=np.asarray(A,dtype=np.int64);T=np.asarray(T,dtype=np.int64)%p
    if (not _is_prime(p) or not 3<=p<=127 or not 1<=len(A)<=512 or A.ndim!=2
            or A.shape[1]>24 or T.shape!=(len(A),2) or np.any(T[:,0]*T[:,1]%p!=1)
            or set(map(int,T[:,0]))!=set(range(1,p))):raise ValueError('complete prime inverse chart required')
    if operation=='klein':return _fit_klein(A,T,p,free_limit,solution_limit)
    partner=(-T)%p if operation=='negation' else T[:,::-1] if operation=='inversion' else None
    if partner is None:raise ValueError('unknown orbit involution')
    reps=sorted({min(int(x),int(y)) for x,y in zip(T[:,0],partner[:,0]) if x!=y});s=len(reps)
    # Switching every orbit is the global involution: an affine gauge.
    # Hold the first orbit fixed. Other orbit variables are physical neither
    # in the child decoder nor in its QUBO, only during construction.
    ids={r:i for i,r in enumerate(reps[1:])};g=len(ids);d=A.shape[1]
    delta=np.zeros((len(A),g,2),dtype=np.int64)
    for row,(x,y) in enumerate(zip(T[:,0],partner[:,0])):
        if x!=y and min(int(x),int(y)) in ids:delta[row,ids[min(int(x),int(y))]]=partner[row]-T[row]
    matrix,pivots=_eliminate(np.column_stack((A,T[:,0],T[:,1],delta[:,:,0],delta[:,:,1])),d,p)
    k=len(pivots);R=matrix[k:]
    system=np.vstack((np.column_stack((R[:,d+2:d+2+g],-R[:,d])),
                      np.column_stack((R[:,d+2+g:],-R[:,d+1]))))
    rules,chosen=_eliminate(system,g,p);q=len(chosen)
    status=dict(orbits=s,free=g-q,solutions=[])
    if np.any(rules[q:,-1]):return dict(status,status='exact_inconsistent_orbit_readout')
    if g-q>free_limit:return dict(status,status='unresolved_free_orbit_budget')
    unused=[j for j in range(g) if j not in chosen]
    for free in product((0,1),repeat=len(unused)):
        bits=np.zeros(g,dtype=np.int64);bits[unused]=free
        values=(rules[:q,-1]-rules[:q,:g]@bits)%p
        if np.any(values>1):continue
        bits[chosen]=values
        labels=(T+np.einsum('nkd,k->nd',delta,bits))%p
        C=np.zeros((d,2),dtype=np.int64)
        C[pivots,0]=(matrix[:k,d]+matrix[:k,d+2:d+2+g]@bits)%p
        C[pivots,1]=(matrix[:k,d+1]+matrix[:k,d+2+g:]@bits)%p
        if np.any((A@C-labels)%p) or set(map(int,labels[:,0]))!=set(range(1,p)) or np.any(labels[:,0]*labels[:,1]%p!=1):
            raise ValueError('orbit readout failed integer label replay')
        status['solutions'].append(dict(coefficients=C.tolist(),switched=[reps[i+1] for i in np.flatnonzero(bits)]))
        if len(status['solutions'])>=solution_limit:return dict(status,status='orbit_solution_cap')
    return dict(status,status='orbit_readouts_complete' if status['solutions'] else 'exact_no_binary_orbit_switch')
