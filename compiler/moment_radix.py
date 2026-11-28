"""Recover affine Boolean-cube radix weights from an exact image multiset.

For centered Y=sum_i(w_i/2)*epsilon_i,even cumulants equal
kappa_2j(epsilon)*sum_i(w_i/2)^(2j). Newton identities recover the
degree-k polynomial of squared half-weights. If that polynomial splits
into nonzero squares,the literal signs are free and a complete image
comparison decides the candidate. No QUBO coefficient solver is involved.
"""
from math import comb
from .quadratic_residue_cover_bounds import rademacher_cumulants


def cumulants(moments,p):
    out=[0]*len(moments)
    for n in range(1,len(moments)):
        out[n]=(moments[n]-sum(comb(n-1,j-1)*out[j]*moments[n-j]for j in range(1,n)))%p
    return out


def squared_weight_polynomial(moments,p,k):
    if 2*k>=p:raise ValueError('moment order must be below the characteristic')
    target=cumulants(moments,p);rad=rademacher_cumulants(p,2*k)
    if any(not rad[2*j]for j in range(1,k+1)):return None
    powers=[0]+[target[2*j]*pow(rad[2*j],-1,p)%p for j in range(1,k+1)];elementary=[1]
    for r in range(1,k+1):elementary.append(sum((-1)**(j-1)*elementary[r-j]*powers[j]for j in range(1,r+1))*pow(r,-1,p)%p)
    return[(-1)**j*elementary[j]%p for j in range(k+1)]


def recover_weights(moments,p,k,center):
    polynomial=squared_weight_polynomial(moments,p,k)
    if polynomial is None:return None,'unsupported_zero_cumulant'
    if not polynomial[-1]:return None,'would_require_zero_digit'
    roots={x*x%p:x for x in range(1,p)};remaining=polynomial.copy();weights=[]
    def evaluate(P,x):
        v=0
        for c in P:v=(v*x+c)%p
        return v
    for root in sorted(roots):
        while len(remaining)>1 and not evaluate(remaining,root):
            quotient=[remaining[0]]
            for c in remaining[1:-1]:quotient.append((c+root*quotient[-1])%p)
            if(remaining[-1]+root*quotient[-1])%p:raise ValueError('synthetic division failed')
            remaining=quotient;w=2*roots[root]%p;weights.append(min(w,p-w))
    if len(remaining)!=1 or len(weights)!=k:return None,'squared_weight_polynomial_does_not_split_into_nonzero_squares'
    weights.sort();offset=(center-sum(weights))*pow(2,-1,p)%p
    return dict(weights=weights,offset=offset,squared_weight_polynomial=polynomial),'candidate_REQUIRES_full_image_check'


def image_counts(weights,offset,p):
    values=[offset%p]
    for w in weights:values +=[(v+w)%p for v in values]
    counts=[0]*p
    for v in values:counts[v]+=1
    return counts
