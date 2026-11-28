"""Arithmetic lower bounds for affine subset-sum square-output decoders.

Every k-digit image S is invariant under y->t-y,where
t=2*offset+sum(weights). Covering A=QR(p) including0 therefore requires
S to contain A union(t-A). For t!=0,

 |A intersect(t-A)|=(p+2-chi(-1)+2*chi(t))/4.

Expand 1_A(x)=(1+chi(x)+[x=0])/2. The only character sum needed is
sum chi(x(x-t))=-1 for nonzero t:the conic y^2=x(x-t) has p-1 points,
by factoring (2x-t-2y)(2x-t+2y)=t^2 into two nonzero field elements.

For p=3 mod4 the minimum union size is (3p-1)/4,not merely(p+1)/2.
This applies to arbitrary wrapped/signed/repeated affine output weights.
It is a decoder-cover bound,NOT a QUBO variable or coefficient theorem.
"""
from math import isqrt,comb


def is_prime(p):return p>=2 and not any(p%d==0 for d in range(2,isqrt(p)+1))


def intersection_size(p,t):
    if not is_prime(p)or p==2:raise ValueError('odd prime required')
    t%=p
    if not t:return (p+1)//2 if p%4==1 else 1
    chi=1 if pow(t,(p-1)//2,p)==1 else-1
    return(p+2-(1 if p%4==1 else-1)+2*chi)//4


def union_lower_bound(p,t):return p+1-intersection_size(p,t)


def rademacher_cumulants(p,order):
    moments=[1 if j%2==0 else 0 for j in range(order+1)];cumulants=[0]*(order+1)
    for n in range(1,order+1):
        cumulants[n]=(moments[n]-sum(comb(n-1,j-1)*cumulants[j]*moments[n-j]for j in range(1,n)))%p
    return cumulants


def tight_minus_three_obstruction(p):
    """A uniform moment obstruction,not a table of finite search failures.

    If p=2^(k+1)-3,an output k-cube has q+1raw words for q=(p+1)/2
    quadratic residues. Symmetry forces center0;zero occurs twice,each
    nonzero residue once. Its moments through2k vanish when2k<(p-1)/2.
    Nonzero Rademacher cumulants give the first k power sums of squared
    digit weights all zero. Newton identities force every weight zero.
    """
    power=p+3
    if not is_prime(p)or power&(power-1):return False
    k=power.bit_length()-2
    if k<1 or 2*k>=(p-1)//2 or p<=2*k:return False
    if (3*p+1)//4<=(1<<k):return False
    cumulants=rademacher_cumulants(p,2*k)
    return all(cumulants[2*j]for j in range(1,k+1))


def output_width_lower_bound(modulus):
    # Composite moduli retain the elementary cardinality bound here;no
    # character formula is silently extended beyond its prime hypothesis.
    count=len({x*x%modulus for x in range(modulus)})
    if is_prime(modulus)and modulus%4==3:count=max(count,(3*modulus-1)//4)
    result=(count-1).bit_length()
    if tight_minus_three_obstruction(modulus):result=max(result,(modulus+3).bit_length()-1)
    return result
