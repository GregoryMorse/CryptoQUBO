"""Glue nonnegative Boolean quadratic faces with a shared quadratic part.

If q0(z)>=0 and q1(z)=q0(z)+a+b.z>=0 on the full Boolean cube,then
q(z,w)=q0(z)+w*(a+b.z) is quadratic and Boolean-nonnegative. The extra
coordinate is virtual;if all coordinates are existing integer-affine
native forms,the standard verified integer-domain extension adds no bits.
This lemma does not assert a uniform arithmetic recurrence or optimality.
"""
from itertools import combinations
from math import isqrt


def glue_quadratic_faces(base,affine):
    base=tuple(base);affine=tuple(affine);n=(isqrt(8*(len(base)-1)+1)-1)//2
    if(not 1<=n<=6 or len(base)!=n*(n+1)//2+1 or len(affine)!=n+1
            or any(type(v)is not int for v in(*base,*affine))):raise ValueError('integer1..6-coordinate quadratic and affine face difference required')
    for word in range(1<<n):
        b=[word>>i&1 for i in range(n)];value=base[-1]+sum(a*v for a,v in zip(base,b))
        value+=sum(a*b[i]*b[j]for(i,j),a in zip(combinations(range(n),2),base[n:-1]))
        other=value+affine[0]+sum(a*v for a,v in zip(affine[1:],b))
        if value<0 or other<0:raise ValueError('both full Boolean faces must be nonnegative')
    pair=dict(zip(combinations(range(n),2),base[n:-1]))
    return tuple([*base[:n],affine[0],*(pair[i,j]if j<n else affine[i+1]for i,j in combinations(range(n+1),2)),base[-1]])


def quadratic_extension_template(base,extra_count):
    """Return known coefficients and free positions;NOT a positivity claim."""
    base=tuple(base);n=(isqrt(8*(len(base)-1)+1)-1)//2
    if(not 1<=n<=6 or len(base)!=n*(n+1)//2+1 or any(type(v)is not int for v in base)
            or type(extra_count)is not int or not 1<=extra_count<=3):raise ValueError('bounded integer base and one..three virtual extras required')
    N=n+extra_count;result=[0]*(N*(N+1)//2+1);result[:n]=base[:n];result[-1]=base[-1]
    old=dict(zip(combinations(range(n),2),base[n:-1]));unknown=list(range(n,N))
    for index,(i,j)in enumerate(combinations(range(N),2),N):
        if j<n:result[index]=old[i,j]
        else:unknown.append(index)
    return tuple(result),tuple(unknown)


def extend_quadratic_faces(base,extra_count,additional):
    """Verify ALL Boolean faces after adding mixed terms involving extras."""
    result,positions=quadratic_extension_template(base,extra_count);additional=tuple(additional)
    if len(additional)!=len(positions)or any(type(v)is not int for v in additional):raise ValueError('exact mixed-term coefficients required')
    result=list(result)
    for i,v in zip(positions,additional):result[i]=v
    N=(isqrt(8*(len(result)-1)+1)-1)//2
    for word in range(1<<N):
        bits=[word>>i&1 for i in range(N)];E=result[-1]+sum(a*b for a,b in zip(result,bits))
        E+=sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(N),2),result[N:-1]))
        if E<0:raise ValueError('extension has a negative Boolean face')
    return tuple(result)
