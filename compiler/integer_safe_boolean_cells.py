"""Extend a Boolean-nonnegative quadratic to the entire integer lattice.

Write q(z)=c+sum(h_i*z_i)+sum(J_ij*z_i*z_j). Let
 r_i=sum_j|J_ij|,
 g_i=max(|h_i+sum_{J_ij<0}J_ij|,|h_i+sum_{J_ij>0}J_ij|),
 lambda_i=1+max(r_i,g_i+ceil(r_i/2)).
Then q(z)+sum(lambda_i*z_i*(z_i-1)/2)>=0 for EVERY integer z.
Its zero set is exactly the Boolean zero set of q.

Proof:round each integer z_i to b_i=0 if z_i<=0,1 otherwise. With
d_i=z_i-b_i, D_i=z_i*(z_i-1)/2=(d_i**2+|d_i|)/2. Expanding gives
 q(z)>=q(b)-sum(g_i*|d_i|+r_i*d_i**2/2).
For k=|d_i|>=1,lambda0=max(r_i,g_i+ceil(r_i/2)) obeys
 lambda0*(k+1)>=r_i*k+2*g_i.
Thus the domain penalties dominate that loss plus sum(D_i). Since q(b)>=0,
the extension is nonnegative and strictly positive outside the Boolean
cube. Substituting INTEGER affine forms therefore preserves positivity
without a parent multiplier or any additional variable. Coefficients and
support after substitution must still be measured;they need not stay small.
"""
from itertools import combinations
from compiler.affine_root_qubo import adjacent_root_penalty


def extension_weights(q,arity):
    if not 1<=arity<=13 or len(q)!=arity*(arity+1)//2+1 or any(type(v)is not int for v in q):raise ValueError('complete bounded1..13arity integer quadratic required')
    for word in range(1<<arity):
        energy=q[-1]+sum(a*(word>>i&1)for i,a in enumerate(q[:arity]))
        energy+=sum(a*(word>>i&1)*(word>>j&1)for(i,j),a in zip(combinations(range(arity),2),q[arity:-1]))
        if energy<0:raise ValueError('cell must be nonnegative on its entire Boolean cube')
    rows=[[]for _ in range(arity)]
    for(i,j),a in zip(combinations(range(arity),2),q[arity:-1]):rows[i].append(a);rows[j].append(a)
    result=[]
    for i,row in enumerate(rows):
        r=sum(map(abs,row));g=max(abs(q[i]+sum(a for a in row if a<0)),abs(q[i]+sum(a for a in row if a>0)))
        result.append(1+max(r,g+(r+1)//2))
    return tuple(result)


def extend_on_affine_forms(q,forms):
    forms=tuple((c,tuple(row))for c,row in forms);arity=len(forms)
    if not forms or len({len(row)for _,row in forms})!=1 or any(type(v)is not int for c,row in forms for v in(c,*row)):
        raise ValueError('aligned integer affine forms required')
    n=len(forms[0][1]);pairs=tuple(combinations(range(n),2));positions={ij:n+k for k,ij in enumerate(pairs)};result=[0]*(n*(n+1)//2+1)
    def add_product(scale,left,right):
        c,A=left;d,B=right;result[-1]+=scale*c*d
        for i in range(n):result[i]+=scale*(c*B[i]+d*A[i]+A[i]*B[i])
        for i,j in pairs:result[positions[i,j]]+=scale*(A[i]*B[j]+A[j]*B[i])
    result[-1]=q[-1]
    for a,(c,row)in zip(q[:arity],forms):
        result[-1]+=a*c
        for i,b in enumerate(row):result[i]+=a*b
    for(i,j),a in zip(combinations(range(arity),2),q[arity:-1]):add_product(a,forms[i],forms[j])
    weights=extension_weights(q,arity)
    for weight,(c,row)in zip(weights,forms):result=[a+weight*b for a,b in zip(result,adjacent_root_penalty(c,row))]
    return tuple(result),weights


def verify_integer_safe_substitution(q,forms,compiled,weights):
    """Independent scalar checks determine EVERY Boolean quadratic coefficient."""
    forms=tuple((c,tuple(row))for c,row in forms);n=len(forms[0][1]);arity=len(forms)
    if tuple(weights)!=extension_weights(q,arity)or len(compiled)!=n*(n+1)//2+1 or any(type(a)is not int for a in compiled):
        raise ValueError('exact aligned coefficient and domain-weight vectors required')
    def value(axes):
        z=[c+sum(row[i]for i in axes)for c,row in forms]
        result=q[-1]+sum(a*b for a,b in zip(q[:arity],z))
        result+=sum(a*z[i]*z[j]for(i,j),a in zip(combinations(range(arity),2),q[arity:-1]))
        return result+sum(w*a*(a-1)//2 for w,a in zip(weights,z))
    c=value(())
    if c!=compiled[-1]:raise ValueError('integer-safe constant identity failed')
    linear=[value((i,))-c for i in range(n)]
    if tuple(linear)!=tuple(compiled[:n]):raise ValueError('integer-safe linear identities failed')
    pairs=[value((i,j))-c-linear[i]-linear[j]for i,j in combinations(range(n),2)]
    if tuple(pairs)!=tuple(compiled[n:-1]):raise ValueError('integer-safe quadratic identities failed')
    return dict(all_Boolean_quadratic_coefficients_replayed_independently=True,
        scalar_points=1+n+n*(n-1)//2,new_variables=0,integer_lattice_positivity_bound_verified=True)
