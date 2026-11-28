"""Exact mean-copy coefficient control for isolated Boolean zero sets.

A multi-affine polynomial nonnegative on the Boolean cube is nonnegative
on its convex hull:its value is an expectation over independent Bernoulli
corners. If its zero set contains no edge,zero expectation forces every
mean coordinate to be Boolean. Therefore arithmetic-mean copies agree at
EVERY zero without explicit COPY constraints. Positive half-weight matching
penalties can fix half-integral linear coefficients without losing zeros.

This is a finite transformation of a certified source,NOT an O(r) family.
"""
from itertools import combinations
from math import gcd
import time


def parts(q):
    from math import isqrt
    n=(isqrt(1+8*(len(q)-1))-1)//2
    if len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q):raise ValueError('exact flat quadratic required')
    return n,list(q[:n]),dict(zip(combinations(range(n),2),q[n:-1])),q[-1]


def compile_mean_copies(q,multiplicities,scale=1):
    n,a,B,c=parts(q);m=tuple(multiplicities)
    if c or len(m)!=n or any(type(v)is not int or v<1 for v in m)or type(scale)is not int or scale<1:
        raise ValueError('zero-origin source and positive integer multiplicities/scale required')
    offsets=[];total=0
    for v in m:offsets.append(total);total+=v
    linear=[0]*total;couplers={};matching=[]
    for i,count in enumerate(m):
        numerator=2*scale*a[i]
        if numerator%count:raise ValueError('mean linear is not half integral')
        twice=numerator//count;barrier=twice%2
        if barrier and count%2:raise ValueError('half-integral group needs even multiplicity')
        value=(twice+barrier)//2
        for v in range(offsets[i],offsets[i]+count):linear[v]=value
        if barrier:
            for v in range(offsets[i],offsets[i]+count,2):couplers[v,v+1]=-1;matching.append((v,v+1))
    for(i,j),value in B.items():
        if not value:continue
        denominator=m[i]*m[j]
        if scale*value%denominator:raise ValueError('mean cross coefficient not integral')
        v=scale*value//denominator
        for u in range(offsets[i],offsets[i]+m[i]):
            for w in range(offsets[j],offsets[j]+m[j]):couplers[u,w]=v
    result=tuple(linear+[couplers.get(pair,0)for pair in combinations(range(total),2)]+[0])
    return result,dict(source_variables=n,variables=total,scale=scale,multiplicities=list(m),group_offsets=offsets,
        half_weight_matching_edges=[list(e)for e in matching],
        nonnegativity_requires_verified_source=True,zero_set_characterization_requires_no_source_zero_edges=True,
        identity='Q_new=S*Q_old(group arithmetic means)+sum_matching (z_i-z_j)^2/2',
        copied_zero_words_are_exactly_repeated_source_zero_words_under_these_hypotheses=True)


def solve_multiplicities(q,weights,modulus,budget,seconds=.5):
    n,a,B,c=parts(q);start=time.monotonic();deadline=start+seconds
    if c or any(v<=0 for v in a):raise ValueError('isolated zero-origin source has strictly positive one-bit gaps')
    edges={ij:v for ij,v in B.items()if v};common=gcd(*(abs(v)for v in edges.values()))
    if common!=1:raise ValueError('this complete integer-scale search currently requires coupling gcd1')
    scale_max=min((4*abs(v))//(a[i]*a[j])for(i,j),v in edges.items())
    best=None;nodes=0;complete=True
    adjacency={i:[]for i in range(n)}
    for(i,j),v in edges.items():adjacency[i].append((j,v));adjacency[j].append((i,v))
    def compatible(x,y,scale,b):return scale*b%(x*y)==0 and abs(scale*b//(x*y))<=2
    for scale in range(1,scale_max+1):
        if time.monotonic()>=deadline:complete=False;break
        domains=[]
        for i in range(n):
            domain=[]
            for count in range(1,budget-n+2):
                twice=2*scale*a[i]
                if twice%count or (twice//count+1)//2>2:continue
                if(twice//count)%2 and count%2:continue
                if any(w%gcd(count,modulus)for w in weights[i]if w):continue
                domain.append(count)
            domains.append(domain)
        def visit(domains):
            nonlocal best,nodes,complete
            nodes+=1
            if nodes%128==0 and time.monotonic()>=deadline:complete=False;return
            D=[d.copy()for d in domains];changed=True
            while changed:
                changed=False
                for i in range(n):
                    for j,b in adjacency[i]:
                        fresh=[x for x in D[i]if any(compatible(x,y,scale,b)for y in D[j])]
                        if not fresh:return
                        if len(fresh)!=len(D[i]):D[i]=fresh;changed=True
            lower=sum(min(d)for d in D)
            if lower>budget or best is not None and lower>=best['variables']:return
            free=[i for i,d in enumerate(D)if len(d)>1]
            if not free:
                multiplicities=[d[0]for d in D];new,proof=compile_mean_copies(q,multiplicities,scale)
                if max(map(abs,new))>2:raise ValueError('CSP emitted a coefficient-cap violation')
                best=dict(variables=sum(multiplicities),coefficients=list(new),proof=proof);return
            i=min(free,key=lambda j:(len(D[j]),-len(adjacency[j])))
            for value in D[i]:
                E=[d.copy()for d in D];E[i]=[value];visit(E)
                if not complete:return
        if all(domains):visit(domains)
        if not complete:break
    return dict(best=best,search_nodes=nodes,integer_scale_bound=scale_max,integer_scale_bound_exhausted=complete,
        scope='This fixed zero-origin gauge,uniform arithmetic-mean groups,and positive half-weight matching corrections only.',seconds=time.monotonic()-start)


def divide_radix(weight,count,modulus):
    g=gcd(count,modulus)
    if weight%g:raise ValueError('radix mean has no modular division')
    reduced=modulus//g;value=(weight//g)*pow(count//g,-1,reduced)%reduced
    if not value:value=reduced
    if count*value%modulus!=weight%modulus:raise ValueError('radix division identity failed')
    return value


def compile_weighted_mean_copies(q,copy_parts,scale=1):
    """Asymmetric1:2 digit splits;positive means and the same zero proof.

    Parts are1or2,with at least one1 in each group. Half-integral fields
    are corrected by matching only the odd-part copies. All cross products
    and resulting coefficients are checked exactly,not rounded.
    """
    n,a,B,c=parts(q)
    if c or len(copy_parts)!=n:raise ValueError('zero-origin aligned source required')
    totals=[sum(row)for row in copy_parts];offsets=[];size=0
    for row in copy_parts:
        if not row or 1 not in row or any(v not in(1,2)for v in row):raise ValueError('normalized1/2 copy parts required')
        offsets.append(size);size+=len(row)
    linear=[0]*size;couplers={};matching=[]
    for i,row in enumerate(copy_parts):
        if 2*scale*a[i]%totals[i]:raise ValueError('weighted field not half integral')
        twice=2*scale*a[i]//totals[i];odd=[]
        for j,v in enumerate(row):
            at=offsets[i]+j;raw=twice*v
            if raw%2:odd.append(at)
            linear[at]=(raw+raw%2)//2
        if len(odd)%2:raise ValueError('unpaired half-integral copy field')
        for j in range(0,len(odd),2):couplers[odd[j],odd[j+1]]=-1;matching.append([odd[j],odd[j+1]])
    for(i,j),value in B.items():
        if not value:continue
        denominator=totals[i]*totals[j]
        if scale*value%denominator:raise ValueError('weighted cross coefficient not integral')
        base=scale*value//denominator
        for u,v in enumerate(copy_parts[i]):
            for w,z in enumerate(copy_parts[j]):couplers[offsets[i]+u,offsets[j]+w]=base*v*z
    vector=tuple(linear+[couplers.get(ij,0)for ij in combinations(range(size),2)]+[0])
    return vector,dict(source_variables=n,variables=size,scale=scale,copy_parts=copy_parts,group_offsets=offsets,
        half_weight_matching_edges=matching,zero_set_characterization_requires_no_source_zero_edges=True,
        nonnegativity_requires_verified_source=True,identity='S*Q(weighted means)+sum_matching(z_i-z_j)^2/2')
