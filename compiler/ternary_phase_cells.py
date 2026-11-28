"""Exact permutations of the three labels in a sign-aware ternary cell."""

from itertools import combinations, permutations, product


PHASES=tuple(permutations(range(3)))
IDENTITY=(0,1,2)
PAIR_MONOMIALS=((1,1),(2,2),(2,1),(1,2))


def inverse_phase(perm,power,modulus):
    if tuple(perm) not in PHASES or power not in (1,2):
        raise ValueError('valid phase permutation and exponent required')
    values=(-1,1,0)
    minus,plus,zero=[values[i]**power for i in perm]
    inv=pow(2,-1,modulus)
    return (zero,(plus-minus)*inv%modulus,(plus+minus-2*zero)*inv%modulus)


def transform_pair(coefficients,phase1,phase2,swap,modulus):
    """Interpolate the positive sign; the negative sign is its complement."""
    table1={p:inverse_phase(phase1,p,modulus) for p in (1,2)}
    table2={p:inverse_phase(phase2,p,modulus) for p in (1,2)}
    q={(i,j):0 for i,j in product(range(3),repeat=2)}
    for c,(p,r) in zip(coefficients,PAIR_MONOMIALS,strict=True):
        if swap:
            p,r=r,p
        for i,j in q:
            q[i,j]=(q[i,j]+c*table1[p][i]*table2[r][j])%modulus
    return q


def actual_states(X,Y,modulus):
    delta=[(v[2]-v[3])%modulus for v in (X,Y)]
    g=any(delta)
    carry=any((3*q[0]+q[1]+d)%modulus for q,d in zip((X,Y),delta))
    return 2+int(g)+int(carry),g,carry


def phase_menu(left,right,modulus):
    for swap,p,q in product((False,True),PHASES,PHASES):
        X=transform_pair(left,p,q,swap,modulus)
        Y=transform_pair(right,p,q,swap,modulus)
        price,g,c=actual_states(tuple(X[ij] for ij in PAIR_MONOMIALS),tuple(Y[ij] for ij in PAIR_MONOMIALS),modulus)
        change=int(p!=IDENTITY)+int(q!=IDENTITY)+int(swap)
        yield dict(swap=swap,phases=(p,q),states=price,orientation_bit=g,carry_bit=c,L=X,R=Y,change=change)


def best_phase(left,right,modulus):
    # Prefer the existing raw phase at equal width, to avoid unnecessary
    # affine substitutions and coefficient padding.
    return min(phase_menu(left,right,modulus),key=lambda row:(row['states'],row['change'],row['phases'],row['swap']))


def width_census(exponent,X,Y):
    from compiler.ternary_midpoint_extension import pair_keys
    m=3**exponent
    rows=[]
    for i,j in combinations(range(1,exponent),2):
        keys=pair_keys(exponent,i,j)
        l,r=(tuple(c.get(k,0) for k in keys) for c in (X,Y))
        if not any(l+r):
            continue
        base=actual_states(l,r,m)[0]
        phase=best_phase(l,r,m)
        rows.append(dict(sites=(i,j),before=base,**{k:v for k,v in phase.items() if k not in ('L','R')}))
    return dict(exponent=exponent,sites=rows,before_variables=2*exponent-1+sum(r['before'] for r in rows),
                after_variables=2*exponent-1+sum(r['states'] for r in rows))


def correction_phase_floor():
    """Relax the shared correction choice to compute an exact lower bound.

    Each site can use its own high-valuation correction when this bound is
    evaluated. A global correction cannot attain a smaller total.
    """
    from compiler.ternary_midpoint_extension import pair_keys,shape,solve_ternary_rows
    from compiler.ternary_shifted_series import _recycled_midpoint,add,key,multiply
    n=11;m=3**n
    A,D=map(dict,_recycled_midpoint(n)); before,live=shape(n,A,D)
    d2=multiply(D,D,m); inverse=power={key(n):1}
    for p in range(1,(n+1)//2):
        power=multiply(power,d2,m);inverse=add(inverse,power,m,(-1)**p)
    tangent=multiply(D,multiply(A,inverse,m),m)
    palette=[]
    for i,j in combinations(range(1,n),2):
        h=max(6,j+1)
        if h+1<n:
            _,_,S,R=pair_keys(n,i,j)
            palette.extend(({S:3**h},{R:3**h}))
    for i in range(1,n-2):
        palette.append({key(n,(i,1)):3**max(6,i+1)})
    cols=[multiply(tangent,e,m) for e in palette]
    supported=lambda k:k[0]==1 and sorted(v for v in k[1:] if v) in ([],[2],[1,1],[2,2])
    bad=sorted(k for k in set().union(A,*(c.keys() for c in cols)) if not supported(k))
    eq=[[c.get(k,0) for c in cols] for k in bad];rhs=[-A.get(k,0) for k in bad]
    for ij in combinations(range(1,n),2):
        if ij in live:
            continue
        P,W,S,R=pair_keys(n,*ij)
        for k,g in ((P,cols),(W,cols),(S,palette),(R,palette)):
            eq.append([c.get(k,0) for c in g]);rhs.append(0)
    phase_conditions={}
    for swap,p,q in product((False,True),PHASES,PHASES):
        C=[transform_pair(tuple(int(i==j) for i in range(4)),p,q,swap,m) for j in range(4)]
        g=tuple((c[2,1]-c[1,2])%m for c in C)
        carry=tuple((3*c[1,1]+c[2,2]+g0)%m for c,g0 in zip(C,g))
        phase_conditions.setdefault((g,carry),dict(swap=swap,phases=(p,q)))
    X,Y=add(A,D,m),add(A,D,m,-1)
    Xc=[add(a,d,m) for a,d in zip(cols,palette)]
    Yc=[add(a,d,m,-1) for a,d in zip(cols,palette)]
    rows=[]
    for ij,(initial,_,_) in live.items():
        keys=pair_keys(n,*ij)
        tested={}; found=[]
        for (g,carry),phase in phase_conditions.items():
            both=[];target=[]
            for r in (g,carry):
                for P,dc in ((X,Xc),(Y,Yc)):
                    both.append([sum(u*c.get(k,0) for u,k in zip(r,keys))%m for c in dc])
                    target.append(-sum(u*P.get(k,0) for u,k in zip(r,keys))%m)
            sig=tuple(tuple(row+[t]) for row,t in zip(both,target))
            if sig not in tested:
                tested[sig]=solve_ternary_rows(eq+both,rhs+target,n) is not None
            if tested[sig]:
                found.append(phase)
        rows.append(dict(site=ij,before=initial,independent_floor=2 if found else 3,
                         conditions_checked=len(tested),two_state_phases=found))
    return dict(exponent=11,scope='all phases with high-valuation oriented pair and raw corrections, same charged sites',
                before_variables=before,independent_width_lower_bound=2*n-1+sum(r['independent_floor'] for r in rows),
                support_rows=len(eq),direction_count=len(palette),suppressed_phase_duplicates=72-len(phase_conditions),
                sites=rows)
