"""Exact high-valuation corrections for the ternary midpoint chart."""

from itertools import combinations
import math

from compiler.ternary_shifted_series import _midpoint_series, _recycled_midpoint, add, key, multiply


def solve_ternary_rows(matrix, rhs, exponent):
    """Exact valuation-pivoted row elimination modulo 3**exponent."""
    m=3**exponent
    k=len(matrix[0])
    A=[[v%m for v in row]+[b%m] for row,b in zip(matrix,rhs,strict=True)]
    if any(len(row)!=k+1 for row in A):
        raise ValueError('ragged coefficient matrix')
    column=list(range(k));rank=0
    powers=[3**j for j in range(exponent)]
    while rank<min(len(A),k):
        best=None
        for i in range(rank,len(A)):
            for j in range(rank,k):
                v=A[i][j]
                if not v:
                    continue
                d=math.gcd(v,m)
                if best is None or d<best[0]:
                    best=d,i,j
                if d==1:
                    break
            if best is not None and best[0]==1:
                break
        if best is None:
            break
        d,i,j=best
        assert d in powers
        A[rank],A[i]=A[i],A[rank]
        if j!=rank:
            for row in A:
                row[rank],row[j]=row[j],row[rank]
            column[rank],column[j]=column[j],column[rank]
        unit=pow(A[rank][rank]//d,-1,m)
        A[rank]=[x*unit%m for x in A[rank]]
        if A[rank][-1]%d:
            return None
        for i in range(rank+1,len(A)):
            f=A[i][rank]//d
            if f:
                A[i]=[(a-f*b)%m for a,b in zip(A[i],A[rank])]
        rank+=1
    if any(row[-1] for row in A[rank:]):
        return None
    y=[0]*k
    for i in reversed(range(rank)):
        d=A[i][i]
        rem=(A[i][-1]-sum(a*b for a,b in zip(A[i][i+1:k],y[i+1:])))%m
        assert rem%d==0
        y[i]=rem//d
    x=[0]*k
    for j,v in zip(column,y):
        x[j]=v
    if any((sum(a*b for a,b in zip(row,x))-r)%m for row,r in zip(matrix,rhs)):
        raise AssertionError('ternary row solution did not replay')
    return x


def pair_keys(n,i,j):
    return (key(n,(0,1),(i,1),(j,1)),key(n,(0,1),(i,2),(j,2)),key(n,(i,2),(j,1)),key(n,(i,1),(j,2)))


def shape(n,A,D):
    pairs={}
    for i,j in combinations(range(1,n),2):
        P,W,S,R=pair_keys(n,i,j)
        p,w,s,r=A.get(P,0),A.get(W,0),D.get(S,0),D.get(R,0)
        if not any((p,w,s,r)):
            continue
        m=3**n
        diff=(s-r)%m
        carry=(3*p+w)%m
        pairs[i,j]=(2+bool(diff)+bool((carry+diff)%m or (carry-diff)%m),carry,diff)
    return 2*n-1+sum(c for c,_,_ in pairs.values()),pairs


def fit_extension(n, mode, *, compact=False, expose=False):
    if n not in (11,12) or mode not in ('symmetric','oriented','oriented_raw','one_quartet','triple'):
        raise ValueError('bounded ternary midpoint diagnostic required')
    m=3**n
    if n==11:
        A,D=map(dict,_recycled_midpoint(n))
    else:
        D={(*k,0):v for k,v in _recycled_midpoint(n-1)[1]}
        D[key(n,(n-1,1))]=3**(n-1)
        A=_midpoint_series({key(n,(0,1)):1},D,n,m)
    square=multiply(D,D,m)
    one={key(n):1};inv=dict(one);power=dict(one)
    for i in range(1,(n+1)//2):
        power=multiply(power,square,m);inv=add(inv,power,m,(-1)**i)
    tangent=multiply(D,multiply(A,inv,m),m)

    quartet=key(n,(0,1),(1,1),(2,1),(3,1),(4,1)) if mode=='one_quartet' else None

    def supported(k):
        return (k==quartet or
                k[0]==1 and sorted(v for v in k[1:] if v) in ([],[2],[1,1],[2,2]))

    palette=[]
    for i,j in combinations(range(1,n),2):
        shift=max((n+1)//2,j+1)
        if shift+1>=n:
            continue
        _,_,S,R=pair_keys(n,i,j)
        if mode=='symmetric':
            palette.append({S:3**shift,R:3**shift})
        else:
            palette.extend(({S:3**shift},{R:3**shift}))
    if mode in ('oriented_raw','one_quartet','triple'):
        palette.extend({key(n,(i,1)):3**max((n+1)//2,i+1)} for i in range(1,n-2))
    if mode=='triple':
        for i,j,k in combinations(range(1,n-2),3):
            shift=max((n+1)//2,k+1)
            if shift+1<n:
                palette.append({key(n,(i,1),(j,1),(k,1)):3**shift})
    columns=[multiply(tangent,e,m) for e in palette]
    rows=sorted(k for k in set(A).union(*(c.keys() for c in columns)) if not supported(k))
    mtx=[[c.get(k,0) for c in columns] for k in rows]
    rhs=[-A.get(k,0) for k in rows]
    _initial, sites=shape(n,A,D)
    attached=[]
    if compact:
        if n!=11:
            raise ValueError('freeze sites only on a complete parent chart')
        for i,j in combinations(range(1,n),2):
            if (i,j) in sites:
                continue
            P,W,S,R=pair_keys(n,i,j)
            for k,table in ((P,columns),(W,columns),(S,palette),(R,palette)):
                mtx.append([c.get(k,0) for c in table]);rhs.append(0)
        # Keep the free orientation when it already holds, and try removing
        # the carry at each site in the same exact correction coset.
        for (i,j),(_,carry,diff) in sorted(sites.items(),key=lambda s:(-math.gcd(s[1][1],m),s[0])):
            P,W,S,R=pair_keys(n,i,j)
            equations=[[c.get(S,0)-c.get(R,0) for c in palette]]
            targets=[-diff]
            if solve_ternary_rows(mtx+equations,rhs+targets,n) is not None:
                mtx+=equations;rhs+=targets
            equations=[[3*c.get(P,0)+c.get(W,0) for c in columns],
                       [c.get(S,0)-c.get(R,0) for c in palette]]
            targets=[-carry,-diff]
            if solve_ternary_rows(mtx+equations,rhs+targets,n) is not None:
                mtx+=equations;rhs+=targets
                attached.append((i,j))
    exceptions=[]
    if expose:
        if compact:
            raise ValueError('exposure changes the cell alphabet; do not freeze parent sites')
        # Keep the highest-support exponent rows hard first. Permit an
        # unsupported row only when adding it to this exact module fails.
        keep_M,keep_b=[],[]
        for i in sorted(range(len(rows)),key=lambda i:(-sum(bool(v) for v in rows[i][1:]),rows[i])):
            if solve_ternary_rows(keep_M+[mtx[i]],keep_b+[rhs[i]],n) is None:
                exceptions.append(rows[i])
            else:
                keep_M.append(mtx[i]);keep_b.append(rhs[i])
        mtx,rhs=keep_M,keep_b
    coefs=solve_ternary_rows(mtx,rhs,n) if mtx else [0]*len(columns)
    data=dict(exponent=n,mode=mode,rows=len(rows),columns=len(columns),compact=compact,
              raw_parent_width=_initial,carry_free_enforced=attached,status='exact_module_exclusion')
    if coefs is None:
        data['first_unrepresented_keys']=[list(k) for k in rows if A.get(k) and not any(c.get(k,0) for c in columns)][:8]
        data['first_unrepresented_values']=[A[tuple(k)] for k in data['first_unrepresented_keys']]
        return data,None
    out_A,out_D=dict(A),dict(D)
    for c,e,v in zip(columns,palette,coefs):
        out_A=add(out_A,c,m,v);out_D=add(out_D,e,m,v)
    if any(not supported(k) and k not in exceptions for k in out_A) or multiply(out_A,out_A,m)!=add(one,multiply(out_D,out_D,m),m):
        raise AssertionError('midpoint lift failed the exact function-ring check')
    width,pairs=shape(n,out_A,out_D)
    old_D=dict(_recycled_midpoint(n-1)[1]) if n>11 else None
    prefix_D={k[:-1]:v%(m//3) for k,v in out_D.items() if not k[-1] and v%(m//3)}
    for k,v in out_D.items():
        indices=[i for i,a in enumerate(k) if a]
        if not indices or k[0] or (len(indices)>1 and v%3**(1+max(indices))):
            raise AssertionError('difference correction was not triangular')
    for i in range(1,n):
        if out_D.get(key(n,(i,1)),0)%3**(i+1)!=3**i:
            raise AssertionError('triangular difference lost a leading digit')
    data.update(status='verified_midpoint',width=width,pair_sites=len(pairs),
                fully_materializable_with_existing_pair_cells=not exceptions and not any(
                    sum(bool(i) for i in k[1:])>=3 for k in out_D),
                quartet_coefficient=out_A.get(quartet,0),
                exposed_midpoint_terms=[(list(k),out_A[k]) for k in exceptions if k in out_A],
                triple_terms=[(list(k),v) for k,v in sorted(out_D.items()) if sum(bool(i) for i in k[1:])>=3],
                paid_carry=sum((c==3 and not v) or c==4 for c,_,v in pairs.values()),
                asymmetric_sites=sum(bool(v) for _,_,v in pairs.values()),
                reduction_of_parent_matches=(n==11 or prefix_D==old_D))
    return data,(out_A,out_D)
