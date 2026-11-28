"""Construct a compact ternary inverse from a shifted, truncated series."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import math
import time

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.ternary_unit_chart import (
    _product_core7, _scalar_quadratic, signed_trit_product_states,
)

METHOD = "integer_shifted_ternary_inverse_series"

# Swap inputs (bit 0) and simultaneously negate both trits (bit 1) for
# these pair sites, in lexicographic pair order. The recipes keep the
# arithmetic normal form and the number of physical states unchanged.
ORIENTED_PAIR_LAYOUTS = {
    5:(3,0),
    6:(0,2,0,0),
    7:(0,3,2,3,0,3),
    8:(0,3,0,3,2,0,0,3,0),
    9:(0,0,0,0,0,2,0,0,0,0,0,0),
    10:(0,2,0,0,2,1,2,1,3,0,1,2,3,3,2,3),
    11:(2,0,1,1,1,0,2,2,2,1,1,1,0,2,2,1,1,1,3,3),
}


def _pair_view(first,second,mode):
    if mode & 1:
        first,second = second,first
    if mode & 2:
        first,second = first[::-1],second[::-1]
    return (*first,*second)


def key(n,*powers):
    a = [0]*n
    for i,k in powers:
        a[i] = k
    return tuple(a)


def add(a,b,m,scale=1):
    out = dict(a)
    for key,v in b.items():
        value = (out.get(key,0)+scale*v)%m
        if value:
            out[key] = value
        else:
            out.pop(key,None)
    return out


def multiply(a,b,m):
    # s^2=1, and x^3=x for every balanced trit.
    out = defaultdict(int)
    for left,x in a.items():
        for right,y in b.items():
            k = ((left[0]+right[0])%2,*(0 if u+v==0 else 1 if (u+v)%2 else 2
                                        for u,v in zip(left[1:],right[1:])))
            out[k] += x*y
    return {k:v%m for k,v in out.items() if v%m}


def _shifted_reciprocal(exponent):
    """Original triangular coordinate chart (certificate version 1)."""
    if type(exponent) is not int or not 5<=exponent<=9:
        raise ValueError("only the bounded shifted-series recipes are registered")
    n,m = exponent,3**exponent
    s = {key(n,(0,1)):1}
    d = {key(n,(i,1)):3**i for i in range(1,n)}
    shift = (
        (4, 1, ((0,1),(1,1),(2,1))),
        (5,-1, ((0,1),(1,1),(3,1))),
        (6, 1, ((0,1),(2,1),(3,1))),
        (6,-1, ((0,1),(1,1),(4,1))),
        (5, 1, ((0,1),(2,2))),
        (5,-1, ((1,2),(2,1))),
    )
    if exponent==9:
        # One extra digit: a top-precision affine correction in the
        # existing monomial dictionary. These shifts solve the exact
        # linear equation Y_new = Y_old - E * Y_old**2 at this width.
        shift += (
            (7,1,((0,1),(2,1),(3,1))),
            (7,1,((0,1),(2,2))),
            (6,1,((1,2),(2,1))),
            (7,1,((0,1),(2,1),(4,1))),
            (6,2,((1,2),(3,1))),
        )
    for precision,scale,powers in shift:
        if precision>=exponent:
            continue
        if max(i for i,_ in powers)>=precision:
            raise AssertionError("shift lost its triangular residue coverage")
        d = add(d,{key(n,*powers):scale*3**precision},m)
    x,y = add(s,d,m),dict(s)
    power = {key(n):1}
    for i in range(1,n):
        power = multiply(power,d,m)
        y = add(y,power if i%2 else multiply(power,s,m),m,-1 if i%2 else 1)
    if multiply(x,y,m)!={key(n):1}:
        raise ValueError("shifted views are not inverse in the exact trit ring")
    return x,y


def _midpoint_series(sign,d,n,m):
    one = {key(n):1}
    a,term = dict(one),dict(one)
    d2 = multiply(d,d,m)
    # sqrt(1+D**2) through the last potentially nonzero power at these widths.
    for j,(num,den) in enumerate(((1,2),(-1,8),(1,16),(-5,128),(7,256)),1):
        if 2*j>=n:
            break
        term = multiply(term,d2,m)
        a = add(a,term,m,num*pow(den,-1,m))
    return multiply(sign,a,m)


def _midpoint_shift(n,m,base,d):
    """Cancel unsupported midpoint terms by an exact 3-adic linear lift."""
    from sat_qubo.modular_qubo import solve_composite_modular_linear_system

    # On A's side only sign, signed squares and signed pairs are allowed.
    def unsupported(k):
        return k[0]!=1 or sorted(v for v in k[1:] if v) not in ([],[2],[1,1])

    if not any(map(unsupported,base)):
        return d
    one = {key(n):1}
    d2 = multiply(d,d,m)
    inverse,term = dict(one),dict(one)
    for j in range(1,(n+1)//2):
        term = multiply(term,d2,m)
        inverse = add(inverse,term,m,(-1)**j)
    # A*inverse = 1/A. E^2 vanishes at every registered precision,
    # so sqrt(1+(D+E)^2) changes by D*E/A, including its chosen sign.
    tangent = multiply(d,multiply(base,inverse,m),m)
    generators = tuple((place,key(n,*powers)) for place,powers in (
        (5,((1,2),(2,1))), (6,((1,2),(3,1))),
        (7,((1,2),(4,1))), (8,((2,2),(3,1))),
    ) if place+1<n)
    columns = [multiply(tangent,{k:3**place},m) for place,k in generators]
    rows = sorted(k for k in set(base).union(*(c.keys() for c in columns)) if unsupported(k))
    matrix = [[column.get(k,0) for column in columns] for k in rows]
    sol = solve_composite_modular_linear_system(matrix,[-base.get(k,0) for k in rows],m)
    if sol is None:
        raise ValueError("midpoint technology module does not close at this precision")
    for column,(place,k),coef in zip(columns,generators,sol.particular):
        if any(v for v in k[place:]):
            raise AssertionError("midpoint shift lost its triangular coordinates")
        # The component kernel on the obstructing coordinates fixes the
        # canonical lift, rather than retaining irrelevant high coefficients.
        period = m // math.gcd(m,*(column.get(row,0) for row in rows))
        d = add(d,{k:(coef%period)*3**place},m)
    return d


@lru_cache(maxsize=8)
def _compiled_midpoint(exponent):
    """Single midpoint recurrence over the finite registered cell palette."""
    if type(exponent) is not int or not 5<=exponent<=10:
        raise ValueError("only the finite midpoint recipes are registered")
    n,m = exponent,3**exponent
    one = {key(n):1}
    sign = {key(n,(0,1)):1}
    d = {key(n,(i,1)):3**i for i in range(1,n)}
    d = _midpoint_shift(n,m,_midpoint_series(sign,d,n,m),d)
    a = _midpoint_series(sign,d,n,m)
    d2 = multiply(d,d,m)
    if multiply(a,a,m)!=add(one,d2,m):
        raise ValueError("midpoint series did not square to 1+D**2")
    return tuple(a.items()),tuple(d.items())


def midpoint_form(exponent):
    """Return A,D with X=A+D, Y=A-D and D triangular in the input trits."""
    if type(exponent) is not int:
        raise ValueError("integer ternary exponent required")
    a,d = _compiled_midpoint(exponent)
    return dict(a),dict(d)


def _recycled_pair(n,i,j):
    """Sum of both orientations t_i**2*t_j + t_i*t_j**2."""
    return {key(n,(i,2),(j,1)):1,key(n,(i,1),(j,2)):1}


@lru_cache(maxsize=8)
def _recycled_midpoint(exponent):
    """Exact lifts using only pair readouts already present in the product cell."""
    from sat_qubo.modular_qubo import solve_composite_modular_linear_system

    if not 5<=exponent<=11:
        raise ValueError("only the finite recycled midpoint widths are registered")
    n,m = exponent,3**exponent
    one = {key(n):1}
    sign = {key(n,(0,1)):1}
    d = {key(n,(i,1)):3**i for i in range(1,n)}
    if n==11:
        # Continue from precision ten; new shifts begin at valuation six,
        # so their squares do not affect precision eleven.
        (_,old_d) = _recycled_midpoint(n-1)
        for k,v in old_d:
            d[(*k,0)]=v
    a = _midpoint_series(sign,d,n,m)

    def supported(k):
        return k[0]==1 and sorted(v for v in k[1:] if v) in ([],[2],[1,1],[2,2])

    if any(not supported(k) for k in a):
        d2 = multiply(d,d,m)
        inv,term = dict(one),dict(one)
        for i in range(1,(n+1)//2):
            term = multiply(term,d2,m)
            inv = add(inv,term,m,(-1)**i)
        tangent = multiply(d,multiply(a,inv,m),m)
        palette = []
        for i in range(1,n-1):
            for j in range(i+1,n-i):
                place = max((n+1)//2,5,j+1)
                if place+1<n:
                    palette.append({k:3**place for k in _recycled_pair(n,i,j)})
        columns = [multiply(tangent,e,m) for e in palette]
        rows = sorted(k for k in set(a).union(*(c.keys() for c in columns)) if not supported(k))
        matrix = [[column.get(k,0) for column in columns] for k in rows]
        sol = solve_composite_modular_linear_system(matrix,[-a.get(k,0) for k in rows],m)
        if sol is None:
            raise ValueError("recycled product-cell module does not close at this precision")
        for column,e,coef in zip(columns,palette,sol.particular):
            period = m // math.gcd(m,*(column.get(k,0) for k in rows))
            d = add(d,e,m,coef%period)
        a = _midpoint_series(sign,d,n,m)
    if not all(map(supported,a)):
        raise ValueError("recycled midpoint still needs an unsupported term")

    # The first trit is the only digit that can interact with this shift
    # at the final precision. Its derivative adds the SAME top-precision
    # coefficient to signed P and signed P**2, cancelling the MAJ3 tap.
    i,j = 1,n-3
    p = key(n,(0,1),(i,1),(j,1))
    w = key(n,(0,1),(i,2),(j,2))
    high = 3**(n-1)
    carry = (3*a.get(p,0)+a.get(w,0))%m
    if carry % high:
        raise ValueError("terminal product is outside the top-carry cancellation regime")
    if carry:
        d = add(d,_recycled_pair(n,i,j),m,-3**(n-2)*(carry//high))
        a = _midpoint_series(sign,d,n,m)
    if (3*a.get(p,0)+a.get(w,0))%m or not all(map(supported,a)):
        raise ValueError("terminal carry cancellation missed its exact target")
    if any(k[0] or (sum(k[1:])>1 and v%3**(1+max(i for i,power in enumerate(k) if power)))
           for k,v in d.items()):
        raise ValueError("nontriangular recycled midpoint correction")
    if multiply(a,a,m)!=add(one,multiply(d,d,m),m):
        raise ValueError("recycled midpoint did not square to 1+D**2")
    return tuple(a.items()),tuple(d.items())


def normal_form(exponent,version=1):
    """Both views in the balanced-trit function ring, modulo 3**exponent."""
    if type(version) is not int or version not in (1,2,3,4,5,6,7,8):
        raise ValueError("unregistered ternary series version")
    if version==1:
        return _shifted_reciprocal(exponent)
    if version>=5:
        a,d=map(dict,_exposed_midpoint(exponent))
    elif version>=3:
        if type(exponent) is not int:
            raise ValueError("integer ternary exponent required")
        if version==4 and exponent not in ORIENTED_PAIR_LAYOUTS:
            raise ValueError("no oriented pair layout registered at this precision")
        a,d = map(dict,_recycled_midpoint(exponent))
    else:
        a,d = midpoint_form(exponent)
    m = 3**exponent
    return add(a,d,m),add(a,d,m,-1)


@lru_cache(maxsize=1)
def _exposed_midpoint(exponent):
    from compiler.ternary_midpoint_extension import fit_extension
    if exponent!=12:
        raise ValueError('exposed series diagnostic is only registered at precision twelve')
    report,terms=fit_extension(exponent,'oriented_raw',expose=True)
    if not terms or len(report['exposed_midpoint_terms'])!=2:
        raise ValueError('exact two-readout midpoint identity did not replay')
    return tuple(terms[0].items()),tuple(terms[1].items())


@lru_cache(maxsize=1)
def _signed_square_carry_alias():
    """In mode 3, on (trit, signed square), the carry is the sign bit."""
    for a,t,v in product((0,1),(-1,0,1),(0,1)):
        def raw(x):
            return (0,1) if x==1 else (1,0) if x==-1 else (1-a,1-a)
        b,c,d,e=_pair_view(raw(t),raw(v*(2*a-1)),3)
        _,_,carry=signed_trit_product_states((a,b,c,1-d,e))
        if carry!=a:
            raise ValueError('restricted product carry cannot reuse the sign bit')
    return True


@lru_cache(maxsize=1)
def _cells():
    from sat_qubo.shared_inverse_leaf import restrict_coefficients

    nae = tuple(_zero_auxiliary_vector(1,[-1]*3,{(0,1):1,(0,2):1,(1,2):1}))
    majority = tuple(_zero_auxiliary_vector(0,[0,0,0,3],{
        (0,1):1,(0,2):1,(1,2):1,(0,3):-2,(1,3):-2,(2,3):-2}))
    p = restrict_coefficients(nae,((0,0,1),(1,0,1),(2,0,1)),7)
    q = restrict_coefficients(nae,((0,0,1),(3,1,-1),(4,0,1)),7)
    core = tuple(a-b-c for a,b,c in zip(_product_core7(),p,q))
    for w in range(128):
        a,b,c,d,e,h,i = tuple(w>>j&1 for j in range(7))
        valid = len({a,b,c})!=1 and len({a,1-d,e})!=1
        value = _scalar_quadratic(core,7,w)
        if value<0 or valid and (value==0)!=((h,i)==signed_trit_product_states((a,b,c,d,e))[:2]):
            raise ValueError("signed-trit technology cell failed its local audit")
    for w in range(16):
        a,b,c,g = tuple(w>>j&1 for j in range(4))
        value = _scalar_quadratic(majority,4,w)
        if value<0 or (value==0)!=(g==int(a+b+c>=2)):
            raise ValueError("majority cell failed its local audit")
    for a,b,c,d,e in product((0,1),repeat=5):
        if len({a,b,c})==1 or len({a,1-d,e})==1:
            continue
        h,i,C = signed_trit_product_states((a,b,c,d,e))
        g = int(a+b+1-e>=2)
        if (c-b)**2*(d+e-1)!=-1-a+c+e-h-i+C+2*g:
            raise ValueError("square-product readout is not exact")
        t,u = c-b,d+e-1
        sign = 2*a-1
        if sign*t*t*u*u != -3+a+c+e+h+i+C or t*t*u+t*u*u != 2*(c-i):
            raise ValueError("recycled paired readouts are not exact")
    return nae,core,majority


def _program(exponent,version=1,extra_trace=None,guard_trace=None,affine_layout=None):
    from sat_qubo.shared_inverse_leaf import restrict_coefficients

    x,y = normal_form(exponent,version)
    n,m = exponent,3**exponent
    atoms = []
    trits = {i:(2*i-1,2*i) for i in range(1,n)}
    width = 2*n-1
    pair_precision = {}
    squares = set()
    extra = []
    forms = {key(n,(0,1)):(-1,{0:2})}
    for i,(b,c) in trits.items():
        forms[key(n,(i,1))] = (0,{b:-1,c:1})
        forms[key(n,(0,1),(i,2))] = (-2,{0:2,b:1,c:1})
    for k in sorted(x.keys()|y.keys()):
        f = [(i,t) for i,t in enumerate(k) if i and t]
        if k in forms:
            continue
        if len(f)==2 and k[0]==1 and all(t==1 for _,t in f):
            ij = tuple(i for i,_ in f)
            pair_precision[ij] = pair_precision.get(ij,False) or bool(
                3*x.get(k,0)%m or 3*y.get(k,0)%m)
        elif len(f)==2 and k[0]==0 and tuple(t for _,t in f)==(2,1):
            pair_precision[tuple(i for i,_ in f)] = True
            squares.add(tuple(i for i,_ in f))
        elif version>=3 and len(f)==2 and (k[0],tuple(t for _,t in f)) in (
                (0,(1,2)),(1,(2,2))):
            pair_precision.setdefault(tuple(i for i,_ in f),True)
        elif version>=5 and k[0]==1 and sorted(t for i,t in f) in ([1,1,1,1],[1,1,2]):
            extra.append(k)
        else:
            raise ValueError("shifted series needs an unregistered monomial cell")

    factors={}
    if extra:
        # Factor the quartet using the same signed pair as the squared
        # triple. Three lifted input trits then feed two product cells.
        triple=next(k for k in extra if sum(bool(a) for a in k[1:])==3)
        common=tuple(i for i,a in enumerate(triple) if i and a==1)
        common_key=key(n,(0,1),*((i,1) for i in common))
        for k in extra:
            others=[(i,a) for i,a in enumerate(k) if i and a and i not in common]
            if len(others)==2 and all(a==1 for i,a in others):
                pair=tuple(i for i,a in others)
                factors[k]=common_key,key(n,(0,1),*others)
                pair_precision[pair]=True
            elif len(others)==1 and others[0][1]==2:
                factors[k]=common_key,key(n,(0,1),others[0])
            else:
                raise ValueError('unregistered exposed product factorization')
        pair_precision[common]=True
    need_exact = {mon for pair in factors.values() for mon in pair}

    nae,core,majority = _cells()
    promised = {i for pair in pair_precision for i in pair}
    for i in trits:
        if key(n,(0,1),(i,2)) in x.keys()|y.keys():
            promised.add(i)

    def add_atom(q,*ports):
        atoms.append((q,tuple((p,0,1) if isinstance(p,int) else (p[0],1,-1) for p in ports)))

    domains={}
    for i in sorted(promised):
        add_atom(nae,0,*trits[i])
        domains[i]=atoms[-1]
    records = {}
    parent_guards={}
    modes = ORIENTED_PAIR_LAYOUTS[exponent] if version==4 else (0,)*len(pair_precision)
    if len(modes)!=len(pair_precision):
        raise ValueError("oriented pair layout has the wrong number of sites")
    for ((i,j),carry),mode in zip(sorted(pair_precision.items()),modes):
        P = key(n,(0,1),(i,1),(j,1))
        S = key(n,(i,2),(j,1))
        R = key(n,(i,1),(j,2))
        W = key(n,(0,1),(i,2),(j,2))
        need_square = (i,j) in squares
        if version>=3:
            delta = [v.get(S,0)-v.get(R,0) for v in (x,y)]
            need_square = any(v%m for v in delta)
            carry = any((3*v.get(P,0)+v.get(W,0)+z)%m for v,z in zip((x,y),delta))
        if P in need_exact:
            carry=True
        b,c,d,e = _pair_view(trits[i],trits[j],mode)
        h,k = width,width+1
        width += 2
        start=len(atoms)
        add_atom(core,0,b,c,(d,),e,h,k)
        read = {0:-1,c:1,e:-1,h:-1,k:1}
        C = None
        if carry:
            C = width
            width += 1
            add_atom(majority,0,(c,),e,C)
            read[C] = 3
        forms[P] = (-1,read)
        if P in need_exact:
            parent_guards[P]=(domains[i],domains[j],*atoms[start:])
        g = None
        if need_square:
            g = width
            width += 1
            add_atom(majority,0,b,(e,),g)
        if need_square or version>=3:
            s = {0:-1,c:1,e:1,h:-1,k:-1}
            if C is not None:
                s[C]=1
            if g is not None:
                s[g]=2
            forms[S] = (-1,s)
        if version>=3:
            R_weights = {b:-v for b,v in s.items()}
            R_weights[c] += 2
            R_weights[k] -= 2
            forms[R] = (1,R_weights)
            forms[W] = (-3,{0:1,c:1,e:1,h:1,k:1,**({C:1} if C is not None else {})})
            # P and W are invariant under this action. S,R swap under
            # argument exchange and both negate under simultaneous sign flip.
            if mode & 1:
                forms[S],forms[R] = forms[R],forms[S]
            if mode & 2:
                for k_ in (S,R):
                    off,weights = forms[k_]
                    forms[k_] = (-off,{port:-value for port,value in weights.items()})
        records[i,j] = h,k,C,g
    nulls=[]
    lifted={}
    def trit(mon):
        nonlocal width
        if mon in lifted:
            return lifted[mon]
        off,w = forms[mon]
        b,c=width,width+1
        width+=2
        add_atom(nae,0,b,c)
        linear={i:-a for i,a in w.items() if a}
        linear[b],linear[c]=-1,1
        axes=tuple(sorted(linear)); local=[linear[i] for i in axes]
        sq=_zero_auxiliary_vector(off**2,[u*u-2*off*u for u in local],
                                  {(i,j):2*local[i]*local[j] for i,j in combinations(range(len(axes)),2)})
        add_atom(sq,*axes)
        nulls.append((b,c,-off,linear))
        if extra_trace is not None:
            extra_trace.append(('trit',b,c,off,tuple(w.items())))
        lifted[mon]=(b,c)
        return b,c
    if version>=7:
        if affine_layout is not None or len(factors)!=2:
            raise ValueError('the oriented affine layout is a fixed two-product recipe')
        affine_layout=(3,3)
    if affine_layout is not None and (version not in (6,7,8) or len(affine_layout)!=len(factors)
            or any(type(v) is not int or v not in range(4) for v in affine_layout)):
        raise ValueError('invalid affine product layout')
    for index,(mon,(u,v)) in enumerate(sorted(factors.items())):
        if version>=6:
            from compiler.guarded_affine_cell import add_forms,balanced_bits,literal,negate,sparse_affine_cell

            def recover(x):
                tr=[(i,a) for i,a in enumerate(x) if i and a]
                if len(tr)==1 and tr[0][1]==2:
                    square=x
                    gates=(domains[tr[0][0]],)
                elif len(tr)==2 and all(a==1 for i,a in tr):
                    square=key(n,(0,1),*((i,2) for i,a in tr))
                    gates=parent_guards[x]
                else:
                    raise ValueError('no certified affine trit reconstruction for this monomial')
                return balanced_bits(0,forms[x],forms[square]),gates

            (b,c),left_guards=recover(u)
            (d,e),right_guards=recover(v)
            mode=0 if affine_layout is None else affine_layout[index]
            if mode&1:
                (b,c),(d,e)=(d,e),(b,c)
            if mode&2:
                b,c,d,e=c,b,e,d
            guards=list(dict.fromkeys((*left_guards,*right_guards)))
            h,k=width,width+1
            width+=2
            C=None
            carry_form=None
            alias=False
            bundle=[(core,(literal(0),b,c,negate(d),e,literal(h),literal(k)))]
            if any(3*S.get(mon,0)%m for S in (x,y)):
                if version==8 and mode==3 and sorted(a for a in v[1:] if a)==[2]:
                    alias=_signed_square_carry_alias()
                    carry_form=literal(0)
                else:
                    C=width; width+=1
                    carry_form=literal(C)
                    bundle.append((majority,(literal(0),negate(c),e,carry_form)))
            q,aliases,info=sparse_affine_cell(bundle,guards)
            atoms.append((q,aliases))
            if guard_trace is not None:
                guard_trace.append(dict(info,monomial=mon,parents=len(guards),carry_reuses_sign=alias))
            extra=[(3,carry_form)] if carry_form is not None else []
            forms[mon]=add_forms((1,(-1,{})),(-1,literal(0)),(1,c),(-1,e),(-1,literal(h)),(1,literal(k)),*extra)
            if extra_trace is not None:
                extra_trace.append(('affine_product',b,c,d,e,h,k,C))
            continue
        b,c=trit(u); d,e=trit(v)
        h,k=width,width+1
        width+=2
        add_atom(core,0,b,c,(d,),e,h,k)
        read={0:-1,c:1,e:-1,h:-1,k:1}
        C=None
        if any(3*S.get(mon,0)%m for S in (x,y)):
            C=width; width+=1
            add_atom(majority,0,(c,),e,C)
            read[C]=3
        forms[mon]=(-1,read)
        if extra_trace is not None:
            extra_trace.append(('product',b,c,d,e,h,k,C))
    rows = []
    for view in (x,y):
        row = defaultdict(int)
        for monomial,coef in view.items():
            off,weight = forms[monomial]
            row[None] += coef*off
            for i,v in weight.items():
                row[i] += coef*v
        for b,c,off,w in nulls:
            if row[b]%m and row[c]%m:
                continue
            # This exact zero on every emitted word makes the physical
            # trit coordinates live without changing either residue.
            weight=next(k for k in range(1,m) if all((row[i]+k*v)%m for i,v in w.items()
                                                       if i in (b,c) or row[i]%m))
            row[None]+=weight*off
            for i,v in w.items():
                row[i]+=weight*v
        rows.append((row[None]%m,tuple(row[i]%m for i in range(width))))
    parts = [restrict_coefficients(q,aliases,width) for q,aliases in atoms]
    (lo,lw),(ro,rw) = rows
    leaf = dict(modulus=m,target=1,variables=width,source_variables=width,
                auxiliary_bits=sum(not a and not b for a,b in zip(lw,rw)),
                left_offset=lo,right_offset=ro,left_weights=lw,right_weights=rw,
                coefficients=tuple(map(sum,zip(*parts))),construction_type=METHOD,
                interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
                ternary_shifted_series=dict(version=version,exponent=exponent,complement_word=0))
    return leaf,atoms,trits,records,promised


def construct(exponent=8,*,complement_word=0,version=1):
    from sat_qubo.shared_inverse_leaf import complement_shared_leaf

    leaf = _program(exponent,version)[0]
    if type(complement_word) is not int or not 0<=complement_word<1<<leaf["variables"]:
        raise ValueError("invalid shifted-series complement")
    if complement_word:
        leaf = complement_shared_leaf(leaf,complement_word)
        leaf["ternary_shifted_series"]["complement_word"] = complement_word
    return leaf


def _audit_assembly(leaf,atoms):
    """Recover the total polynomial independently via local truth tables."""
    total = defaultdict(int)
    count = 0
    for q,aliases in atoms:
        raw = tuple(sorted(i for i,_,_ in aliases))
        if len(set(raw))!=len(raw):
            raise ValueError("technology aliases are not distinct")
        indices = {i:k for k,i in enumerate(raw)}
        words = [(sum((offset+sign*(w>>indices[i]&1))<<j
                      for j,(i,offset,sign) in enumerate(aliases))) for w in range(1<<len(raw))]
        tab = [_scalar_quadratic(q,len(raw),w) for w in words]
        if min(tab)<0:
            raise ValueError("negative technology cell")
        count += len(tab)
        for i in range(len(raw)):
            for w in range(len(tab)):
                if w>>i&1:
                    tab[w] -= tab[w^(1<<i)]
        for w,v in enumerate(tab):
            if v:
                sites = tuple(i for j,i in enumerate(raw) if w>>j&1)
                if len(sites)>2:
                    raise ValueError("nonquadratic literal assignment")
                total[sites] += v
    c,h,edges = _zero_auxiliary_terms(leaf["coefficients"],leaf["variables"])
    want = {():c,**{(i,):v for i,v in enumerate(h)},**edges}
    if any(total.get(k,0)!=want.get(k,0) for k in total.keys()|want.keys()):
        raise ValueError("literal assembly differs from its local truth tables")
    return count


def verify(leaf,*,deadline=None):
    from sat_qubo.shared_inverse_leaf import residues

    meta = leaf["ternary_shifted_series"]
    if (set(meta)!={"exponent","version","complement_word"}
            or type(meta["version"]) is not int or meta["version"] not in (1,2,3,4,5,6,7,8)):
        raise ValueError("invalid shifted-series metadata")
    exponent,version = meta["exponent"],meta["version"]
    extra_trace=[]
    _,atoms,trits,records,promised = _program(exponent,version,extra_trace)
    gauge = meta["complement_word"]
    ref = construct(exponent,complement_word=gauge,version=version)
    for k in ("modulus","target","variables","auxiliary_bits","left_offset","right_offset",
              "left_weights","right_weights","coefficients"):
        want,got = ref[k],leaf[k]
        if isinstance(want,tuple):
            same = isinstance(got,(list,tuple)) and all(type(v) is int for v in got) and tuple(got)==want
        else:
            same = type(got) is int and got==want
        if not same:
            raise ValueError(f"shifted-series certificate changed {k}")
    gauged = [(q,tuple((i,offset+sign*(gauge>>i&1),sign*(1-2*(gauge>>i&1)))
                       for i,offset,sign in aliases)) for q,aliases in atoms]
    local = _audit_assembly(leaf,gauged)
    n,m = leaf["variables"],leaf["modulus"]
    survivors,zeros = {},[]
    c,h,q = _zero_auxiliary_terms(leaf["coefficients"],n)
    edges = [(i,j,v) for (i,j),v in q.items() if v]
    modes = ORIENTED_PAIR_LAYOUTS[exponent] if version==4 else (0,)*len(records)
    for sign in (0,1):
        domains = [tuple((b,c) for b,c in product((0,1),repeat=2)
                         if i not in promised or len({sign,b,c})>1) for i in trits]
        for trit_bits in product(*domains):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError("shifted-series verification deadline")
            row = [sign,*(b for pair in trit_bits for b in pair),*([0]*(n-1-2*len(trits)))]
            for ((i,j),(h1,i1,C,g)),mode in zip(records.items(),modes):
                b,c1,d,e = _pair_view(trit_bits[i-1],trit_bits[j-1],mode)
                hi,ii,carry = signed_trit_product_states((sign,b,c1,1-d,e))
                row[h1],row[i1] = hi,ii
                if C is not None:
                    row[C] = carry
                if g is not None:
                    row[g] = int(sign+b+1-e>=2)
            for item in extra_trace:
                if item[0]=='trit':
                    _,b,c1,off,w=item
                    t=off+sum(v*row[i] for i,v in w)
                    if t not in (-1,0,1):
                        raise ValueError('lifted product is not a balanced trit')
                    row[b],row[c1]=(0,1) if t==1 else (1,0) if t==-1 else (1-sign,1-sign)
                elif item[0]=='product':
                    _,b,c1,d,e,h1,i1,C=item
                    h0,i0,c0=signed_trit_product_states((sign,row[b],row[c1],1-row[d],row[e]))
                    row[h1],row[i1]=h0,i0
                    if C is not None:
                        row[C]=c0
                else:
                    _,*forms,h1,i1,C=item
                    v=[off+sum(a*row[i] for i,a in weights.items()) for off,weights in forms]
                    if any(a not in (0,1) for a in v):
                        raise ValueError('affine substitution lost a promised raw trit bit')
                    h0,i0,c0=signed_trit_product_states((sign,v[0],v[1],1-v[2],v[3]))
                    row[h1],row[i1]=h0,i0
                    if C is not None:
                        row[C]=c0
            row = [b^(gauge>>i&1) for i,b in enumerate(row)]
            x,y = residues(leaf,row)
            if x*y%m!=1 or c+sum(v*b for v,b in zip(h,row))+sum(v*row[i]*row[j] for i,j,v in edges):
                raise ValueError("shifted-series zero failed the arithmetic or the energy audit")
            w = sum(b<<i for i,b in enumerate(row))
            zeros.append(w)
            survivors.setdefault((x,y),w)
    if len(survivors)!=2*m//3:
        raise ValueError("shifted-series certificate lost a unit pair")
    return dict(status="verified",proof_method=METHOD,integer_arithmetic=True,
                covered_cube_assignments=1<<n,local_truth_table_rows=local,
                signed_product_cells=len(records),promised_trits=len(promised),
                invalid_semantic_gap_lower_bound=1,unit_pairs=len(survivors),
                all_zero_words=sorted(zeros),
                witnesses=sorted((x,y,w) for (x,y),w in survivors.items()))
