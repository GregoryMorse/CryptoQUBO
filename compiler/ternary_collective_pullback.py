"""An exact one-port contraction of a collective ternary successor."""

from collections import defaultdict
from itertools import combinations
import time

from compiler import ternary_successor_lift as successor
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector

METHOD = "integer_ternary_collective_trit_pullback"


def _program(meta):
    from sat_qubo.shared_inverse_leaf import complement_shared_leaf

    if set(meta)!={"version","base","trit","complement_word"} or meta["version"]!=1:
        raise ValueError("invalid ternary pullback metadata")
    spec,trit,word = (meta[k] for k in ("base","trit","complement_word"))
    version = spec["version"]
    if (type(trit) is not int or trit not in (0,1) or version not in (2,3)
            or spec.get("complement_word",0)):
        raise ValueError("uncomplemented collective parent required")
    strength = spec.get("order_strength",9)
    base = successor.construct(spec["parent"],spec["linear"],spec["terms"],
                               version=version,order_strength=strength)
    _,gates,highs,square = successor._program(spec["parent"],spec["linear"],spec["terms"],
                                             version,strength)
    off,weights,sites,cut,_ = square
    p = sites[trit]
    affected = tuple(g for g in gates if p in g)
    if len(affected)!=1 or affected[0][1]!=p or affected[0][0]!=0 or affected[0] not in gates[cut:]:
        raise ValueError("pullback requires just one downstream sign gate")
    coef = weights[p]
    if abs(coef)!=1:
        raise ValueError("trit is not an integer unit pivot")
    form = {None:-off*coef,**{i:-k*coef for i,k in weights.items() if i!=p}}
    retained = tuple(i for i in range(base["variables"]) if i!=p)
    new = {i:k for k,i in enumerate(retained)}
    past,h0,q0 = _zero_auxiliary_terms(base["coefficients"],base["variables"])
    h,q = defaultdict(int),defaultdict(int)
    c = past

    def add(i,j,value):
        nonlocal c
        if i is None and j is None:
            c += value
        elif i is None or j is None or i==j:
            h[j if i is None else i] += value
        else:
            q[tuple(sorted((i,j)))] += value

    for i,k in enumerate(h0):
        if i!=p:
            add(i,None,k)
        else:
            for j,v in form.items():
                add(j,None,k*v)
    for (a,b),k in q0.items():
        if p not in (a,b):
            add(a,b,k)
        else:
            i = b if a==p else a
            for j,v in form.items():
                add(i,j,k*v)
    # The old Boolean expansion of the removed square contributes
    # L-L^2 at the integer lift. Restore it, then add L(L-1).
    for i,a in form.items():
        add(i,None,-2*a)
        for j,b in form.items():
            add(i,j,2*a*b)

    def decoder(side):
        row = base[side+"_weights"]
        return (base[side+"_offset"]+row[p]*form[None],
                [row[i]+row[p]*form.get(i,0) for i in retained])

    m = base["modulus"]
    step = m//3
    lo,left = decoder("left")
    ro,right = decoder("right")
    exposed = []
    for i,(a,b) in enumerate(zip(left,right)):
        if not (a%m or b%m):
            # Shift opposite views by one old-modulus unit. This has
            # no effect on the product mod m because X=Y mod 3.
            if retained[i] in highs:
                raise AssertionError("a free high site was hidden")
            left[i] += step
            right[i] -= step
            exposed.append(i)
    width = len(retained)
    leaf = {k:v for k,v in base.items() if k!="ternary_successor"}
    leaf.update(variables=width,left_offset=lo%m,right_offset=ro%m,
                left_weights=tuple(w%m for w in left),right_weights=tuple(w%m for w in right),
                auxiliary_bits=0,construction_type=METHOD,
                coefficients=tuple(_zero_auxiliary_vector(c,[h[i] for i in retained],
                                   {(new[i],new[j]):v for (i,j),v in q.items()})),
                ternary_collective_pullback=meta)
    return complement_shared_leaf(leaf,word) if word else leaf,base,p,retained,form,exposed


def construct(base,*,trit=0,complement_word=0):
    meta = dict(version=1,base=base["ternary_successor"],trit=trit,complement_word=complement_word)
    return _program(meta)[0]


def verify(leaf,*,deadline=None):
    from sat_qubo.shared_inverse_leaf import residues

    meta = leaf["ternary_collective_pullback"]
    ref,base,p,retained,form,exposed = _program(meta)
    for k in successor.PARENT_FIELDS:
        v,w = ref[k],leaf[k]
        if isinstance(v,tuple):
            agree = isinstance(w,(list,tuple)) and all(type(x) is int for x in w) and tuple(w)==v
        else:
            agree = type(v) is type(w) and v==w
        if not agree:
            raise ValueError(f"ternary pullback changed {k}")
    parent = successor.verify(base,deadline=deadline)
    # The independent polynomial check uses a unisolvent set in the
    # retained cube. The declared raw energy is the old polynomial
    # after L is substituted, plus 2L(L-1).
    c0,h0,q0 = _zero_auxiliary_terms(base["coefficients"],base["variables"])
    c,h,q = _zero_auxiliary_terms(leaf["coefficients"],leaf["variables"])
    e0 = [(i,j,k) for (i,j),k in q0.items() if k]
    edge = [(i,j,k) for (i,j),k in q.items() if k]
    gauge = meta["complement_word"]
    n,m = leaf["variables"],leaf["modulus"]
    for d in range(3):
        for sites in combinations(range(n),d):
            chosen = sum(1<<i for i in sites)^gauge
            raw = [0]*(n+1)
            for k,i in enumerate(retained):
                raw[i] = chosen>>k&1
            raw[p] = r = form[None]+sum(v*raw[i] for i,v in form.items() if i is not None)
            want = c0+sum(a*b for a,b in zip(h0,raw))+sum(k*raw[i]*raw[j] for i,j,k in e0)+2*r*(r-1)
            got = c+sum(h[i] for i in sites)+sum(q[i,j] for i,j in combinations(sites,2))
            if want!=got:
                raise ValueError("pullback failed independent energy interpolation")
    # For L outside {0,1}, each of 0, 3-2L, L, 1-L (the four
    # branches of the sole downstream AND) plus L(L-1) is positive
    # for all integers L<=-1 or L>=2. Hence only the projected parent
    # zeros can be zeros; the argument covers the entire cube.
    coverage,zeros = {},[]
    for word in parent["all_zero_words"]:
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("ternary pullback verification unfinished")
        if word>>p&1 != form[None]+sum(k*(word>>i&1) for i,k in form.items() if i is not None):
            raise ValueError("trit not determined by the affine row")
        new = sum((word>>i&1)<<k for k,i in enumerate(retained))^gauge
        bits = tuple(new>>i&1 for i in range(n))
        x,y = residues(leaf,bits)
        if x*y%m!=1 or c+sum(a*b for a,b in zip(h,bits))+sum(k*bits[i]*bits[j] for i,j,k in edge):
            raise ValueError("pullback changed the inverse zero graph")
        coverage.setdefault((x,y),new)
        zeros.append(new)
    if len(coverage)!=2*m//3 or len(set(zeros))!=len(zeros):
        raise ValueError("pullback missed or merged an inverse word")
    return dict(status="verified",proof_method=METHOD,integer_arithmetic=True,
                covered_cube_assignments=1<<n,explicit_parent_assignments=parent["explicit_parent_assignments"],
                interpolated_polynomial_rows=1+n+n*(n-1)//2,
                exposed_by_antisymmetric_shift=exposed,invalid_semantic_gap_lower_bound=1,
                unit_pairs=len(coverage),all_zero_words=sorted(zeros),
                witnesses=sorted((x,y,w) for (x,y),w in coverage.items()))
