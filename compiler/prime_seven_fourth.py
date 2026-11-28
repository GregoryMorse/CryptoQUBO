"""A shifted-digit constructive control for inverses modulo 7**4."""

from collections import defaultdict
from itertools import combinations, product
import time

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector

P = 7
M = P**4
METHOD = "integer_shifted_digit_seven_fourth"
MIDDLE_WORDS = (1,3,8,13,24,27,31)
MIDDLE_Q = (1,-1,3,3,-1,3,-3,-2,2,1,1,1,-3,-2,0,-3)
PULLBACK_COMPLEMENT = 192277954851540
CAP64_DELTAS = (
    (7,4),(12,4),(14,1),(17,-3),(19,-3),(322,-1),(327,-2),(328,1),
    (331,1),(332,1),(333,1),(334,1),(339,-1),(364,1),(365,-1),(368,-1),
    (369,-1),(370,-3),(372,-1),(374,-1),(408,2),(410,1),(413,-1),
    (414,-1),(415,-1),(522,1),(523,-1),(559,-1),(560,-6),(562,-2),
    (563,1),(564,-2),(565,1),(595,-1),(598,1),(599,1),(600,1),
    (631,-1),(632,3),(634,3),(697,1),(699,1),(729,1),(760,1),(1225,-1),
)


def _program(version=2):
    if type(version) is not int or version not in (2,3,6,8,10):
        raise ValueError("unknown shifted fourth layout")
    h,q,constant = [],defaultdict(int),0
    ands = {}

    def allocate():
        i = len(h)
        h.append(0)
        return i

    def edge(i,j,value):
        if i==j:
            h[i] += value
        else:
            q[min(i,j),max(i,j)] += value

    def tri():
        a,b,e,f = tuple(allocate() for _ in range(4))
        h[f] += 3
        for i,j,v in ((e,f,-2),(a,e,3),(a,f,-3),(b,e,1),(b,f,-2),(a,b,3)):
            edge(i,j,v)
        return a,b,e,f

    def out_and(a,b):
        key = tuple(sorted((a,b)))
        if a==b:
            return a
        if key not in ands:
            u = ands[key] = allocate()
            h[u] += 3
            edge(a,b,1)
            edge(a,u,-2)
            edge(b,u,-2)
        return ands[key]

    def square(offset,weights):
        nonlocal constant
        constant += offset*offset
        for i,v in weights.items():
            h[i] += v*v+2*offset*v
        for (i,v),(j,w) in combinations(weights.items(),2):
            edge(i,j,2*v*w)

    def accumulate(out,form,factor):
        off,v = form
        out[None] += factor*off
        for i,w in v.items():
            out[i] += factor*w

    def times(out,form1,form2,factor):
        a,ar = form1
        b,br = form2
        accumulate(out,form1,factor*b)
        accumulate(out,(0,br),factor*a)
        for i,x in ar.items():
            for j,y in br.items():
                k = factor*x*y % M
                if k:
                    out[out_and(i,j)] += k

    def digit():
        a,b,e,f = tri()
        g = allocate()
        for i in (a,b,e,f):
            edge(g,i,1)
        return ((-1,{a:-1,b:-2,e:2,f:4,g:1}),
                (1,{a:3,b:8,g:-1}), (a,b,e,f,g))

    def narrower_digit():
        # Exact square modulo 7 and an integer value on only four
        # coordinates. The seven zero words are in increasing value order.
        d = tuple(allocate() for _ in range(5))
        linear = (1,1,1,1,1)
        quad = (-2,0,2,2,-1,-1,0,-1,-2,1)
        for i,a in zip(d,linear):
            h[i] += a
        for (i,j),a in zip(combinations(d,2),quad):
            edge(i,j,a)
        if version in (6,8,10):
            # Relabel the same verified zero graph. The new integer
            # values have magnitude at most two in the linear weights.
            return (-3,dict(zip(d[1:],(2,2,2,-1)))), (9,dict(zip(d,(-4,-4,0,4,-5)))), d
        return (-3,dict(zip(d[1:],(1,1,1,3)))), (2,dict(zip(d,(6,3,4,5,2)))), d

    def pivot_digit():
        nonlocal constant
        d = tuple(allocate() for _ in range(5))
        constant += MIDDLE_Q[0]
        for i,k in zip(d,MIDDLE_Q[1:6]):
            h[i] += k
        for (i,j),k in zip(combinations(d,2),MIDDLE_Q[6:]):
            edge(i,j,k)
        return (-3,dict(zip(d[1:],(1,1,2,2)))), (1,dict(zip(d[:3],(1,2,5)))), d

    def three_view_digit():
        # Three weighted value bits; their three pair products give
        # the square directly. Select the c=1 representative of zero.
        a,b,c = raw = tuple(allocate() for _ in range(3))
        ab,ac,bc = (out_and(i,j) for i,j in combinations(raw,2))
        h[ab] += 1
        edge(ab,c,-1)
        return (-3,{a:1,b:2,c:3}), (9,{a:-5,b:-8,c:-9,ab:4,ac:6,bc:12}), (*raw,ab,ac,bc)

    w = next(i for i in range(2,M,P) if (i*i+i+1)%M==0)
    v = pow(w,-1,M)
    if version == 2:
        a,b,e,f = root = tri()
        alpha = -1,{a:1-w,b:-w,e:2,f:2*w}
        beta = -1,{a:1-v,b:-v,e:2,f:2*v}
    else:
        x,y,z,a,b = root = tuple(allocate() for _ in range(5))
        # With A=x+y-1 and B=x+z-1 the nonzero cube words give
        # the six signed Teichmüller roots A+wB. The class bits are
        # a=(A==0) and b=(A==B); the forbidden A=B=0 has a=b=1.
        alpha = -1-w,{x:1+w,y:1,z:w}
        beta = -1-v,{x:1+v,y:1,z:v}
    alpha2 = 1,{a:w*w-1,b:(1+w)**2-1}
    U,U2,ub = narrower_digit() if version in (6,8,10) else digit()
    V,V2,vb = (three_view_digit() if version == 10 else
                pivot_digit() if version == 8 else narrower_digit())
    Z,Z2,zb = narrower_digit()
    root_relations = ()
    if version in (3,6,8,10):
        t,s = allocate(),allocate()
        root_relations = ((0,{x:1,y:1,a:-1,t:-2}),(-1,{y:1,z:1,b:1,s:-2}))
        for rel in root_relations:
            square(*rel)
        edge(a,b,1)
    carry = allocate()
    coeff = {**U[1],**V[1],**{i:-x for i,x in Z[1].items()},carry:7}
    relation = U[0]+V[0]-Z[0]-4,coeff
    square(*relation)

    # Select the signed representative T of U and the shifted second
    # digit. The displayed formulas follow by multiplying both rows
    # and cancelling terms through degree three in p.
    l,r = defaultdict(int),defaultdict(int)
    half = pow(2,-1,M)
    accumulate(l,alpha,1)
    times(l,alpha,U,P)
    times(l,alpha,U2,P*P*half)
    times(l,alpha2,V,P*P)
    accumulate(r,beta,1)
    times(r,beta,U,-P)
    times(r,beta,U2,P*P*half)
    accumulate(r,V,-P*P)
    # Polarization gives 2UV = (Z+4)^2-U^2-V^2 over F_7.
    accumulate(r,Z2,P**3)
    accumulate(r,Z,8*P**3)
    r[None] += 16*P**3
    accumulate(r,U2,-P**3)
    accumulate(r,V2,-P**3)

    # The two old class bits are complemented. On their three legal
    # words, the vectors (1,4), (4,1), (5,5) have the needed slope.
    high = []
    for weight in (1,2,3):
        i,j = allocate(),allocate()
        high.append((i,j))
        # Guard w_i*a and w_j*b, plus one nonnegative graph edge
        # between the two active output sites.
        h[i] += 1
        h[j] += 1
        edge(i,a,2)
        edge(j,b,2)
        edge(i,b,-1)
        edge(j,a,-1)
        edge(i,j,-2)
        l[i] += P**3*weight
        r[i] -= 4*P**3*weight
        l[j] += 4*P**3*weight
        r[j] -= P**3*weight
    projected = dict(l)
    for rel in root_relations:
        accumulate(l,rel,P**2)
    accumulate(l,relation,P**2)
    left,right = (tuple(a[i]%M for i in range(len(h))) for a in (l,r))
    if any(not x and not y for x,y in zip(left,right)):
        raise AssertionError("shifted digit program contains a hidden coordinate")
    leaf = dict(modulus=M,target=1,variables=len(h),source_variables=len(h),auxiliary_bits=0,
                left_offset=l[None]%M,right_offset=r[None]%M,left_weights=left,right_weights=right,
                coefficients=tuple(_zero_auxiliary_vector(constant,h,q)),
                construction_type=METHOD,interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
                odd_prime_fourth=dict(prime=7,version=version))
    return leaf,dict(root=root,U=ub,V=vb,Z=zb,high=high,carry=carry,ands=ands,
                     class_bits=(a,b),root_relations=root_relations,
                     sum_relation=relation,
                     projected_left=(projected.get(None,0)%M,
                                     tuple(projected.get(i,0)%M for i in range(len(h)))))


def construct(version=2):
    if version in (4,5,7,9,11,12):
        return _eliminated(version)[0]
    return _program(version)[0]


def _parity_row(prog):
    u,a,c,z,q = prog["U"][4],prog["V"][0],prog["V"][2],prog["Z"][4],prog["carry"]
    return {u:-1,a:-1,c:1,z:-1,q:1}


def _eliminated(version,*,parity_pivot=2,low_guard=4,high_guard=2):
    """Pull back onto integer affine forms, guarding each eliminated bit."""
    if type(version) is not int or version not in (4,5,7,9,11,12):
        raise ValueError("unknown fourth pullback")
    if version == 9:
        leaf,retained,projected = _eliminated(7)
        coefficients = list(leaf["coefficients"])
        for i,delta in CAP64_DELTAS:
            coefficients[i] += delta
        return dict(leaf,coefficients=tuple(coefficients),
                    odd_prime_fourth=dict(prime=P,version=version)),retained,projected
    parent, prog = _program(10 if version in (11,12) else 8 if version == 7 else 3)
    al,bl = prog["class_bits"]
    constraints = list(zip((al,bl),prog["root_relations"]))
    if version in (5,7,11):
        column = 0 if version == 11 else 2 if version == 7 else 3
        constraints.append((prog["V"][column],prog["sum_relation"]))
    pivots = {}
    for v,(off,row) in constraints:
        divisor = row[v]
        if abs(divisor) != 1:
            raise AssertionError("expected a unit pivot")
        pivots[v] = {None:-off//divisor,**{i:-w//divisor for i,w in row.items() if i!=v}}
    extended_width = parent["variables"]
    guards = {v:7 if v in (al,bl) else 4 if version==11 else 2 for v in pivots}
    if version == 12:
        # On the parent zeros the odd row `-1 + parity` is -2 or 0.
        # Introduce e and split the full row R as 2*R1 + R0,
        # where R0=1+parity-2e. Solve both rows by unit pivots.
        e = extended_width
        extended_width += 1
        a,z = prog["V"][0],prog["Z"][parity_pivot]
        parity = _parity_row(prog)
        low = {None:1,**parity,e:-2}
        pivots[a] = {i:w for i,w in low.items() if i!=a}
        off,row = prog["sum_relation"]
        raw = {None:off,**row}
        high = defaultdict(int,raw)
        for i,k in low.items():
            high[i] -= k
        if any(k%2 for k in high.values()):
            raise AssertionError("nonintegral high row")
        high = defaultdict(int,{i:k//2 for i,k in high.items()})
        scale = high.pop(a)
        for i,k in pivots[a].items():
            high[i] += scale*k
        if high.pop(z)!=-1:
            raise AssertionError("expected a unit pivot for the high row")
        pivots[z] = {i:k for i,k in high.items() if k}
        constraints.extend(((a,prog["sum_relation"]),(z,prog["sum_relation"])))
        guards.update({a:low_guard,z:high_guard})
    carries = tuple(i for _,row in prog["root_relations"] for i,v in row.items() if v == -2)
    anchor = tuple(i for i in (*prog["root"][:3],*carries,*prog["U"],*prog["V"]) if i not in pivots)
    if len(anchor) < 15:
        anchor += (prog["carry"],)
    retained = (*anchor,*(i for i in range(extended_width) if i not in pivots and i not in anchor))
    positions = {i:j for j,i in enumerate(retained)}
    forms = {i:{j:1} for i,j in positions.items()}
    forms.update({i:{None if j is None else positions[j]:w for j,w in row.items()}
                  for i,row in pivots.items()})

    c,linear,pairs = _zero_auxiliary_terms(parent["coefficients"],parent["variables"])
    h,q = defaultdict(int),defaultdict(int)

    def add(i,j,w):
        nonlocal c
        if i is None and j is None:
            c += w
        elif i is None or j is None or i == j:
            h[j if i is None else i] += w
        else:
            q[tuple(sorted((i,j)))] += w

    def transform(row,dst,scale):
        for i,w in row.items():
            for j,b in ({None:1} if i is None else forms[i]).items():
                dst[j] += scale*w*b

    def product_into(a,b,scale):
        for i,v in a.items():
            for j,w in b.items():
                add(i,j,scale*v*w)

    for i,w in enumerate(linear):
        product_into(forms[i],{None:1},w)
    for (i,j),w in pairs.items():
        product_into(forms[i],forms[j],w)

    # Multilinearization used v*v=v for squares prior to substitution.
    # Restore each removed square as a literal square (identically zero);
    # then add the integer Boolean-domain guards L_i(L_i-1).
    for i,(_,row) in constraints:
        guard = guards[i]
        a = forms[i]
        product_into(a,a,guard+row[i]**2)
        product_into(a,{None:1},-guard-row[i]**2)

    def decoder(offset,weights):
        row = defaultdict(int)
        transform({None:offset,**dict(enumerate(weights))},row,1)
        return row[None]%M,tuple(row[j]%M for j in range(len(retained)))

    lo,lw = decoder(parent["left_offset"],parent["left_weights"])
    ro,rw = decoder(parent["right_offset"],parent["right_weights"])
    projected = decoder(*prog["projected_left"])
    coefficients = _zero_auxiliary_vector(c,[h[i] for i in range(len(retained))],q)
    if any(v != int(v) for v in coefficients):
        raise ValueError("affine pullback did not preserve integer coefficients")
    leaf = dict(parent,variables=len(retained),left_offset=lo,left_weights=lw,
                right_offset=ro,right_weights=rw,
                auxiliary_bits=sum(not a and not b for a,b in zip(lw,rw)),
                coefficients=tuple(map(int,coefficients)),
                odd_prime_fourth=dict(prime=P,version=version))
    if version == 7:
        from sat_qubo.shared_inverse_leaf import complement_shared_leaf
        leaf = complement_shared_leaf(leaf,PULLBACK_COMPLEMENT)
        offset,weights = projected
        mask = tuple(PULLBACK_COMPLEMENT>>j&1 for j in range(leaf["variables"]))
        projected = ((offset+sum(w*b for w,b in zip(weights,mask)))%M,
                     tuple((1-2*b)*w%M for w,b in zip(weights,mask)))
    return leaf,retained,projected


def projected_left_decoder(leaf):
    version = leaf["odd_prime_fourth"]["version"]
    if version in (4,5,7,9,11,12):
        ref,_,projection = _eliminated(version)
    else:
        ref,prog = _program(version)
        projection = prog["projected_left"]
    if (leaf["modulus"]!=M or leaf["variables"]!=ref["variables"] or
            leaf["left_offset"]!=ref["left_offset"] or
            tuple(leaf["left_weights"])!=ref["left_weights"] or
            tuple(leaf["coefficients"])!=ref["coefficients"] or
            leaf.get("verification",{}).get("proof_method")!=METHOD):
        raise ValueError("adapter projection requires the canonical verified shifted left decoder")
    return projection


def verify(leaf, *, deadline=None):
    from sat_qubo.shared_inverse_leaf import residues

    version = leaf["odd_prime_fourth"]["version"]
    if version in (4,5,7,9,11,12):
        ref,retained,_ = _eliminated(version)
    else:
        ref,prog = _program(version)
    for k in ("modulus","target","variables","auxiliary_bits","left_offset","right_offset",
              "left_weights","right_weights","coefficients","odd_prime_fourth"):
        a,b = ref[k],leaf[k]
        if isinstance(a,tuple):
            same = isinstance(b,(tuple,list)) and all(type(v) is int for v in b) and tuple(b)==a
        else:
            same = type(a) is type(b) and a==b
        if not same:
            raise ValueError(f"changed shifted fourth field: {k}")
    if version in (4,5,7,9,11,12):
        from scripts.admit_anchored_prime_squares import component_cube_audit
        balanced = version in (7,9)
        prior = verify(construct(10 if version in (11,12) else 8 if balanced else 3),deadline=deadline)
        audit = component_cube_audit(leaf["coefficients"],leaf["variables"],15,deadline=deadline)
        gauge = PULLBACK_COMPLEMENT if balanced else 0
        zeros = prior["all_zero_words"]
        if version == 12:
            par,program = _program(10)
            parity = _parity_row(program)
            ext = []
            for w in zeros:
                v = 1+sum(k*(w>>i&1) for i,k in parity.items())
                if v not in (0,2):
                    raise ValueError("parity split needs more than one bit")
                ext.append(w|(v//2)<<par["variables"])
            zeros = ext
        reduced = sorted(sum((w>>j&1)<<i for i,j in enumerate(retained)) ^ gauge for w in zeros)
        if reduced != audit["all_zero_words"]:
            raise ValueError("affine pullback changed the fourth-power zero graph")
        coverage = {}
        for w in reduced:
            xy = residues(leaf,tuple(w>>j&1 for j in range(len(retained))))
            if xy[0]*xy[1]%M != 1:
                raise ValueError("affine pullback changed a fourth-power label")
            coverage.setdefault(xy,w)
        if len(coverage) != prior["unit_pairs"]:
            raise ValueError("affine pullback lost an inverse")
        return dict(audit,proof_method=METHOD,unit_pairs=len(coverage),integer_arithmetic=True,
                    invalid_semantic_gap_lower_bound=audit["minimum_invalid_energy"],
                    witnesses=sorted((x,y,w) for (x,y),w in coverage.items()))
    off,h,edges = _zero_auxiliary_terms(leaf["coefficients"],leaf["variables"])
    edges = [(i,j,c) for (i,j),c in edges.items() if c]
    n = leaf["variables"]
    roots = (0,4,1,9,2,14) if version == 2 else (16,4,10,13,3,23)
    codes = {-1:0,1:4,-2:1,2:9,-3:2,3:14,0:16}
    small = dict(zip(range(-3,4),(0,3,7,14,20,22,30)))
    if version in (6,8,10):
        small = codes = dict(zip(range(-3,4),(0,20,3,22,7,30,14)))
    middle = (dict(zip(range(-3,4),(0,1,2,4,5,6,7))) if version == 10 else
              dict(zip(range(-3,4),MIDDLE_WORDS)) if version == 8 else small)
    words,seen = [],{}
    for rt,u,v,th in product(roots,codes,codes,product((0,1),repeat=3)):
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("shifted fourth zero verification unfinished")
        state = [0]*n
        w = u+v
        carry = int(w<1)
        z = w+7*carry-4
        for coords,bits in ((prog["root"],rt),(prog["U"],codes[u]),(prog["V"],middle[v]),(prog["Z"],small[z])):
            for j,i in enumerate(coords):
                state[i] = bits>>j&1
        for relation_offset,row in prog["root_relations"]:
            output = next(i for i,v in row.items() if v == -2)
            state[output] = (relation_offset+sum(v*state[i] for i,v in row.items() if i!=output))//2
        state[prog["carry"]] = carry
        for (i,j),k in prog["ands"].items():
            state[k] = state[i]&state[j]
        a,b = prog["class_bits"]
        for on,(i,j) in zip(th,prog["high"]):
            state[i],state[j] = on*(1-state[a]),on*(1-state[b])
        x,y = residues(leaf,state)
        energy = off+sum(a*b for a,b in zip(state,h))+sum(c*state[i]*state[j] for i,j,c in edges)
        if energy or x*y%M!=1:
            raise ValueError("invalid shifted fourth zero")
        c = sum(b<<i for i,b in enumerate(state))
        words.append(c)
        seen.setdefault((x,y),c)
    if len(seen)!=P**3*(P-1):
        raise ValueError("shifted seventh-digit chart is missing a unit pair")
    return dict(status="verified",proof_method=METHOD,unit_pairs=len(seen),
                invalid_semantic_gap_lower_bound=1,integer_arithmetic=True,
                witnesses=sorted((x,y,w) for (x,y),w in seen.items()),all_zero_words=sorted(words))
