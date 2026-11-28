"""Exact successor lift of a 3-power inverse leaf using a shared sign correction."""

from collections import defaultdict
from itertools import combinations, product
import time

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector

METHOD = "integer_ternary_successor_correction"
PARENT_FIELDS = ("modulus","target","variables","auxiliary_bits","left_offset",
                 "right_offset","left_weights","right_weights","coefficients")


def _program(parent,linear,terms,version=1,order_strength=9):
    n,m = parent["variables"],parent["modulus"]
    t = m
    while t>1 and t%3==0:
        t //= 3
    if (type(m) is not int or t!=1 or not 3<=m<=6561 or type(n) is not int
            or not 1<=n<=24 or parent["target"]!=1 or parent["auxiliary_bits"]):
        raise ValueError("bounded canonical ternary parent required")
    if len(linear)!=n+1 or any(type(x) is not int or x not in (0,1,2) for x in linear):
        raise ValueError("invalid affine correction")
    if len(terms)>30:
        raise ValueError("bounded correction term count exceeded")
    c,unary,edges = _zero_auxiliary_terms(parent["coefficients"],n)
    h = list(unary)
    q = defaultdict(int,edges)
    lo = parent["left_offset"]
    ro = parent["right_offset"]+m*linear[0]
    left = list(parent["left_weights"])
    right = [w+m*v for w,v in zip(parent["right_weights"],linear[1:])]
    ports = {}
    gates = []
    aggregate = defaultdict(int)

    def add_port(a,b,field=0):
        i = len(h)
        left.append(a)
        right.append(b)
        h.append(field)
        return i

    def and_port(a,b):
        a,b = sorted((a,b))
        if (a,b) not in ports:
            z = ports[a,b] = add_port(0,0,3)
            q[a,b] += 1
            q[a,z] -= 2
            q[b,z] -= 2
            gates.append((a,b,z))
        return ports[a,b]

    seen = set()
    for term in terms:
        if len(term)!=4 or any(type(v) is not int for v in term):
            raise ValueError("invalid correction term")
        kind,i,j,k = term
        if (kind not in (1,2) or not 0<=i<j<n or k not in (1,2)
                or kind==2 and i==0 or (kind,i,j) in seen):
            raise ValueError("invalid sign-product correction")
        seen.add((kind,i,j))
        u = and_port(i,j)
        if kind==2 and version in (2,3):
            aggregate[u] += 1 if k==1 else -1
        else:
            right[u] += m*k
            if kind==2:
                right[and_port(0,u)] += m*k
    square = None
    if version in (2,3):
        if not aggregate:
            raise ValueError("collective version needs a signed correction block")
        # The signed sum T = d+3q with d in {-1,0,1}. Expose the
        # vanished row on the left, and multiply only the two trit
        # output bits by the shared sign bit.
        base = len(h)
        down = (sum(min(0,v) for v in aggregate.values())+1)//3
        up = (sum(max(0,v) for v in aggregate.values())+1)//3
        positive,negative = add_port(0,m),add_port(0,-m)
        row = {**aggregate,positive:-1,negative:1}
        rem,total = up-down,0
        quotient = []
        while rem:
            w = 1 if version==3 else min(rem,total+1)
            i = add_port(0,0)
            row[i] = -3*w
            quotient.append(i)
            rem -= w
            total += w
        order = tuple(combinations(quotient,2)) if version==3 else ()
        square = (-3*down,row,tuple(range(base,len(h))),len(gates),order)
        c += 9*down*down
        for i,v in row.items():
            left[i] += v
            h[i] += v*v-6*down*v
        for (i,v),(j,w) in combinations(row.items(),2):
            q[min(i,j),max(i,j)] += 2*v*w
        # On thermometer words, q_i >= q_j for i<j. Charge a
        # nonnegative guard strength*(1-q_i)*q_j: this cuts the original
        # +18 coefficient while retaining every quotient.
        for i,j in order:
            h[j] += order_strength
            q[i,j] -= order_strength
        lo -= 3*down
        right[and_port(0,positive)] += m
        right[and_port(0,negative)] -= m
    highs = (add_port(m,-m),add_port(m,-m))
    width,modulus = len(h),3*m
    if width>64:
        raise ValueError("successor width guard exceeded")
    lw,rw = (tuple(w%modulus for w in row) for row in (left,right))
    leaf = dict(modulus=modulus,target=1,variables=width,source_variables=width,
                auxiliary_bits=sum(not a and not b for a,b in zip(lw,rw)),
                left_offset=lo%modulus,right_offset=ro%modulus,left_weights=lw,right_weights=rw,
                coefficients=tuple(_zero_auxiliary_vector(c,h,q)),construction_type=METHOD,
                interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
                ternary_successor=dict(version=version,parent={k:parent[k] for k in PARENT_FIELDS},
                                       linear=tuple(linear),terms=tuple(tuple(t) for t in terms)))
    return leaf,tuple(gates),highs,square


def construct(parent,linear,terms,*,version=1,order_strength=9,complement_word=0):
    if type(version) is not int or version not in (1,2,3):
        raise ValueError("unknown ternary successor version")
    if (type(order_strength) is not int or not 1<=order_strength<=16
            or type(complement_word) is not int or complement_word<0
            or version!=3 and (order_strength!=9 or complement_word)):
        raise ValueError("invalid ordered-quotient settings")
    leaf = _program(parent,linear,terms,version,order_strength)[0]
    if version==3:
        from sat_qubo.shared_inverse_leaf import complement_shared_leaf
        leaf = complement_shared_leaf(leaf,complement_word)
        leaf["ternary_successor"].update(order_strength=order_strength,complement_word=complement_word)
    return leaf


def _audit_gates(leaf,parent,gates,square,order_strength):
    """Recover the added quadratic independently from local truth tables."""
    delta = defaultdict(int)
    for a,b,z in gates:
        table = []
        for w in range(8):
            x,y,u = (w>>i&1 for i in range(3))
            table.append(0 if u==x*y else 3 if u and not x and not y else 1)
        for i in range(3):
            for w in range(8):
                if w>>i&1:
                    table[w] -= table[w^(1<<i)]
        for mask,k in enumerate(table):
            scope = tuple(v for i,v in enumerate((a,b,z)) if mask>>i&1)
            delta[scope] += k
    if square is not None:
        offset,row,_,_,order = square
        baseline = offset*offset
        one = {j:(offset+w)**2 for j,w in row.items()}
        delta[()] += baseline
        for j,k in one.items():
            delta[j,] += k-baseline
        for i,j in combinations(sorted(row),2):
            delta[i,j] += (offset+row[i]+row[j])**2-one[i]-one[j]+baseline
        for i,j in order:
            guard = (0,0,order_strength,0)  # zero unless q_i=0 and q_j=1
            delta[j,] += guard[2]-guard[0]
            delta[i,j] += guard[3]-guard[1]-guard[2]+guard[0]

    def coeffs(entry):
        c,h,q = _zero_auxiliary_terms(entry["coefficients"],entry["variables"])
        return {():c,**{(i,):v for i,v in enumerate(h)},**q}

    actual,old = coeffs(leaf),coeffs(parent)
    if any(actual.get(k,0)!=old.get(k,0)+delta[k] for k in actual.keys()|old.keys()|delta.keys()):
        raise ValueError("independent gate tables did not recover the new QUBO")


def verify(leaf,*,deadline=None):
    from sat_qubo.shared_inverse_leaf import residues, verify_shared_leaf

    meta = leaf["ternary_successor"]
    version = meta.get("version")
    fields = {"version","parent","linear","terms"}
    if version==3:
        fields |= {"order_strength","complement_word"}
    if set(meta)!=fields or type(version) is not int or version not in (1,2,3):
        raise ValueError("invalid ternary successor metadata")
    parent = meta["parent"]
    guard,gauge = meta.get("order_strength",9),meta.get("complement_word",0)
    ref = construct(parent,meta["linear"],meta["terms"],version=version,
                    order_strength=guard,complement_word=gauge)
    base,gates,highs,square = _program(parent,meta["linear"],meta["terms"],version,guard)
    for k in PARENT_FIELDS:
        x,y = ref[k],leaf[k]
        if isinstance(x,tuple):
            agree = isinstance(y,(list,tuple)) and all(type(v) is int for v in y) and tuple(y)==x
        else:
            agree = type(x) is type(y) and x==y
        if not agree:
            raise ValueError(f"ternary successor changed {k}")
    core = verify_shared_leaf(parent,deadline=deadline)
    _audit_gates(base,parent,gates,square,guard)
    width,m = leaf["variables"],leaf["modulus"]
    c,h,q = _zero_auxiliary_terms(leaf["coefficients"],width)
    edges = [(i,j,k) for (i,j),k in q.items() if k]
    coverage,zeros = {},[]
    for w in core["all_zero_words"]:
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("ternary successor verification unfinished")
        cut = len(gates) if square is None else square[3]
        for i,j,z in gates[:cut]:
            w |= ((w>>i&1)*(w>>j&1))<<z
        sites = () if square is None else square[2]
        for state in product((0,1),repeat=len(sites)):
            inner = w+sum(b<<j for b,j in zip(state,sites))
            if square is not None and square[0]+sum(k*(inner>>j&1) for j,k in square[1].items()):
                continue
            if square is not None and any((inner>>i&1)<(inner>>j&1) for i,j in square[4]):
                continue
            for i,j,z in gates[cut:]:
                inner |= ((inner>>i&1)*(inner>>j&1))<<z
            for row in product((0,1),repeat=len(highs)):
                word = (inner+sum(b<<j for b,j in zip(row,highs)))^gauge
                bits = tuple(word>>j&1 for j in range(width))
                x,y = residues(leaf,bits)
                if x*y%m!=1 or c+sum(a*b for a,b in zip(h,bits))+sum(k*bits[i]*bits[j] for i,j,k in edges):
                    raise ValueError("ternary successor introduced a false unit pair")
                coverage.setdefault((x,y),word)
                zeros.append(word)
                if len(zeros)>32_768:
                    raise ValueError("successor exceeded its bounded zero enumerator")
    if len(coverage)!=2*(m//3):
        raise ValueError("ternary successor missed an inverse")
    return dict(status="verified",proof_method=METHOD,integer_arithmetic=True,
                covered_cube_assignments=1<<width,explicit_parent_assignments=core["complete_cube_assignments"],
                independent_local_truth_table_rows=8*len(gates),invalid_semantic_gap_lower_bound=1,
                unit_pairs=len(coverage),all_zero_words=sorted(zeros),
                witnesses=sorted((x,y,w) for (x,y),w in coverage.items()))


def projected_left_decoder(leaf):
    meta = leaf["ternary_successor"]
    if leaf.get("verification",{}).get("proof_method")!=METHOD:
        raise ValueError("projection requires a verified ternary successor")
    parent,linear,terms = meta["parent"],meta["linear"],meta["terms"]
    version = meta["version"]
    guard,gauge = meta.get("order_strength",9),meta.get("complement_word",0)
    ref = construct(parent,linear,terms,version=version,order_strength=guard,complement_word=gauge)
    base,_,_,square = _program(parent,linear,terms,version,guard)
    if (leaf["modulus"]!=ref["modulus"] or leaf["left_offset"]!=ref["left_offset"]
            or tuple(leaf["left_weights"])!=ref["left_weights"]
            or tuple(leaf["coefficients"])!=ref["coefficients"]):
        raise ValueError("projection changed the verified successor left decoder")
    if square is None:
        return ref["left_offset"],ref["left_weights"]
    m = ref["modulus"]
    offset = base["left_offset"]-square[0]
    weights = [w-square[1].get(i,0) for i,w in enumerate(base["left_weights"])]
    for i,w in enumerate(weights):
        if gauge>>i&1:
            offset += w
            weights[i] = -w
    return offset%m,tuple(w%m for w in weights)
