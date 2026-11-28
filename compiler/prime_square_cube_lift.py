"""One more p-adic digit using pair features of an anchored prime square."""

from collections import defaultdict
from itertools import combinations, product
import time

import numpy as np

from compiler.anchored_prime_square import _program as anchored_program, verify as verify_square
from compiler.prime_square_parent_lift import PARENT_FIELDS, _particular
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector

METHOD = "integer_cross_digit_corrected_prime_cube"


def _program(square, deadline=None):
    if set(square)!=set(PARENT_FIELDS)|{"prime_square_parent"}:
        raise ValueError("a self-contained anchored square certificate is required")
    meta = square["prime_square_parent"]
    p = meta["parent"]["modulus"]
    if meta.get("version")!=2 or type(p) is not int or p not in (7,11,13):
        raise ValueError("unsupported parent for cross-digit prime cube")
    old_proof = verify_square(square,deadline=deadline)
    old_zeros = old_proof["all_zero_words"]
    _,_,banks = anchored_program(meta["parent"],meta["active_columns"],meta["anchor"],deadline)
    n,d = square["variables"],meta["parent"]["variables"]
    q0,m = p*p,p**3
    pairs = tuple((i,j) for a,b in combinations(banks,2) for i,j in zip(a,b))
    rows = np.array([(1,*(word>>i&1 for i in range(n))) for word in old_zeros],dtype=np.int64)
    l,r = (np.array([square[side+"_offset"],*square[side+"_weights"]],dtype=np.int64)
           for side in ("left","right"))
    X,Y = (rows@v % m for v in (l,r))
    if np.any((X*Y-1)%q0):
        raise ValueError("parent zero is not an inverse modulo p squared")
    design = np.column_stack((rows,*[rows[:,i+1]*rows[:,j+1] for i,j in pairs]))
    adj = _particular(np.column_stack(((Y%p)[:,None]*design,(X%p)[:,None]*design)),(1-X*Y)//q0,p)
    width = design.shape[1]
    left = [*map(int,l),*([0]*len(pairs))]
    right = [*map(int,r),*([0]*len(pairs))]
    left = [(v+q0*int(a))%m for v,a in zip(left,adj[:width])]
    right = [(v+q0*int(a))%m for v,a in zip(right,adj[width:])]
    # Any product unused by both exact readouts can be omitted along
    # with its independent AND penalty.
    kept = [j for j in range(len(pairs)) if left[n+1+j] or right[n+1+j]]
    live_columns = [*range(n+1),*(n+1+j for j in kept)]
    pairs = tuple(pairs[j] for j in kept)
    left,right = ([values[j] for j in live_columns] for values in (left,right))
    design = design[:,live_columns]
    if np.any((design@left)*(design@right)%m!=1):
        raise AssertionError("cross-digit correction did not replay")

    off,h,old_pairs = _zero_auxiliary_terms(square["coefficients"],n)
    edges = defaultdict(int,old_pairs)
    for i,j in pairs:
        out = len(h)
        h.append(3)
        edges[i,j] += 1
        edges[i,out] -= 2
        edges[j,out] -= 2

    # Reuse the *actual* weight-one bank penalty at each new digit,
    # with its old shared controls and without an explicit selector.
    source = banks[0]
    if any(v%p for k in source for v in (l[k+1],r[k+1])):
        raise ValueError("first-bank labels are not divisible by p")
    template = [(i,j,c) for (i,j),c in old_pairs.items() if c and (i in source or j in source)]
    if any(not ((i<d or i in source) and (j<d or j in source)) for i,j,c in template):
        raise ValueError("unexpected coupling changes the anchored bank boundary")
    high = []
    rem,total = p-1,0
    while rem:
        weight = min(total+1,rem)
        mapped = dict(zip(source,range(len(h),len(h)+len(source))))
        h.extend(h[i] for i in source)
        for i,j,c in template:
            a,b = mapped.get(i,i),mapped.get(j,j)
            edges[min(a,b),max(a,b)] += c
        left.extend(p*weight*int(l[i+1])%m for i in source)
        right.extend(p*weight*int(r[i+1])%m for i in source)
        high.append(tuple(mapped.values()))
        rem -= weight
        total += weight
    lw,rw = tuple(left[1:]),tuple(right[1:])
    if any(not x and not y for x,y in zip(lw,rw)):
        raise ValueError("cube correction created an unlabelled state")
    out = dict(modulus=m,target=1,variables=len(h),source_variables=len(h),
               auxiliary_bits=0,left_offset=left[0],right_offset=right[0],left_weights=lw,right_weights=rw,
               coefficients=tuple(_zero_auxiliary_vector(off,h,edges)),
               construction_type=METHOD,interface="two_overlapping_linear_residue_decoders",
               legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
               odd_prime_cube=dict(version=2,prime=p,square_parent=square))
    return out,old_zeros,pairs,high


def construct(square):
    return _program({k:square[k] for k in (*PARENT_FIELDS,"prime_square_parent")})[0]


def affine_relabel_obstruction(parent, prime, word, first_mask, second_mask):
    """An exact rectangle witness against affine relabeling by one more digit.

    The chosen coordinate additions have disjoint support. Modulo p^(e+1),
    lift corrections modulo p^e times differences divisible by p vanish.
    Thus the product's mixed term is fixed by the parent residue labels.
    """
    from sat_qubo.shared_inverse_leaf import residues, verify_shared_leaf_certificate

    q,n = parent["modulus"],parent["variables"]
    if (type(prime) is not int or prime<3 or q%prime or
            any(type(x) is not int or not 0<=x<1<<n for x in (word,first_mask,second_mask))
            or not first_mask or not second_mask or first_mask&second_mask
            or word&(first_mask|second_mask)):
        raise ValueError("expected disjoint Boolean additions on an odd prime-power parent")
    valid = set(verify_shared_leaf_certificate(parent)["all_zero_words"])
    w = (word,word|first_mask,word|second_mask,word|first_mask|second_mask)
    if not set(w)<=valid:
        raise ValueError("rectangle includes a nonzero-energy assignment")
    z = [residues(parent,[v>>i&1 for i in range(n)]) for v in w]
    a,b = (z[1][i]-z[0][i] for i in (0,1))
    c,d = (z[2][i]-z[0][i] for i in (0,1))
    if any(v%prime for v in (a,b,c,d)):
        raise ValueError("both label differences must be divisible by the base prime")
    obstruction = (a*d+c*b)%(q*prime)
    if not obstruction:
        raise ValueError("this rectangle gives no obstruction")
    return dict(root_words=w,residues=z,prime=prime,parent_modulus=q,target_modulus=q*prime,
                label_differences=((a,b),(c,d)),mixed_product_residue=obstruction)


def verify(leaf, *, deadline=None):
    from sat_qubo.shared_inverse_leaf import residues

    proof = leaf["odd_prime_cube"]
    if (set(proof)!={"version","prime","square_parent"} or type(proof["version"]) is not int
            or proof["version"]!=2 or type(proof["prime"]) is not int):
        raise ValueError("invalid cross-digit cube proof")
    parent = proof["square_parent"]
    ref,old,products,high = _program(parent,deadline)
    if proof["prime"]!=ref["odd_prime_cube"]["prime"]:
        raise ValueError("changed cross-digit prime")
    for k in PARENT_FIELDS:
        a,b = ref[k],leaf[k]
        if isinstance(a,tuple):
            same = isinstance(b,(list,tuple)) and all(type(i) is int for i in b) and tuple(b)==a
        else:
            same = type(b) is int and b==a
        if not same:
            raise ValueError(f"changed cross-digit cube field: {k}")
    m,p,n = leaf["modulus"],proof["prime"],leaf["variables"]
    meta = parent["prime_square_parent"]
    off,h,qq = _zero_auxiliary_terms(leaf["coefficients"],n)
    edges = [(i,j,w) for (i,j),w in qq.items() if w]
    words,seen = [],{}
    for w in old:
        z = w+sum((w>>i&1)*(w>>j&1)<<(parent["variables"]+k)
                  for k,(i,j) in enumerate(products))
        mask = meta["anchor"]^sum((w>>i&1)<<k for k,i in enumerate(meta["active_columns"]))
        v = [sum((mask>>j&1)<<i for j,i in enumerate(bank)) for bank in high]
        for ds in product((0,1),repeat=len(high)):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError("cross-digit cube zero replay unfinished")
            code = z+sum(t*w for t,w in zip(ds,v))
            bs = [code>>i&1 for i in range(n)]
            x,y = residues(leaf,bs)
            e = off+sum(a*b for a,b in zip(h,bs))+sum(c*bs[i]*bs[j] for i,j,c in edges)
            if x*y%m!=1 or e:
                raise ValueError("invalid cross-digit cube zero")
            words.append(code)
            seen.setdefault((x,y),code)
    if len(seen)!=p*p*(p-1):
        raise ValueError("cross-digit cube failed unit coverage")
    return dict(status="verified",proof_method=METHOD,all_zero_words=sorted(words),
                unit_pairs=len(seen),witnesses=sorted((x,y,w) for (x,y),w in seen.items()),
                invalid_semantic_gap_lower_bound=1,integer_arithmetic=True)
