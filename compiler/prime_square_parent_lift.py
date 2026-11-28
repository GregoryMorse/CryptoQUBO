"""Reuse a finite signed inverse chart in a projective prime-square lift."""

from collections import defaultdict
from itertools import combinations, product
import time

import numpy as np

from compiler.modular_boolean_dictionary import nullspace_mod_prime, rref_mod_prime
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


PARENT_FIELDS = ("modulus", "target", "variables", "auxiliary_bits", "left_offset",
                 "right_offset", "left_weights", "right_weights", "coefficients")
METHOD = "integer_exposed_parent_projective_lift"


def _particular(matrix, rhs, p):
    n = matrix.shape[1]
    reduced, pivots = rref_mod_prime(np.column_stack((matrix,rhs)),p)
    if n in pivots:
        raise ValueError("no affine divisibility correction on this chart")
    out = np.zeros(n,dtype=np.int64)
    out[pivots] = reduced[:len(pivots),-1]
    return out


def _projective(sub, x, y, p):
    ker = nullspace_mod_prime(np.column_stack((-y[:,None]*sub,x[:,None]*sub)),p)
    return _nonzero_direction(sub,ker,p)


def _nonzero_direction(sub, ker, p):
    k = sub.shape[1]
    values = (sub @ ker[:,:k].T) % p
    if not ker.shape[0] or np.any(~values.any(axis=1)):
        return None
    # Each affine constraint A(root)!=0 is handled when its last
    # nonzero coordinate is assigned; there are fewer than p rows.
    choose = np.zeros(len(ker),dtype=np.int64)
    last = [int(np.flatnonzero(row)[-1]) for row in values]
    for j in range(len(ker)):
        forbidden = {int(-row[:j]@choose[:j])*pow(int(row[j]),-1,p) % p
                     for row,last_j in zip(values,last) if j==last_j}
        choose[j] = next(v for v in range(p) if v not in forbidden)
    return (choose @ ker) % p


def _lift_root_labels(p, rows, l, r, x, y):
    m = p*p
    X,Y = (rows @ v % m for v in (l,r))
    adjustment = _particular(np.column_stack((y[:,None]*rows,x[:,None]*rows)),
                             (1-X*Y)//p,p)
    l = (l+p*adjustment[:len(l)]) % m
    r = (r+p*adjustment[len(l):]) % m
    if np.any((rows@l)*(rows@r) % m != 1):
        raise AssertionError("field correction did not lift every inverse root")
    return l,r


def _parent_chart(parent, deadline):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf

    if set(parent) != set(PARENT_FIELDS):
        raise ValueError("a self-contained parent leaf is required")
    p, d = parent["modulus"], parent["variables"]
    if type(p) is not int or not 3<=p<=127 or type(d) is not int or not 1<=d<=13:
        raise ValueError("small prime and parent width required for exact replay")
    if parent["auxiliary_bits"] != 0 or not all(type(v) is int for v in parent["coefficients"]):
        raise ValueError("integer no-hidden parent required")
    z = verify_shared_leaf(parent,deadline=deadline)["all_zero_words"]
    if len(z) != p-1:
        raise ValueError("one verified zero word per parent inverse pair required")
    rows = np.array([(1,*(w>>i&1 for i in range(d))) for w in z],dtype=np.int64)
    l,r = (np.array([parent[side+"_offset"],*parent[side+"_weights"]])
           for side in ("left","right"))
    x,y = rows@l % p, rows@r % p
    return p,d,z,rows,l,r,x,y


def _program(parent, active, deadline=None):
    p,d,zeros,rows,l,r,x,y = _parent_chart(parent,deadline)
    if active is None:
        for support in (a for k in range(d+1) for a in combinations(range(d),k)):
            projective = _projective(rows[:,[0,*(j+1 for j in support)]],x,y,p)
            if projective is not None:
                active = support
                break
        else:
            raise ValueError("no projective direction covers every root")
    else:
        if not isinstance(active,(list,tuple)) or any(type(j) is not int for j in active):
            raise ValueError("invalid recorded active columns")
        active = tuple(active)
        if tuple(sorted(set(active))) != active or any(not 0<=j<d for j in active):
            raise ValueError("invalid recorded active columns")
        projective = _projective(rows[:,[0,*(j+1 for j in active)]],x,y,p)
    if projective is None:
        raise ValueError("selected controls fail the projective criterion")
    m = p*p
    l,r = _lift_root_labels(p,rows,l,r,x,y)
    k = len(active)+1
    A,B = projective[:k],projective[k:]
    D = rows[:,[0,*(j+1 for j in active)]]
    if np.any(D@A % p == 0) or np.any((x*(D@B)-y*(D@A)) % p):
        raise AssertionError("projective direction did not replay")
    # Center U. Use standard binary through p-1 with an overlapping top digit.
    dleft, dright = list(map(int,l)), list(map(int,r))
    shift = (p-1)//2
    for j,a,b in zip((0,*(i+1 for i in active)),A,B):
        dleft[j] -= p*int(a)*shift
        dright[j] += p*int(b)*shift
    constant, linear, edges = _zero_auxiliary_terms(parent["coefficients"],d)
    q = defaultdict(int,edges)
    gates, free = [], []
    rem, total = p-1, 0
    while rem:
        w = min(total+1,rem)
        t = len(linear)
        linear.append(0)
        dleft.append(p*int(A[0])*w)
        dright.append(-p*int(B[0])*w)
        free.append(t)
        for j,a,b in zip(active,A[1:],B[1:]):
            if not (a or b):
                continue
            u = len(linear)
            linear.append(3)
            q[j,t] += 1
            q[j,u] -= 2
            q[t,u] -= 2
            dleft.append(p*int(a)*w)
            dright.append(-p*int(b)*w)
            gates.append((j,t,u))
        rem -= w
        total += w
    lw,rw = (tuple(v%m for v in out[1:]) for out in (dleft,dright))
    if any(not a and not b for a,b in zip(lw,rw)):
        raise ValueError("projective lift has an unlabelled physical bit")
    leaf = dict(modulus=m,target=1,variables=len(linear),source_variables=len(linear),
                auxiliary_bits=0,left_offset=dleft[0]%m,right_offset=dright[0]%m,
                left_weights=lw,right_weights=rw,
                coefficients=tuple(_zero_auxiliary_vector(constant,linear,q)),
                construction_type=METHOD,interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
                prime_square_parent=dict(version=1,parent=parent,active_columns=active))
    return leaf,zeros,free,gates


def construct(parent, active=None):
    """Find a projective direction by exact field algebra, not QUBO synthesis."""
    data = {k:parent[k] for k in PARENT_FIELDS}
    return _program(data,active)[0]


def verify(leaf, *, deadline=None):
    """A fresh parent cube and the canonical AND DAG prove global validity."""
    from sat_qubo.shared_inverse_leaf import residues

    data = leaf["prime_square_parent"]
    if data.get("version") in (6,7):
        from compiler.signed_projective_square import verify as verify_signed
        return verify_signed(leaf,deadline=deadline)
    if data.get("version")==5:
        from compiler.projective_transition_square import verify as verify_transition
        return verify_transition(leaf,deadline=deadline)
    if data.get("version") in (2,3,4):
        from compiler.anchored_prime_square import verify as verify_anchored
        return verify_anchored(leaf,deadline=deadline)
    if set(data) != {"version","parent","active_columns"} or type(data["version"]) is not int or data["version"]!=1:
        raise ValueError("invalid projective parent proof")
    ref,anchors,digits,gates = _program(data["parent"],data["active_columns"],deadline)
    for field in PARENT_FIELDS:
        r = ref[field]
        v = leaf[field]
        if isinstance(r,tuple):
            same = isinstance(v,(tuple,list)) and all(type(z) is int for z in v) and r==tuple(v)
        else:
            same = type(v) is int and v==r
        if not same:
            raise ValueError(f"changed projective square field: {field}")
    n,m,p = leaf["variables"],leaf["modulus"],data["parent"]["modulus"]
    d = data["parent"]["variables"]
    words,seen = [],{}
    constant, linear, edges = _zero_auxiliary_terms(leaf["coefficients"],n)
    edges = [(i,j,v) for (i,j),v in edges.items() if v]
    for a,bs in product(anchors,product((0,1),repeat=len(digits))):
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("projective square replay unfinished")
        b = [a>>i&1 for i in range(d)] + [0]*(n-d)
        for i,v in zip(digits,bs):
            b[i] = v
        for i,j,k in gates:
            b[k] = b[i]&b[j]
        code = sum(v<<i for i,v in enumerate(b))
        x,y = residues(leaf,b)
        if x*y%m!=1 or constant+sum(v*w for v,w in zip(linear,b))+sum(v*b[i]*b[j] for i,j,v in edges):
            raise ValueError("invalid projective square zero word")
        seen.setdefault((x,y),code)
        words.append(code)
    if len(seen)!=p*(p-1):
        raise ValueError("projective square did not cover every unit pair")
    return dict(status="verified",proof_method=METHOD,unit_pairs=len(seen),
                all_zero_words=sorted(words),witnesses=sorted((x,y,w) for (x,y),w in seen.items()),
                integer_arithmetic=True,invalid_semantic_gap_lower_bound=1)
