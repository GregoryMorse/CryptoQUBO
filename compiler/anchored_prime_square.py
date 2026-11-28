"""Selector-free prime-square projective lifts from a Boolean zero anchor."""

from collections import defaultdict
from itertools import combinations, product
import time

import numpy as np

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import (
    PARENT_FIELDS, _lift_root_labels, _nonzero_direction, _parent_chart,
)
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


METHOD = "integer_anchored_projective_prime_square"


def _directions(sub, x, y, p, anchors, *, require_full_support=True):
    k = sub.shape[1]
    base = nullspace_mod_prime(np.column_stack((-y[:,None]*sub,x[:,None]*sub)),p)
    if not base.shape[0] or not np.all((sub@base[:,:k].T % p).any(axis=1)):
        return
    for anchor in anchors:
        a = np.array([1,*(anchor>>i&1 for i in range(k-1))])
        meet = nullspace_mod_prime(np.stack((base[:,:k]@a,base[:,k:]@a)),p)
        row = _nonzero_direction(sub,meet@base % p,p)
        if row is not None and (not require_full_support or all(a or b for a,b in zip(row[1:k],row[k+1:]))):
            yield anchor,row


def _connected(mask, edges):
    low = mask & -mask
    seen = low
    while True:
        reach = seen
        for i,j in edges:
            pair = (1<<i)|(1<<j)
            if mask&pair==pair and seen&pair:
                reach |= pair
        if reach==seen:
            return seen==mask
        seen = reach


def _graph(s, masks):
    all_edges = list(combinations(range(s),2))
    # Inclusion-minimal, not a claim of globally minimum degree or nnz.
    keep = all_edges[:]
    for e in reversed(all_edges):
        rest = [v for v in keep if v!=e]
        if all(_connected(mask,rest) for mask in masks):
            keep = rest
    return tuple(keep)


def _strong(mask, arcs):
    """Check forward and backward reachability inside an active bank mask."""
    for edges in (arcs, tuple((j,i) for i,j in arcs)):
        seen=mask & -mask
        while True:
            new=seen
            for i,j in edges:
                if seen>>i&1 and mask>>j&1:
                    new |= 1<<j
            if new==seen:
                break
            seen=new
        if seen!=mask:
            return False
    return True


def _literal_bank(coefficients,s,masks,anchor):
    """Check a direct small bank without relying on a graph representation."""
    if (not isinstance(coefficients,(list,tuple)) or any(type(a) is not int or abs(a)>1024 for a in coefficients)):
        raise ValueError('a bounded integer bank polynomial is required')
    c,h,q=_zero_auxiliary_terms(coefficients,2*s)
    if c or any(h[:s]) or any(v for (i,j),v in q.items() if j<s):
        raise ValueError('literal bank must vanish identically on the zero output')
    words=np.arange(1<<(2*s),dtype=np.int64)
    bits=(words[:,None]>>np.arange(2*s))&1
    E=bits@h
    for (i,j),v in q.items():
        if v:
            E+=v*bits[:,i]*bits[:,j]
    if E.min()<0:
        raise ValueError('literal bank has a negative state')
    for mask in masks:
        u=mask^anchor
        for z in range(1<<s):
            if (E[u|(z<<s)]==0)!=(z in (0,mask)):
                raise ValueError('literal bank changed the allowed outputs')
    return h[s:],q


def _program(parent, active=None, anchor=None, deadline=None, *, max_bank_width=8,
             directed_arcs=None, bank_coefficients=None):
    p,d,zeros,rows,l,r,x,y = _parent_chart(parent,deadline)
    if type(max_bank_width) is not int or not 1<=max_bank_width<=8:
        raise ValueError("bank-width search bound must be between one and eight")
    if active is None:
        if anchor is not None:
            raise ValueError("an anchor without its support has no meaning")
        supports = (a for s in range(1,min(d,max_bank_width)+1) for a in combinations(range(d),s))
    else:
        if (not isinstance(active,(list,tuple)) or not 1<=len(active)<=8
                or any(type(j) is not int or not 0<=j<d for j in active)
                or tuple(active)!=tuple(sorted(set(active)))):
            raise ValueError("invalid anchored support")
        if anchor is not None and (type(anchor) is not int or not 0<=anchor<1<<len(active)):
            raise ValueError("invalid Boolean zero anchor")
        supports = (tuple(active),)
    for cols in supports:
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("anchored projective support search unfinished")
        sub = rows[:,[0,*(i+1 for i in cols)]]
        candidates = _directions(sub,x,y,p,range(1<<len(cols)) if anchor is None else (anchor,))
        choice = next(candidates,None)
        if choice is not None:
            anchor,row = choice
            break
    else:
        raise ValueError("no nonvanishing anchored projective direction in this support menu")

    s,m,half = len(cols),p*p,(p-1)//2
    A,B = row[:s+1],row[s+1:]
    native_anchor = np.array([1,*(anchor>>j&1 for j in range(s))])
    if (native_anchor@A % p or native_anchor@B % p
            or np.any(sub@A % p == 0) or np.any((x*(sub@B)-y*(sub@A))%p)):
        raise AssertionError("bad anchored projective identity")
    l,r = _lift_root_labels(p,rows,l,r,x,y)
    left,right = list(map(int,l)),list(map(int,r))
    for j,a,b in zip((0,*(i+1 for i in cols)),A,B):
        left[j] -= p*half*int(a)
        right[j] += p*half*int(b)

    masks = {anchor^sum(int(b)<<i for i,b in enumerate(z[1:])) for z in sub}
    if 0 in masks:
        raise AssertionError("the zero anchor must lie outside the valid projective frame")
    if bank_coefficients is not None:
        if directed_arcs is not None:
            raise ValueError('only one bank representation is allowed')
        literal_h,literal_q=_literal_bank(bank_coefficients,s,masks,anchor)
        arcs=()
    elif directed_arcs is None:
        graph = _graph(s,masks)
        arcs = tuple(sorted(a for i,j in graph for a in ((i,j),(j,i))))
    else:
        if (not isinstance(directed_arcs,(tuple,list))
                or any(not isinstance(a,(tuple,list)) or len(a)!=2
                       or any(type(i) is not int or not 0<=i<s for i in a) or a[0]==a[1]
                       for a in directed_arcs)):
            raise ValueError('invalid directed bank arc')
        arcs=tuple(map(tuple,directed_arcs))
        if arcs!=tuple(sorted(set(arcs))) or not all(_strong(mask,arcs) for mask in masks):
            raise ValueError('directed bank arcs do not strongly connect every active mask')
    indegrees = [sum(j==k for _,j in arcs) for k in range(s)]
    constant,linear,old = _zero_auxiliary_terms(parent["coefficients"],d)
    edges = defaultdict(int,old)
    banks = []
    rem,total = p-1,0
    while rem:
        w = min(rem,total+1)
        start = len(linear)
        banks.append(tuple(range(start,start+s)))
        for k,i in enumerate(cols):
            c = anchor>>k&1
            orientation = 1-2*c
            strength = 1+indegrees[k]
            out = start+k
            # strength * w_k * (1-u_k), with u_k = r_i XOR c.
            linear.append(strength*(1-c) if bank_coefficients is None else literal_h[k])
            if bank_coefficients is None:
                edges[i,out] -= strength*orientation
            left.append(p*w*orientation*int(A[k+1]))
            right.append(-p*w*orientation*int(B[k+1]))
        for i,j in arcs:
            wi,wj = start+i,start+j
            # Together with one target guard the arc is
            # w_i*u_j - w_i*w_j + w_j*(1-u_j), which is nonnegative.
            c = anchor>>j&1
            linear[wi] += c
            edges[cols[j],wi] += 1-2*c
            edges[min(wi,wj),max(wi,wj)] -= 1
        if bank_coefficients is not None:
            ports=(*cols,*banks[-1])
            for (i,j),v in literal_q.items():
                if v:
                    edges[ports[i],ports[j]] += v
        rem -= w
        total += w
    lw,rw = (tuple(w%m for w in vec[1:]) for vec in (left,right))
    if any(not a and not b for a,b in zip(lw,rw)):
        raise ValueError("anchored lift has an unlabelled physical bit")
    n = len(linear)
    leaf = dict(modulus=m,target=1,variables=n,source_variables=n,auxiliary_bits=0,
                left_offset=left[0]%m,right_offset=right[0]%m,left_weights=lw,right_weights=rw,
                coefficients=tuple(_zero_auxiliary_vector(constant,linear,edges)),
                construction_type=METHOD,interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
                prime_square_parent=dict(version=2,parent=parent,active_columns=cols,anchor=anchor))
    if directed_arcs is not None:
        leaf['prime_square_parent'].update(version=3,directed_arcs=arcs)
    if bank_coefficients is not None:
        leaf['prime_square_parent'].update(version=4,bank_coefficients=tuple(bank_coefficients))
    return leaf,zeros,banks


def construct(parent, active=None, anchor=None, *, max_bank_width=8, directed_arcs=None,
              bank_coefficients=None):
    """Eliminate one explicit selector per high bit when both rows have a Boolean zero."""
    return _program({k:parent[k] for k in PARENT_FIELDS},active,anchor,
                    max_bank_width=max_bank_width,directed_arcs=directed_arcs,
                    bank_coefficients=bank_coefficients)[0]


def verify(leaf, *, deadline=None):
    """Replay the parent, nonnegative graph cells, and every permitted zero."""
    from sat_qubo.shared_inverse_leaf import residues

    data = leaf["prime_square_parent"]
    required={"version","parent","active_columns","anchor"}
    if data.get('version')==3:
        required.add('directed_arcs')
    if data.get('version')==4:
        required.add('bank_coefficients')
    if (set(data)!=required or type(data["version"]) is not int or data["version"] not in (2,3,4) or
            (data['version']==3 and data['directed_arcs'] is None) or
            (data['version']==4 and data['bank_coefficients'] is None) or
            data["active_columns"] is None or data["anchor"] is None):
        raise ValueError("invalid anchored prime-square proof")
    ref,zeros,banks = _program(data["parent"],data["active_columns"],data["anchor"],deadline,
                              directed_arcs=data.get('directed_arcs'),bank_coefficients=data.get('bank_coefficients'))
    for key in PARENT_FIELDS:
        a,b = ref[key],leaf[key]
        if isinstance(a,tuple):
            same = isinstance(b,(list,tuple)) and all(type(v) is int for v in b) and a==tuple(b)
        else:
            same = type(b) is int and a==b
        if not same:
            raise ValueError(f"changed anchored field: {key}")
    p,n,m = data["parent"]["modulus"],leaf["variables"],leaf["modulus"]
    active,anchor = data["active_columns"],data["anchor"]
    off,h,q = _zero_auxiliary_terms(leaf["coefficients"],n)
    q = [(i,j,v) for (i,j),v in q.items() if v]
    words,seen = [],{}
    for word in zeros:
        mask = anchor^sum((word>>b&1)<<i for i,b in enumerate(active))
        shift = [sum((mask>>i&1)<<q for i,q in enumerate(bank)) for bank in banks]
        for digits in product((0,1),repeat=len(banks)):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError("anchored prime-square replay unfinished")
            code = word+sum(b*v for b,v in zip(digits,shift))
            b = [code>>i&1 for i in range(n)]
            x,y = residues(leaf,b)
            if x*y%m!=1 or off+sum(v*w for v,w in zip(b,h))+sum(v*b[i]*b[j] for i,j,v in q):
                raise ValueError("invalid anchored prime-square zero")
            seen.setdefault((x,y),code)
            words.append(code)
    if len(seen)!=p*(p-1):
        raise ValueError("missing prime-square inverse pair")
    return dict(status="verified",proof_method=METHOD,all_zero_words=sorted(words),
                integer_arithmetic=True,invalid_semantic_gap_lower_bound=1,
                unit_pairs=len(seen),witnesses=sorted((x,y,w) for (x,y),w in seen.items()))
