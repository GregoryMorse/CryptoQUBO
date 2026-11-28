"""Complete an anchored half-root prime-square lift by global complementation."""

from collections import defaultdict
from itertools import product
from math import isqrt
import time

import numpy as np

from compiler.anchored_prime_square import _graph
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, residues, restrict_coefficients


METHOD = 'integer_signed_section_prime_square'


def _half_chart(parent, sign, deadline=None):
    p,d,words,rows,left,right,x,y = _parent_chart(parent,deadline)
    if any(p%i==0 for i in range(2,isqrt(p)+1)):
        raise ValueError('an odd prime parent is required')
    if type(sign) is not int or not 0<=sign<d:
        raise ValueError('invalid root sign axis')
    lookup = {w:(int(a),int(b)) for w,a,b in zip(words,x,y,strict=True)}
    if any(lookup.get(w^((1<<d)-1))!=((-a)%p,(-b)%p) for w,(a,b) in lookup.items()):
        raise ValueError('parent lacks signed complement symmetry')
    kept = tuple(i for i in range(d) if i!=sign)
    take = rows[:,sign+1]==0
    only = rows[take]
    cols = (0,*(i+1 for i in kept))
    l,r = _lift_root_labels(p,only[:,cols],left[list(cols)],right[list(cols)],x[take],y[take])
    perm = {j:i for i,j in enumerate(kept)}
    fixed = tuple((None,0,0) if j==sign else (perm[j],0,1) for j in range(d))
    q = restrict_coefficients(parent['coefficients'],fixed,d-1)
    return p,d,only,x[take],y[take],list(map(int,l)),list(map(int,r)),perm,q


def _explicit_chart(parent, selected, coefficients, deadline=None):
    """Keep the whole parent frame, but use a checked quadratic section."""
    p,d,words,rows,left,right,x,y = _parent_chart(parent,deadline)
    if any(p%i==0 for i in range(2,isqrt(p)+1)):
        raise ValueError('an odd prime parent is required')
    if (not isinstance(selected,(tuple,list)) or len(selected)!=(p-1)//2
            or any(type(w) is not int or not 0<=w<1<<d for w in selected)
            or tuple(selected)!=tuple(sorted(set(selected)))):
        raise ValueError('invalid signed section words')
    q = coefficients
    if not isinstance(q,(tuple,list)) or any(type(v) is not int or abs(v)>4096 for v in q):
        raise ValueError('bounded integer section polynomial required')
    # Evaluate every root assignment. No trust in separator-search status.
    c,h,pairs = _zero_auxiliary_terms(q,d)
    values = np.arange(1<<d,dtype=np.int64)
    bits = (values[:,None]>>np.arange(d))&1
    E = c+bits@h
    for (i,j),v in pairs.items():
        if v:
            E += v*bits[:,i]*bits[:,j]
    if int(E.min())!=0 or tuple(values[E==0])!=tuple(selected):
        raise ValueError('explicit section does not have the recorded exact zero set')
    inverse = {w:(int(a),int(b)) for w,a,b in zip(words,x,y,strict=True)}
    lookup = set(selected)
    mask = (1<<d)-1
    if lookup-set(inverse) or any(inverse.get(w^mask)!=((-a)%p,(-b)%p)
                                   or (w in lookup)==((w^mask) in lookup)
                                   for w,(a,b) in inverse.items()):
        raise ValueError('explicit section does not cut every signed root pair')
    take = np.array([w in lookup for w in words])
    r = rows[take]
    l,rweights = _lift_root_labels(p,r,left,right,x[take],y[take])
    return p,d+1,r,x[take],y[take],list(map(int,l)),list(map(int,rweights)),dict(enumerate(range(d))),q


def _attach_complement_sign(q, n, sign):
    """At sign=0 replay Q(x); at sign=1 replay Q(1-x). No cubic term."""
    c,h,edges = _zero_auxiliary_terms(q,n)
    shift = [-2*v for v in h]
    for (i,j),v in edges.items():
        shift[i]-=v
        shift[j]-=v
    ids = tuple(i+(i>=sign) for i in range(n))
    pairs = {(ids[i],ids[j]):v for (i,j),v in edges.items() if v}
    pairs.update({tuple(sorted((sign,ids[i]))):v for i,v in enumerate(shift) if v})
    h.insert(sign,sum(h)+sum(edges.values()))
    return _zero_auxiliary_vector(c,h,pairs)


def _program(parent, half, sign, active, anchor, direction):
    p,d,original,x,y,l,r,perm,base = half
    if (not isinstance(active,(list,tuple)) or not 1<=len(active)<=8
            or any(type(i) is not int or i not in perm for i in active)
            or tuple(active)!=tuple(sorted(set(active)))):
        raise ValueError('invalid signed bank support')
    active = tuple(active)
    s = len(active)
    if type(anchor) is not int or not 0<=anchor<1<<s:
        raise ValueError('invalid signed bank anchor')
    if (not isinstance(direction,(list,tuple)) or len(direction)!=2*(s+1)
            or any(type(v) is not int or not 0<=v<p for v in direction)):
        raise ValueError('invalid signed bank projective row')
    A,B = direction[:s+1],direction[s+1:]
    D = original[:,[0,*(i+1 for i in active)]]
    abits = tuple(anchor>>i&1 for i in range(s))
    a = np.asarray((1,*abits))
    if (a@A%p or a@B%p or np.any(D@A%p==0) or np.any((x*(D@B)-y*(D@A))%p)):
        raise ValueError('failed half-root projective identity')
    if any(not u and not v for u,v in zip(A[1:],B[1:])):
        raise ValueError('an unlabelled projective port is not allowed')

    controls = tuple(perm[j] for j in active)
    masks = [anchor^sum(int(v)<<i for i,v in enumerate(row[1:])) for row in D]
    if 0 in masks:
        raise ValueError('anchor is a valid half root')
    graph = _graph(s,set(masks))
    deg = [sum(i in edge for edge in graph) for i in range(s)]
    c,h,pairs = _zero_auxiliary_terms(base,d-1)
    pairs = defaultdict(int,pairs)
    left,right = l[:],r[:]
    center = (p-1)//2
    for i,u,v in zip((0,*(j+1 for j in controls)),A,B,strict=True):
        left[i]-=p*center*u
        right[i]+=p*center*v

    rem,total,banks = p-1,0,[]
    while rem:
        w = min(rem,total+1)
        start = len(h)
        banks.append(start+1)  # the sign coordinate is inserted before the banks
        for k,(j,b) in enumerate(zip(controls,abits,strict=True)):
            e = 1-2*b
            h.append((1+deg[k])*(1-b))
            pairs[j,start+k]-=(1+deg[k])*e
            left.append(p*w*e*A[k+1])
            right.append(-p*w*e*B[k+1])
        for i,j in graph:
            # Sum both directed implications. On a valid root all nonzero
            # active bank ports must choose the same state; each cell >= 0.
            h[start+i]+=abits[j]
            h[start+j]+=abits[i]
            pairs[controls[j],start+i]+=1-2*abits[j]
            pairs[controls[i],start+j]+=1-2*abits[i]
            pairs[start+i,start+j]-=2
        rem-=w
        total+=w

    sign_pos, m = d-1,p*p
    q = _attach_complement_sign(_zero_auxiliary_vector(c,h,pairs),len(h),sign_pos)
    for side in (left,right):
        # Affine extension makes D(1-x,1) = -D(x,0) modulo p^2.
        side.insert(sign_pos+1,-2*side[0]-sum(side[1:]))
    L,R = tuple(v%m for v in left[1:]),tuple(v%m for v in right[1:])
    if any(not a and not b for a,b in zip(L,R,strict=True)):
        raise ValueError('signed lift has an unlabelled physical bit')
    n = len(L)
    proof = dict(version=6,parent=parent,sign=sign,active_columns=active,anchor=anchor,
                 projective_row=tuple(direction),gauge_word=0)
    leaf = dict(modulus=m,target=1,variables=n,source_variables=n,auxiliary_bits=0,
                left_offset=left[0]%m,right_offset=right[0]%m,left_weights=L,right_weights=R,
                coefficients=tuple(q),prime_square_parent=proof,construction_type=METHOD,
                interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
                uniform_linear_recurrence_proved=False)
    roots = [sum(int(row[j+1])<<k for j,k in perm.items()) for row in original]
    all_mask = (1<<n)-1
    words = []
    for root,mask in zip(roots,masks,strict=True):
        for digits in product((0,1),repeat=len(banks)):
            word = root+sum((mask<<j) for j,b in zip(banks,digits,strict=True) if b)
            words.extend((word,word^all_mask))
    return leaf,words


def _gauge(leaf, words, word):
    if type(word) is not int or word not in words:
        raise ValueError('signed-bank gauge must be an exact zero word')
    leaf = complement_shared_leaf(leaf,word) if word else leaf
    leaf['prime_square_parent'] = dict(leaf['prime_square_parent'],gauge_word=word)
    return leaf,sorted(w^word for w in words)


def construct(parent, sign, active_columns, anchor, projective_row, *, gauge_word=None):
    """Replay one finite-field direction and choose the supplied zero gauge."""
    parent = {k:parent[k] for k in PARENT_FIELDS}
    leaf,words = _program(parent,_half_chart(parent,sign),sign,active_columns,anchor,projective_row)
    return _gauge(leaf,words,min(words) if gauge_word is None else gauge_word)[0]


def _explicit_program(parent, selected, root_q, active, anchor, direction, deadline=None):
    half = _explicit_chart(parent,selected,root_q,deadline)
    raw,words = _program(parent,half,half[1]-1,active,anchor,direction)
    proof = raw['prime_square_parent']
    del proof['sign']
    proof.update(version=7,selected_words=tuple(selected),root_coefficients=tuple(root_q))
    return raw,words


def construct_explicit(parent, selected, root_q, active, anchor, direction, *, gauge_word=None):
    """Compile a checked non-coordinate section with one additional sign port."""
    parent = {k:parent[k] for k in PARENT_FIELDS}
    leaf,words = _explicit_program(parent,selected,root_q,active,anchor,direction)
    return _gauge(leaf,words,min(words) if gauge_word is None else gauge_word)[0]


def verify(leaf, *, deadline=None):
    data = leaf['prime_square_parent']
    fields = {'version','parent','active_columns','anchor','projective_row','gauge_word'}
    version = data.get('version')
    if type(version) is not int or version not in (6,7):
        raise ValueError('invalid signed projective certificate')
    extra = {'sign'} if version==6 else {'selected_words','root_coefficients'}
    if set(data)!=fields|extra:
        raise ValueError('invalid signed projective certificate')
    parent = data['parent']
    args = (data['active_columns'],data['anchor'],data['projective_row'])
    if version==6:
        sign = data['sign']
        raw,words = _program(parent,_half_chart(parent,sign,deadline),sign,*args)
    else:
        raw,words = _explicit_program(parent,data['selected_words'],data['root_coefficients'],*args,deadline)
    ref,words = _gauge(raw,words,data['gauge_word'])
    for key in PARENT_FIELDS:
        a,b = ref[key],leaf[key]
        if isinstance(a,tuple):
            same = isinstance(b,(tuple,list)) and all(type(v) is int for v in b) and a==tuple(b)
        else:
            same = type(b) is int and a==b
        if not same:
            raise ValueError(f'changed signed projective field: {key}')
    p,n,m = parent['modulus'],ref['variables'],ref['modulus']
    c,h,q = _zero_auxiliary_terms(ref['coefficients'],n)
    edges = [(i,j,v) for (i,j),v in q.items() if v]
    seen = {}
    for word in words:
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError('signed-bank replay unfinished')
        b = [word>>i&1 for i in range(n)]
        x,y = residues(ref,b)
        if x*y%m!=1 or c+sum(v*w for v,w in zip(b,h))+sum(v*b[i]*b[j] for i,j,v in edges):
            raise ValueError('invalid signed projective zero')
        seen.setdefault((x,y),word)
    if len(words)!=len(set(words)) or len(seen)!=p*(p-1):
        raise ValueError('signed lift lost a zero word or a unit inverse pair')
    return dict(status='verified',proof_method=METHOD,all_zero_words=words,unit_pairs=len(seen),
                integer_arithmetic=True,invalid_semantic_gap_lower_bound=1,
                witnesses=sorted((x,y,w) for (x,y),w in seen.items()))
