"""Conditional compiler for prime-square lifts with literal transition banks."""

from itertools import product
import time

import numpy as np

from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


METHOD='integer_projective_literal_bank'


def _energies(q,n):
    if not isinstance(q,(list,tuple)) or any(type(v) is not int or abs(v)>1<<18 for v in q):
        raise ValueError('bounded literal integer polynomial required')
    offset,h,e=_zero_auxiliary_terms(q,n)
    words=np.arange(1<<n,dtype=np.int64)
    bits=(words[:,None]>>np.arange(n))&1
    out=bits@h+offset
    for (i,j),v in e.items():
        if v:
            out+=v*bits[:,i]*bits[:,j]
    return out


def _compact_radix(p):
    q=[]; upto=0
    while upto<p-1:
        new=min(upto+1,p-1-upto);q.append(new);upto+=new
    return q


def _literal_affine(lit,d):
    if (not isinstance(lit,(list,tuple)) or len(lit)!=2 or any(type(i) is not int for i in lit)
            or not -1<=lit[0]<d or lit[1] not in (0,1)):
        raise ValueError('not a literal of a registered root coordinate')
    i,c=lit
    r=np.zeros(d+1,dtype=np.int64);r[0]=c
    if i>=0:
        r[1+i]=1-2*c
    return r


def program(parent,feature,feature_q,bank_axes,ports,readouts,bank_q,parents_weight=1,
            feature_weight=1,*,deadline=None):
    """Build and replay all local energies, including invalid root contexts."""
    p,d,root_words,rows,l,r,x,y=_parent_chart(parent,deadline)
    if (not isinstance(feature,(tuple,list)) or len(feature)!=len(root_words)
            or any(type(b) is not int or b not in (0,1) for b in feature)):
        raise ValueError('missing complete Boolean feature table')
    f=d+1; m=p*p
    def axes_ok(vals):
        return (isinstance(vals,(tuple,list)) and bool(vals) and
                all(type(v) is int and 0<=v<f for v in vals) and tuple(sorted(set(vals)))==tuple(vals))
    if not axes_ok(bank_axes) or not 1<=len(ports)<=8 or len(bank_axes)+len(ports)>18:
        raise ValueError('bank exceeds the bounded conditioned verifier')
    if (not isinstance(readouts,(list,tuple)) or len(readouts)!=len(ports) or
            any(not isinstance(v,(list,tuple)) or len(v)!=2 or
                any(type(a) is not int or not 0<=a<p for a in v) or not any(v) for v in readouts)):
        raise ValueError('missing or unexposed projective bank readout')
    if any(type(w) is not int or not 1<=w<=512 for w in (parents_weight,feature_weight)):
        raise ValueError('bounded positive integer guard weights required')
    bas=[];diff=[]
    for pair in ports:
        if not isinstance(pair,(tuple,list)) or len(pair)!=2:
            raise ValueError('literal bank needs exactly two branch readouts')
        a,b=(_literal_affine(u,f) for u in pair)
        bas.append(a);diff.append(b-a)
    M=np.asarray(readouts,dtype=np.int64)
    base=np.asarray(bas).T @ M % p
    direction=np.asarray(diff).T @ M % p
    R=np.c_[rows,feature]
    slopes=R@direction%p
    if np.any(slopes[:,0]==0) or np.any((x*slopes[:,1]-y*slopes[:,0])%p):
        raise ValueError('branch difference does not give a projective direction at every root')
    l,r=_lift_root_labels(p,rows,l,r,x,y)
    off=np.zeros((f+1,2),dtype=np.int64);off[:f]=np.column_stack((l,r))
    radix=_compact_radix(p); t=len(radix); s=len(ports); n=f+s*t
    # The baseline word contributes the same affine function in every
    # bank. Subtract it on each side so digit zero restores alpha,beta.
    scales=np.asarray((p,-p))
    centering=next((k for k in range(p) if np.all(np.any(
        ((off-(base*(p-1)+k*direction)*scales)%m)[1:],axis=1))),None)
    if centering is None:
        raise ValueError('no exposed choice of high digit origin')
    root_affine=(off-(base*(p-1)+centering*direction)*scales)%m
    weights=np.vstack((root_affine[1:],*[(M*v*scales)%m for v in radix]))
    if any(not a and not b for a,b in weights.tolist()):
        raise ValueError('unexposed bit in compiled transition leaf')

    # Independent conditional test of the complete domain, not just zero witnesses.
    local=_energies(bank_q,len(bank_axes)+s).reshape(1<<s,1<<len(bank_axes))
    G=_energies(feature_q,f); H=np.tile(_energies(parent['coefficients'],d),2)
    if G.min()<0:
        raise ValueError('feature penalty must be globally nonnegative')
    uv=np.arange(1<<f,dtype=np.int64)
    project=sum(((uv>>j)&1)<<i for i,j in enumerate(bank_axes))
    depth=parents_weight*H+feature_weight*G+t*local.min(axis=0)[project]
    nominal=[w|(v<<d) for w,v in zip(root_words,feature,strict=True)]
    mask=np.ones(1<<f,dtype=bool);mask[nominal]=False
    if depth[mask].min()<1:
        raise ValueError('guard weights do not exclude every off-chart word')
    choices=[]
    for row,w in zip(R,nominal,strict=True):
        z0=sum(int(v)<<i for i,v in enumerate(row@np.asarray(bas).T))
        z1=sum(int(v)<<i for i,v in enumerate(row@(np.asarray(bas)+np.asarray(diff)).T))
        expected={z0,z1}
        values=local[:,project[w]]
        other=tuple(i for i in range(1<<s) if i not in expected)
        if (z0==z1 or G[w] or H[w] or values[z0] or values[z1]
                or any(values[i]<1 for i in other)):
            raise ValueError('valid root does not have exactly its two intended bank outputs')
        choices.append((z0,z1))

    components=[]
    def attach(q, axes, scale=1):
        components.append(tuple(scale*v for v in restrict_coefficients(q,tuple((i,0,1) for i in axes),n)))
    attach(parent['coefficients'],range(d),parents_weight)
    attach(feature_q,range(f),feature_weight)
    for i in range(t):
        attach(bank_q,(*bank_axes,*range(f+s*i,f+s*(i+1))))
    leaf=dict(modulus=m,target=1,variables=n,source_variables=n,auxiliary_bits=0,
              coefficients=tuple(map(sum,zip(*components,strict=True))),
              left_offset=int(root_affine[0,0]),right_offset=int(root_affine[0,1]),
              left_weights=tuple(int(a) for a in weights[:,0]),right_weights=tuple(int(a) for a in weights[:,1]),
              interface='two_overlapping_linear_residue_decoders',construction_type=METHOD,
              legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
              prime_square_parent=dict(version=5,parent=parent,feature=feature,feature_q=feature_q,
                 bank_axes=bank_axes,ports=ports,readouts=readouts,bank_q=bank_q,
                 parents_weight=parents_weight,feature_weight=feature_weight))
    return leaf,nominal,choices,t,s,f


def verify(leaf,*,deadline=None):
    from sat_qubo.shared_inverse_leaf import residues

    p=dict(leaf['prime_square_parent'])
    version=p.pop('version',None)
    if (type(version) is not int or version!=5 or set(p)!=set(('parent','feature','feature_q','bank_axes','ports',
                                               'readouts','bank_q','parents_weight','feature_weight'))):
        raise ValueError('invalid transition square certificate')
    ref,roots,branches,t,s,f=program(**p,deadline=deadline)
    for key in PARENT_FIELDS:
        a,b=ref[key],leaf[key]
        if isinstance(a,tuple):
            ok=isinstance(b,(list,tuple)) and all(type(v) is int for v in b) and a==tuple(b)
        else:
            ok=type(b) is int and b==a
        if not ok:
            raise ValueError(f'changed transition field: {key}')
    m=leaf['modulus'];prime=p['parent']['modulus'];n=leaf['variables']
    c,h,j=_zero_auxiliary_terms(ref['coefficients'],n);e=[(i,k,v) for (i,k),v in j.items() if v]
    z={}; seen={}
    for w,zs in zip(roots,branches,strict=True):
        for digits in product((0,1),repeat=t):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError('transition lift verification exceeded deadline')
            code=w|sum(zs[u]<<(f+s*i) for i,u in enumerate(digits))
            b=tuple(code>>i&1 for i in range(n));x,y=residues(ref,b)
            if x*y%m!=1 or c+sum(u*v for u,v in zip(h,b,strict=True))+sum(v*b[i]*b[k] for i,k,v in e):
                raise ValueError('lifted zero word failed integer replay')
            z[code]=None;seen.setdefault((x,y),code)
    if len(seen)!=prime*(prime-1):
        raise ValueError('transition lift does not cover the unit graph')
    return dict(status='verified',proof_method=METHOD,all_zero_words=sorted(z),integer_arithmetic=True,
                unit_pairs=len(seen),witnesses=sorted((x,y,w) for (x,y),w in seen.items()),
                invalid_semantic_gap_lower_bound=1)
