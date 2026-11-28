"""Verified two- and three-bit lifts with opposite-signed free coordinates."""
from itertools import combinations
import time

import numpy as np

from compiler.dyadic_tangent_lift import MATERIAL,_atom
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


FORMAT='cryptoqubo.block2-tangent-port-lift.v1'
FORMAT3='cryptoqubo.block3-tangent-port-lift.v1'
BLOCK_BITS={FORMAT:2,FORMAT3:3}


def bundle_width(b):
    return sum(v is None for v in b.get('reuse',(None,None)))


def bundle_positions(out,b):
    result=[]
    for reuse in b.get('reuse',(None,None)):
        if reuse is None:result.append((out,0));out+=1
        else:result.append(tuple(reuse))
    return result


def validate(parent,spec,*,block_bits=2):
    if block_bits not in (2,3):raise ValueError('unsupported signed dyadic block size')
    factor=1<<block_bits
    M,n=parent['modulus'],parent['variables'];cells=spec['cells'];bundles=spec.get('bundles',[])
    if (type(M) is not int or not 8<=M<=131072//factor or M&(M-1) or type(n) is not int or not 1<=n<=48
            or parent['target']!=1 or n+len(cells)+sum(bundle_width(b) for b in bundles)+block_bits>62
            or parent['auxiliary_bits']
            or bundles and block_bits!=3):
        raise ValueError('bounded dyadic block parent and shape required')
    if len(spec['phase'])!=n+1 or any(type(x) is not int or not 0<=x<factor for x in spec['phase']):
        raise ValueError('canonical block affine correction required')
    names=[]
    for cell in cells:
        axes=cell['axes'];p=cell['mask'];o=cell['offset'];w=cell['weight'];k=len(axes)
        if (not 2<=k<=7 or sorted(set(axes))!=axes or any(type(i) is not int or not 0<=i<n for i in axes)
                or type(p) is not int or not 0<=p<1<<k or type(o) is not int or not 0<=o<=max(0,k-3)
                or type(w) is not int or not 1<=w<factor):
            raise ValueError('invalid bounded count cell')
        names.append((tuple(axes),p,o))
    bundlenames=[]
    for b in bundles:
        axes=b['axes'];p=b['mask'];o=b['offset'];w=b['weights'];k=len(axes)
        multiplicities=b.get('multiplicities',[1]*k)
        reuse=b.get('reuse',(None,None))
        if (not 2<=k<=8 or sorted(set(axes))!=axes or any(type(i) is not int or not 0<=i<n for i in axes)
                or len(multiplicities)!=k or any(type(m) is not int or not 1<=m<=2 for m in multiplicities)
                or sum(multiplicities)>12
                or type(p) is not int or not 0<=p<1<<k or type(o) is not int or not -3<=o<=sum(multiplicities)
                or len(w)!=2 or not any(w) or any(type(j) is not int or not 0<=j<factor for j in w)):
            raise ValueError('invalid bounded two-output count cell')
        if (len(reuse)!=2 or all(j is not None for j in reuse) or any(j is not None and (
                not isinstance(j,(tuple,list)) or len(j)!=2 or any(type(v) is not int for v in j)
                or not 0<=j[0]<n+len(cells) or j[1] not in (0,1)) for j in reuse)):
            raise ValueError('invalid bounded bundle output reuse')
        bundlenames.append((tuple(axes),p,o,tuple(multiplicities),tuple(None if j is None else tuple(j) for j in reuse)))
    if len(set(names))!=len(names) or len(set(bundlenames))!=len(bundlenames) or len(spec['translations'])>8:
        raise ValueError('repeated count or excessive translation count')
    scales=set()
    for act in spec['translations']:
        D=act['D']
        if (type(D) is not int or D<=0 or D&(D-1) or D*D<(factor//2)*M or M%D or not 2<=M//D<=128
                or D in scales):raise ValueError('invalid block translation scale')
        scales.add(D)
        for side in ('left','right'):
            a=act[side]
            if len(a)!=n+1 or any(type(v) is not int or not 0<=v<factor*(M//D) for v in a):
                raise ValueError('noncanonical block translation')
    return M,n


def bundle_penalty(width,out,b):
    """Integer root squeeze for two output bits of floor(raw/2)."""
    p=b['mask'];ms=b.get('multiplicities',[1]*len(b['axes']));c=sum(m for i,m in enumerate(ms) if p>>i&1)-b['offset']
    signed={j:m*(1-2*(p>>i&1)) for i,(j,m) in enumerate(zip(b['axes'],ms))}
    for w,(j,s) in zip((2,4),bundle_positions(out,b)):
        signed[j]=signed.get(j,0)-w*(1-2*s);c-=w*s
    linear=[0]*width
    for j,w in signed.items():linear[j]=w*(w+2*c-1)//2
    pairs={(i,j):signed[i]*signed[j] for i,j in combinations(sorted(signed),2)}
    return _zero_auxiliary_vector(c*(c-1)//2,linear,pairs)


def construct(parent,spec,*,block_bits=2):
    m,n=validate(parent,spec,block_bits=block_bits);cells=spec['cells'];bundles=spec.get('bundles',[])
    width=n+len(cells)+sum(bundle_width(b) for b in bundles)+block_bits
    factor=1<<block_bits;modulus=factor*m
    c,l,p=_zero_auxiliary_terms(parent['coefficients'],n)
    q=list(_zero_auxiliary_vector(c,[*l,*([0]*(width-n))],p))
    for j,c in enumerate(cells):
        local=_atom(width,n+j,c['axes'],c['mask'],c['offset']);q=[int(x+y) for x,y in zip(q,local)]
    o=n+len(cells)
    for b in bundles:
        local=bundle_penalty(width,o,b);q=[int(x+y) for x,y in zip(q,local)];o+=bundle_width(b)
    obj=dict(modulus=modulus,target=1,variables=width,auxiliary_bits=0,coefficients=q,
             interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
             uniform_linear_recurrence_proved=False)
    for side in ('left','right'):
        a=[parent[f'{side}_offset'],*parent[f'{side}_weights']]
        a=[(v+sum(act['D']*act[side][j] for act in spec['translations'])
            +(m*spec['phase'][j] if side=='right' else 0))%modulus for j,v in enumerate(a)]
        cell_weights=[m*c['weight'] if side=='right' else 0 for c in cells]
        for b in bundles:
            for w,u in zip(b['weights'],b.get('reuse',(None,None))):
                if u is None:cell_weights.append(m*w if side=='right' else 0)
                elif side=='right':
                    j,s=u;a[0]=(a[0]+m*w*s)%modulus
                    if j<n:a[j+1]=(a[j+1]+m*w*(1-2*s))%modulus
                    else:cell_weights[j-n]=(cell_weights[j-n]+m*w*(1-2*s))%modulus
        obj[f'{side}_offset']=a[0]
        sign=1 if side=='left' else -1
        obj[f'{side}_weights']=[*a[1:],*cell_weights,*((sign*m<<i)%modulus for i in range(block_bits))]
    # Dead bits can share the harmless half-modulus shift; the parity
    # cancellation follows from both decoded values being odd.
    for j,(a,b) in enumerate(zip(obj['left_weights'],obj['right_weights'])):
        if a==b==0:obj['left_weights'][j]=obj['right_weights'][j]=modulus//2
    anchor={k:parent[k] for k in (*MATERIAL,'affine_count_dag','free_high_orbit','affine_port_lift') if k in parent}
    return dict(obj,affine_port_lift=dict(format=FORMAT if block_bits==2 else FORMAT3,parent=anchor,spec=spec))


def verify(obj,*,deadline=None,proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
    record=obj['affine_port_lift'];parent=record['parent'];spec=record['spec']
    block_bits=BLOCK_BITS.get(record['format'])
    if block_bits is None or not 0<=proof_depth<4:raise ValueError('not a bounded dyadic block proof')
    factor=1<<block_bits
    def timed():
        if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('dyadic block replay unfinished')
    timed();m,n=validate(parent,spec,block_bits=block_bits);modulus=factor*m
    if inverse_leaf_fingerprint(obj)!=inverse_leaf_fingerprint(construct(parent,spec,block_bits=block_bits)):
        raise ValueError('dyadic block integer polynomial, offset or decoder changed')
    proof=verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    zeros=proof['all_zero_words'];width=obj['variables'];cells=spec['cells'];bundles=spec.get('bundles',[])
    if len(zeros)!=m//2 or len(set(zeros))!=m//2:raise ValueError('parent is not a complete unique inverse chart')
    # A sum of integer t(t-1)/2 penalties is globally nonnegative.
    # Independently evaluate that sum on a quadratic interpolation basis.
    samples=[0,*[1<<i for i in range(width)],*[(1<<i)|(1<<j) for i,j in combinations(range(width),2)]]
    mask=(1<<n)-1
    for v in samples:
        val=energy(parent['coefficients'],n,v&mask)
        for j,c in enumerate(cells):
            raw=sum((v>>a&1)^(c['mask']>>i&1) for i,a in enumerate(c['axes']))
            T=raw-c['offset']-2*(v>>(n+j)&1); val+=T*(T-1)//2
        o=n+len(cells)
        for b in bundles:
            ms=b.get('multiplicities',[1]*len(b['axes']))
            raw=sum(m*((v>>a&1)^(b['mask']>>i&1)) for i,(a,m) in enumerate(zip(b['axes'],ms)))
            bits=[(v>>j&1)^s for j,s in bundle_positions(o,b)];o+=bundle_width(b)
            T=raw-b['offset']-2*bits[0]-4*bits[1];val+=T*(T-1)//2
        if energy(obj['coefficients'],width,v)!=val:raise ValueError('independent block penalty replay failed')
    timed()
    B=((np.asarray(zeros,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    outs=[]
    for c in cells:
        raw=(B[:,c['axes']]^[(c['mask']>>i)&1 for i in range(len(c['axes']))]).sum(axis=1)-c['offset']
        if np.any((raw<0)|(raw>3)):raise ValueError('block count cell lost its certified range')
        outs.append(raw//2)
    shared=np.column_stack((B,*outs)) if bundles else None
    for b in bundles:
        ms=b.get('multiplicities',[1]*len(b['axes']))
        raw=(B[:,b['axes']]^[(b['mask']>>i)&1 for i in range(len(b['axes']))])@ms-b['offset']
        if np.any((raw<0)|(raw>7)):raise ValueError('block bundle lost its certified range')
        for v,u in zip((raw>>1&1,raw>>2),b.get('reuse',(None,None))):
            if u is None:outs.append(v)
            elif not np.array_equal(v,shared[:,u[0]]^u[1]):raise ValueError('reused bundle digit changed on the care set')
    F=np.column_stack((B,*outs,np.zeros((len(B),block_bits),dtype=np.int64)))
    L,R=[(obj[f'{side}_offset']+F@np.asarray(obj[f'{side}_weights'],dtype=np.int64))%modulus
         for side in ('left','right')]
    # One exact chart row per low residue; the signed passes then
    # give exactly one zero word for each odd full residue.
    if np.any((L*R)%modulus!=1) or len(set(map(int,L%m)))!=m//2:
        raise ValueError('block correction failed all-row inverse replay')
    orbit=tuple(m<<i for i in range(block_bits))
    if tuple(obj['left_weights'][-block_bits:])!=orbit or tuple(obj['right_weights'][-block_bits:])!=tuple(-p%modulus for p in orbit):
        raise ValueError('block signed free directions changed')
    if any(np.any(((L+t*m)*(R-t*m))%modulus!=1) for t in range(factor)):
        raise ValueError('block free orbit is not a product-preserving action')
    words=F.astype(np.uint64)@(np.uint64(1)<<np.arange(width,dtype=np.uint64))
    all_words=sorted(int(w)|(t<<(width-block_bits)) for t in range(factor) for w in words)
    timed()
    return dict(status='exact_two_bit_tangent_block_verified' if block_bits==2 else 'exact_three_bit_tangent_block_verified',
        all_zero_words=all_words,unit_pairs=modulus//2,
        independent_basis_points=len(samples),invalid_semantic_gap_lower_bound=1,
        parent_fingerprint=inverse_leaf_fingerprint(parent),no_explicit_full_child_cube=True)
