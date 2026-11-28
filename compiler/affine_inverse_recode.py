"""Proof of a same-polynomial, different-label affine inverse chart."""

from copy import deepcopy
import time

import numpy as np

from compiler.dyadic_tangent_lift import MATERIAL
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

PROOF_FORMAT='cryptoqubo.same-energy-affine-inverse-recode.v1'


def construct(parent,left,right):
    m,n=parent['modulus'],parent['variables']
    if (type(m) is not int or not 8<=m<=32768 or m&(m-1) or type(n) is not int
            or not 1<=n<=48 or parent['target']!=1 or parent['auxiliary_bits']):
        raise ValueError('bounded dyadic recoding parent required')
    for form in (left,right):
        if len(form)!=n+1 or any(type(x) is not int or not 0<=x<m for x in form):
            raise ValueError('canonical affine inverse recoding expected')
    if any(not a and not b for a,b in zip(left[1:],right[1:])):
        raise ValueError('recoding would introduce a hidden coordinate')
    anchor={k:deepcopy(parent[k]) for k in (*MATERIAL,'affine_count_dag','free_high_orbit',
                  'affine_port_lift','certified_cell_program') if k in parent}
    return dict(modulus=m,target=1,variables=n,auxiliary_bits=0,coefficients=list(parent['coefficients']),
        left_offset=left[0],right_offset=right[0],left_weights=list(left[1:]),right_weights=list(right[1:]),
        affine_port_lift=dict(format=PROOF_FORMAT,parent=anchor,left=list(left),right=list(right)),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)


def verify(obj,*,deadline=None,proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
    p=obj['affine_port_lift']
    if p['format']!=PROOF_FORMAT or not 0<=proof_depth<=4:
        raise ValueError('bounded reviewed recoding proof required')
    parent=p['parent'];m,n=parent['modulus'],parent['variables']
    # Recoding is a leaf-level label transport, not an arbitrary
    # same-width proof chain. Keep nested affine lifts independently guarded.
    if parent.get('affine_port_lift',{}).get('format')==PROOF_FORMAT:
        raise ValueError('same-width recoding chains must be flattened')
    if inverse_leaf_fingerprint(construct(parent,p['left'],p['right']))!=inverse_leaf_fingerprint(obj):
        raise ValueError('recoded polynomial or affine coordinates changed')
    # This step adds no cells and does not recurse through another
    # recoding. It is transparent to the bounded strictly growing lifts.
    proof=verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth)
    words=proof['all_zero_words']
    if len(words)!=m//2:raise ValueError('unique full original inverse chart required')
    B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    L,R=[(v[0]+B@np.asarray(v[1:],dtype=np.int64))%m for v in (p['left'],p['right'])]
    if np.any(L*R%m!=1) or sorted(map(int,L))!=list(range(1,m,2)):
        raise ValueError('recoded zero chart no longer covers the inverse relation')
    if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('recoding replay unfinished')
    return dict(status='exact_same_energy_affine_inverse_recode_verified',all_zero_words=words,
        unit_pairs=len(words),parent_fingerprint=inverse_leaf_fingerprint(parent),energy_unchanged=True)
