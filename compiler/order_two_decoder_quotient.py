"""Exact quotient of order-two affine decoder columns, NOT of an energy.

At modulus m=2**r, (m/2)*sum(bits) equals (m/2)*XOR(bits).
The order-two columns therefore need only rank<=2 Boolean parities to
recover both residue ports. This preserves arithmetic on the ENTIRE cube.
It does NOT preserve quadratic-separator existence: the discarded orbit
coordinate may have been essential quadratization state.
"""
import copy
import math
from itertools import product
import numpy as np


def quotient_chart(chart):
    m=chart['modulus'];n=chart['variables'];half=m//2
    if type(m)is not int or not 4<=m<=4096 or m&(m-1)or not 1<=n<=16:
        raise ValueError('bounded dyadic decoder required')
    L=list(chart['left_weights']);R=list(chart['right_weights'])
    if(len(L)!=n or len(R)!=n or any(type(w)is not int for w in L+R)or
       any(not(a%m)and not(b%m)for a,b in zip(L,R))):
        raise ValueError('literal nonhidden affine decoder columns required')
    states=[i for i,(a,b)in enumerate(zip(L,R))if a%m in(0,half)and b%m in(0,half)]
    rows=[sum(((weights[i]%m)//half)<<j for j,i in enumerate(states))for weights in(L,R)]
    basis=[]
    for row in rows:
        if row and row not in basis:basis.append(row)
    if len(basis)==2 and basis[0]==basis[1]:raise AssertionError('duplicate GF2 row')
    rank=len(basis)
    if len(states)<=rank:return None
    coefficients=[]
    for row in rows:
        coefficients.append(next(mask for mask in range(1<<rank)
            if (0 if not mask else basis[0]if mask==1 else basis[1]if mask==2 else basis[0]^basis[1])==row))
    keep=[i for i in range(n)if i not in states];new_n=len(keep)+rank
    matrix=np.asarray([[(row>>j)&1 for row in basis]for j in range(len(states))],dtype=np.int64)
    words=np.arange(1<<n,dtype=np.int64);bits=(words[:,None]>>np.arange(n))&1
    parity=bits[:,states]@matrix&1
    transformed=bits[:,keep]@(1<<np.arange(len(keep),dtype=np.int64))
    transformed+=parity@(1<<np.arange(len(keep),new_n,dtype=np.int64))
    weights=[]
    for original,mask in zip((L,R),coefficients):
        weights.append([original[i]%m for i in keep]+[half*((mask>>j)&1)for j in range(rank)])
    new_bits=(transformed[:,None]>>np.arange(new_n))&1
    for old,new in zip((L,R),weights):
        if np.any(bits@np.asarray(old)%m!=new_bits@np.asarray(new)%m):
            raise AssertionError('order-two quotient changed a full-cube decoder label')
    care=chart['mapped_source_zero_words']
    if any(type(w)is not int or not 0<=w<1<<n for w in care):raise ValueError('literal bounded source words required')
    proof=dict(old_variables=n,new_variables=new_n,order_two_columns=states,
        kept_columns=keep,parity_rows_in_order_two_column_frame=basis,
        two_port_GF2_readout_masks=coefficients,rank=rank,
        arithmetic_identity_verified_on_entire_old_boolean_cube=True,
        quadratic_energy_projection_or_separator_feasibility_NOT_implied=True)
    inherited=copy.deepcopy(chart.get('source_coordinate_proposal',{}))
    proposal=dict(source_fingerprint=inherited.get('source_fingerprint'),
        construction_type='exact_order_two_decoder_quotient_then_fresh_separator',
        ancestral_coordinate_proposal_NOT_current_readout=inherited,order_two_quotient=proof)
    result=dict(modulus=m,target=1,variables=new_n,auxiliary_bits=0,
        left_offset=chart['left_offset'],right_offset=chart['right_offset'],
        left_weights=weights[0],right_weights=weights[1],
        mapped_source_zero_words=sorted(set(map(int,transformed[care]))),
        source_coordinate_proposal=proposal,interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,source_polynomial_restriction_claimed=False,
        global_minimality_proved=False,uniform_linear_recurrence_proved=False)
    return result,proof


def complete_local_integer_radices(order,digits):
    """All sorted complete positive digit sets of fixed length and sum order-1."""
    if not 2<=order<=32 or order&(order-1)or not 1<=digits<=6:
        raise ValueError('small dyadic local radix problem required')
    answers=[]
    def visit(prefix,remaining):
        slots=digits-len(prefix)
        if not slots:
            if not remaining:answers.append(tuple(prefix))
            return
        lower=prefix[-1]if prefix else 1
        upper=min(1+sum(prefix),remaining//slots)
        for weight in range(lower,upper+1):visit([*prefix,weight],remaining-weight)
    visit([],order-1);return answers


def bijective_dyadic_state_radices(order):
    """All minimum-width bijective subset-sum bases, up to digit NOTs/order.

    Bijectivity modulo2**t forces exactly one weight of each valuation
    0..t-1 (also sufficient). A digit NOT identifies w with -w, while an
    independently scanned affine base accounts for the resulting shift.
    This is a decoder theorem, NOT a quadratic-separator theorem.
    """
    if not 2<=order<=16 or order&(order-1):raise ValueError('small dyadic state group required')
    choices=[list(range(1<<v,order//2+1,1<<(v+1)))for v in range(order.bit_length()-1)]
    return list(product(*choices))


def cyclic_radix_covers(weights,order):
    return {sum(w for i,w in enumerate(weights)if word>>i&1)%order
            for word in range(1<<len(weights))}==set(range(order))


def lifted_cyclic_state_radices(weights,old_order):
    """All one-width digit lifts plus one high digit, up to NOT/order.

    Old digits are lifted independently by old_order. Appending old_order
    makes every old subset-sum residue lift to BOTH new residues. The
    construction is arithmetic only; it does not transport a QUBO energy.
    """
    weights=list(weights)
    if(not 2<=old_order<=8 or old_order&(old_order-1)or not 1<=len(weights)<=6 or
       any(type(w)is not int or not 0<w<old_order for w in weights)or
       not cyclic_radix_covers(weights,old_order)):
        raise ValueError('complete bounded old cyclic radix required')
    order=2*old_order;answers=set()
    for mask in range(1<<len(weights)):
        raw=[w+old_order*((mask>>i)&1)for i,w in enumerate(weights)]+[old_order]
        canonical=tuple(sorted(min(w,order-w)for w in raw))
        if not cyclic_radix_covers(canonical,order):raise AssertionError('cyclic digit lift lost coverage')
        answers.add(canonical)
    return sorted(answers)


def single_deletion_cyclic_radices(weights,order):
    weights=list(weights)
    if(not 2<=order<=16 or order&(order-1)or not 2<=len(weights)<=7 or
       any(type(w)is not int or not 0<w<order for w in weights)):
        raise ValueError('bounded nonzero cyclic state digits required')
    answers=set()
    for deleted in range(len(weights)):
        candidate=tuple(sorted(min(w,order-w)for i,w in enumerate(weights)if i!=deleted))
        if cyclic_radix_covers(candidate,order):answers.add(candidate)
    return sorted(answers)


def recode_pure_cyclic_block(chart,states,*,mode='binary',base=0,local_radix=None,
        encoder_mode='canonical',drop_state_position=None,prefix_local_shear=None):
    """Replace a small pure-port cyclic sum by binary or simplex coordinates.

    A simplex code uses the indicators of every non-base group element.
    Carries in the old local sum are calculated exactly, not assumed affine.
    The new QUBO still has to be synthesized and verified independently.
    """
    m=chart['modulus'];n=chart['variables'];states=list(states)
    if(not 4<=m<=4096 or m&(m-1)or not 1<=n<=16 or not 2<=len(states)<=6 or
       len(set(states))!=len(states)or any(type(i)is not int or not 0<=i<n for i in states)):
        raise ValueError('bounded dyadic pure-port block required')
    L=list(chart['left_weights']);R=list(chart['right_weights'])
    if all(R[i]%m==0 for i in states):side=0;old=L
    elif all(L[i]%m==0 for i in states):side=1;old=R
    else:raise ValueError('block must affect only one residue port')
    divisor=math.gcd(m,*[old[i]for i in states]);order=m//divisor
    if not 2<=order<=16 or not 0<=base<order or mode not in('binary','simplex','radix'):
        raise ValueError('cyclic state order through16 and a literal local code required')
    radix=([1<<i for i in range(order.bit_length()-1)]if mode=='binary'else
           list(range(1,order))if mode=='simplex'else list(local_radix or[]))
    if not 1<=len(radix)<=7 or any(type(w)is not int or not 0<w<order for w in radix):
        raise ValueError('bounded nonzero local radix digits required')
    lookup={}
    choices={}
    if mode=='radix':
        for word in range(1<<len(radix)):
            value=sum(w for i,w in enumerate(radix)if word>>i&1)%order
            lookup.setdefault(value,word)
            choices.setdefault(value,[]).append(word)
        if len(lookup)!=order:raise ValueError('local radix does not cover the whole cyclic state group')
    if encoder_mode not in('canonical','nearest_parent_projection'):raise ValueError('reviewed local encoder required')
    if encoder_mode=='nearest_parent_projection':
        if mode!='radix':raise ValueError('parent projection requires an explicit radix')
        if drop_state_position is None:
            if len(radix)!=len(states):raise ValueError('width reduction requires one explicit dropped source position')
        elif(type(drop_state_position)is not int or not 0<=drop_state_position<len(states)or len(radix)!=len(states)-1):
            raise ValueError('one explicit source state deletion required')
    elif drop_state_position is not None:raise ValueError('a dropped source position requires the parent-projection encoder')
    keep=[i for i in range(n)if i not in states];new_n=len(keep)+len(radix)
    shear=[0]*len(keep)if prefix_local_shear is None else list(prefix_local_shear)
    if len(shear)!=len(keep)or any(type(v)is not int or not 0<=v<order for v in shear):
        raise ValueError('one bounded cyclic prefix shear per kept coordinate required')
    if not 1<=new_n<=15:raise ValueError('new dense decoder exceeds15 variables')
    words=np.arange(1<<n,dtype=np.int64);bits=(words[:,None]>>np.arange(n))&1
    value=(bits[:,states]@np.asarray([old[i]for i in states],dtype=np.int64)//divisor-base-
        bits[:,keep]@np.asarray(shear,dtype=np.int64))%order
    local=(value if mode=='binary'else np.where(value==0,0,1<<np.maximum(value-1,0))if mode=='simplex'else
           np.asarray([lookup[int(v)]for v in value],dtype=np.int64))
    projection_order=None
    if encoder_mode=='nearest_parent_projection':
        old_weights=[old[i]//divisor%order for i in states]
        flips=np.asarray([int(w>order//2)for w in old_weights],dtype=np.int64)
        projection_order=sorted((j for j in range(len(states))if j!=drop_state_position),
            key=lambda j:(min(old_weights[j],order-old_weights[j]),j))
        target_order=sorted(range(len(radix)),key=lambda j:(radix[j],j))
        reference=(bits[:,states]^flips)[:,projection_order]@(1<<np.asarray(target_order,dtype=np.int64))
        closest=np.empty((order,1<<len(radix)),dtype=np.int64)
        for v in range(order):
            for r in range(1<<len(radix)):
                closest[v,r]=min(choices[v],key=lambda w:((w^r).bit_count(),w))
        local=closest[value,reference]
    transformed=bits[:,keep]@(1<<np.arange(len(keep),dtype=np.int64))+(local<<len(keep))
    weights=[]
    for port,original in enumerate((L,R)):
        weights.append([(original[i]+(divisor*d if port==side else 0))%m for i,d in zip(keep,shear)]+
            [divisor*w if port==side else 0 for w in radix])
    offsets=[chart['left_offset'],chart['right_offset']];offsets[side]=(offsets[side]+divisor*base)%m
    new_bits=(transformed[:,None]>>np.arange(new_n))&1
    for old_offset,old_weights,new_offset,new_weights in zip(
            (chart['left_offset'],chart['right_offset']),(L,R),offsets,weights):
        if np.any((old_offset+bits@np.asarray(old_weights))%m!=(new_offset+new_bits@np.asarray(new_weights))%m):
            raise AssertionError('cyclic local recoding changed a full-cube residue label')
    proof=dict(old_variables=n,new_variables=new_n,states=states,port=side,divisor=divisor,
        local_cyclic_order=order,coordinate_code=mode,base=base,radix=radix,
        arithmetic_identity_verified_on_entire_old_boolean_cube=True,
        quadratic_energy_projection_or_separator_feasibility_NOT_implied=True)
    if encoder_mode!='canonical':
        proof.update(local_encoder_mode=encoder_mode,dropped_old_state_position=drop_state_position,
            normalized_old_state_projection_order=projection_order,
            local_encoder_depends_on_parent_state_NOT_only_numeric_state_value=True)
    if prefix_local_shear is not None:
        proof.update(kept_columns=keep,prefix_local_shear_in_kept_column_order=shear,
            prefix_shear_is_decoder_recode_NOT_quadratic_energy_invariance=True)
    inherited=copy.deepcopy(chart.get('source_coordinate_proposal',{}))
    result=dict(modulus=m,target=1,variables=new_n,auxiliary_bits=0,left_offset=offsets[0],right_offset=offsets[1],
        left_weights=weights[0],right_weights=weights[1],
        mapped_source_zero_words=sorted(set(map(int,transformed[chart['mapped_source_zero_words']]))),
        source_coordinate_proposal=dict(source_fingerprint=inherited.get('source_fingerprint'),
            construction_type='exact_pure_cyclic_block_recode_then_fresh_separator',
            ancestral_coordinate_proposal_NOT_current_readout=inherited,cyclic_block_recode=proof),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        source_polynomial_restriction_claimed=False,global_minimality_proved=False,uniform_linear_recurrence_proved=False)
    return result,proof
