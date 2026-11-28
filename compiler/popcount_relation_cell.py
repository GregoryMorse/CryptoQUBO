"""Joint binary-population relation cells and exact operand readout gauges."""
import math
import numpy as np
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def penalty(variables,inputs,*,flips=0,weights=None,offset=0):
    """Three new outputs encode popcount of four through seven input bits."""
    inputs=list(inputs)
    digit_weights=[1]*len(inputs)if weights is None else list(weights)
    if (not 4<=len(inputs)<=7 or len(set(inputs))!=len(inputs)
            or any(type(i)is not int or not 0<=i<variables for i in inputs)
            or type(flips)is not int or not 0<=flips<1<<len(inputs)
            or len(digit_weights)!=len(inputs)or any(type(w)is not int or not 1<=w<=4 for w in digit_weights)
            or type(offset)is not int or offset<0 or sum(digit_weights)+offset>7):
        raise ValueError('literal distinct4..7-input population cell required')
    weights=[0]*(variables+3);constant=offset+sum(w*(flips>>j&1)for j,w in enumerate(digit_weights))
    for j,i in enumerate(inputs):weights[i]=digit_weights[j]*(1-2*(flips>>j&1))
    weights[variables:]=[-1,-2,-4]
    return list(map(int,_zero_auxiliary_vector(constant*constant,
        [v*v+2*constant*v for v in weights],
        {(i,j):2*a*b for i,a in enumerate(weights)for j,b in enumerate(weights)if i<j and a*b})))


def truths(bits,inputs,*,flips=0,weights=None,offset=0):
    digit_weights=[1]*len(inputs)if weights is None else list(weights)
    count=offset+sum(w*(bits[:,i]^(flips>>j&1))for j,(i,w)in enumerate(zip(inputs,digit_weights)))
    return np.column_stack([(count>>j)&1 for j in range(3)])


def quotient_penalty(variables,inputs,*,flips=0,weights=None,offset=0):
    """Two outputs encode floor(count/2); parity is a FREE affine residual.

    P(count-2*u-4*v) with P(t)=t(t-1)/2 is nonnegative for EVERY integer,
    and its zeros fix the two bits uniquely when count lies in0..7.
    """
    penalty(variables,inputs,flips=flips,weights=weights,offset=offset)  # shared literal/range guards
    digit_weights=[1]*len(inputs)if weights is None else list(weights)
    c=offset+sum(w*(flips>>j&1)for j,w in enumerate(digit_weights));W=[0]*(variables+2)
    for j,i in enumerate(inputs):W[i]=digit_weights[j]*(1-2*(flips>>j&1))
    W[variables:]=[-2,-4]
    return list(map(int,_zero_auxiliary_vector(c*(c-1)//2,[w*(w-1)//2+c*w for w in W],
        {(i,j):a*b for i,a in enumerate(W)for j,b in enumerate(W)if i<j and a*b})))


def quotient_candidate(parent,projection,base_coefficients,carry_coefficients,inputs,*,flips=0,weights=None,offset=0):
    m=parent['modulus'];base=projection['bits'].shape[1];C=np.asarray(base_coefficients,dtype=np.int64)
    W=[1]*len(inputs)if weights is None else list(weights);extra=np.asarray(carry_coefficients,dtype=np.int64)
    counter=truths(projection['bits'],inputs,flips=flips,weights=W,offset=offset)[:,1:]
    c,L,P=_zero_auxiliary_terms(projection['energy_coefficients'],base)
    prefix=_zero_auxiliary_vector(c,[*L,0,0],P);cell=quotient_penalty(base,inputs,flips=flips,weights=W,offset=offset)
    coefficients=[int(a+b)for a,b in zip(prefix,cell)];divisor=math.gcd(*coefficients)or 1
    coefficients=[v//divisor for v in coefficients]
    left=[*map(int,C[1:,0]),*map(int,extra[:,0])];right=[*map(int,C[1:,1]),*map(int,extra[:,1])]
    words=[int(w)|sum(int(counter[k,j])<<(base+j)for j in range(2))for k,w in enumerate(projection['words'])]
    return dict(modulus=m,target=1,variables=base+2,auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
        left_offset=int(C[0,0]),left_weights=left,right_offset=int(C[0,1]),right_weights=right,coefficients=coefficients,
        mapped_source_zero_words=sorted(words),separator_required_zero_words_before_final_complement=sorted(words),
        exact_minimum_certificates=projection['eliminations'],original_retained_coordinates=projection['kept'],
        counter_cell=dict(inputs=list(inputs),input_weights=W,flips=flips,offset=offset,
            quotient_output_weights=[2,4],implicit_parity_is_NOT_a_physical_variable=True),
        construction_type='joint_state_minimum_then_adjacent_integer_root_population_quotient',
        coefficient_solver_used=False,source_polynomial_restriction_claimed=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def absorb_unused_by_free_high_orbit(point):
    """A genuine unit-pair relabeling, not merely an auxiliary-count rename.

    For dyadic m>=4, (x,y)->(x+m/2*f,y+m/2*f) preserves odd xy=1.
    When f is invariant on a free simultaneous high-bit orbit, this just
    swaps the two labels inside that orbit, so unit coverage is preserved.
    """
    import copy
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    m,n=point['modulus'],point['variables'];zeros=point['verification']['all_zero_words']
    if m<4 or m&(m-1):raise ValueError('dyadic free-high orbit required')
    unused=[i for i,(a,b)in enumerate(zip(point['left_weights'],point['right_weights']))if not a and not b]
    if not unused:return point
    _,linear,pairs=_zero_auxiliary_terms(point['coefficients'],n)
    free=[i for i in range(n)if point['left_weights'][i]==point['right_weights'][i]==m//2
          and not linear[i]and not any(v and i in ij for ij,v in pairs.items())]
    if not free:return point
    axis=free[0];native=set(zeros)
    if any((w^(1<<axis))not in native for w in zeros):raise ValueError('declared free high energy orbit is not zero-complete')
    changed=copy.deepcopy(point);changed['left_weights']=list(point['left_weights']);changed['right_weights']=list(point['right_weights'])
    for i in unused:changed['left_weights'][i]=changed['right_weights'][i]=m//2
    changed['auxiliary_bits']=0
    changed['free_high_unit_relabeling']=dict(source_fingerprint=inverse_leaf_fingerprint(point),free_axis=axis,
        added_high_weight_axes=unused,original_arithmetic_labels_preserved=False,
        complete_unit_relation_preserved_by_orbit_swaps=True)
    return changed


def candidate(parent,projection,base_coefficients,carry_coefficients,inputs,*,flips=0,weights=None,offset=0):
    m=parent['modulus'];base=projection['bits'].shape[1];C=np.asarray(base_coefficients,dtype=np.int64).copy()
    digit_weights=[1]*len(inputs)if weights is None else list(weights)
    carries=np.asarray(carry_coefficients,dtype=np.int64);counter=truths(projection['bits'],inputs,flips=flips,weights=digit_weights,offset=offset)
    outputs=np.vstack((np.zeros((1,2),dtype=np.int64),carries))%m
    # The zero relation is popcount -s0-2*s1-4*s2=0. Add a small
    # multiple to one operand decoder to avoid treating the parity output
    # as a hidden/uncounted wire. Total variables are unchanged.
    gauge=next((t for t in range(1,min(m,17))if all(((outputs[j,0]-(1<<j)*t)%m,outputs[j,1])!=(0,0)for j in range(3))),0)
    C[0,0]=(C[0,0]+gauge*(offset+sum(w*(flips>>j&1)for j,w in enumerate(digit_weights))))%m
    for j,i in enumerate(inputs):C[i+1,0]=(C[i+1,0]+gauge*digit_weights[j]*(1-2*(flips>>j&1)))%m
    outputs[:,0]=(outputs[:,0]-gauge*np.array([1,2,4]))%m
    c,L,P=_zero_auxiliary_terms(projection['energy_coefficients'],base)
    prefix=_zero_auxiliary_vector(c,[*L,0,0,0],P);cell=penalty(base,inputs,flips=flips,weights=digit_weights,offset=offset)
    coefficients=[int(a+b)for a,b in zip(prefix,cell)];divisor=math.gcd(*coefficients)or 1
    coefficients=[v//divisor for v in coefficients]
    left=[*map(int,C[1:,0]),*map(int,outputs[:,0])];right=[*map(int,C[1:,1]),*map(int,outputs[:,1])]
    words=[int(w)|sum(int(counter[k,j])<<(base+j)for j in range(3))for k,w in enumerate(projection['words'])]
    return dict(modulus=m,target=1,variables=base+3,auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
        left_offset=int(C[0,0]),left_weights=left,right_offset=int(C[0,1]),right_weights=right,coefficients=coefficients,
        mapped_source_zero_words=sorted(words),separator_required_zero_words_before_final_complement=sorted(words),
        exact_minimum_certificates=projection['eliminations'],original_retained_coordinates=projection['kept'],
        counter_cell=dict(inputs=list(inputs),input_weights=digit_weights,flips=flips,offset=offset,binary_output_weights=[1,2,4]),
        counter_decoder_zero_relation_gauge=dict(left_multiple=gauge,right_multiple=0),
        construction_type='joint_state_minimum_then_binary_population_relation_and_exact_affine_readouts',
        coefficient_solver_used=False,source_polynomial_restriction_claimed=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
