"""Universal quadratic energy on fixed prefix bits and arbitrary count codes.

For any replacement coordinates f_j(c) depending ONLY on a finite signature
c (a count, or a retained state together with a count), a QUBO restricts to
E_c(x)=Q(x)+a_c+b_c.x, with the same quadratic part for every c. Thus the
features below contain every such deterministic encoder,
regardless of its number of coordinates. A negative only excludes
arithmetic-decoder-preserving count-only replacements on the required zero
chart. Other decoders, prefix-dependent states and other charts stay open.
"""
from itertools import combinations
from compiler.native_zero_chart_obstruction import valid_all_free


def certify_free_orbit_validity(decoder,core_bits):
    """Certify all-or-none arithmetic validity across the existing free modes.

    For odd xy=1, x=y modulo8. Opposite shifts by delta in(M/8)Z
    preserve this equality and change xy by delta*(y-x)-delta^2, a
    multiple of M. Thus restricting a proposed energy to free mode0
    does not weaken any invalid-word inequality used by the certificate.
    """
    m=decoder['modulus'];L=decoder['left_weights'];R=decoder['right_weights']
    if len(L)!=len(R)or not 0<=core_bits<=len(L):raise ValueError('aligned decoder required')
    pairs=list(zip(L[core_bits:],R[core_bits:]))
    if not pairs or all(not(a%m or b%m)for a,b in pairs):
        return dict(all_free_modes_have_identical_validity=True,proof='no arithmetic free shift')
    if(m<64 or m&(m-1)or decoder.get('target',1)!=1
       or not decoder['left_offset']%2 or not decoder['right_offset']%2
       or any(v%2 for v in(*L,*R))):raise ValueError('odd dyadic inverse decoder conditions required')
    H=m//8
    if H%8 or H*H%m or any((a+b)%m or a%H for a,b in pairs):
        raise ValueError('opposite shifts must satisfy the exact eighth-modulus identity')
    return dict(all_free_modes_have_identical_validity=True,
        proof='odd inverse equality modulo8 and opposite eighth-modulus shifts',
        common_shift_unit=H,square_shift_divisible_by_modulus=True,
        no_sampling_or_solver_used=True)


def feature_row(word,prefix_bits,maximum_count=7):
    if(type(word)is not int or not 1<=prefix_bits<=36 or not 1<=maximum_count<=63
       or prefix_bits+maximum_count.bit_length()>40
       or not 0<=word<1<<(prefix_bits+maximum_count.bit_length())
       or word>>prefix_bits>maximum_count):
        raise ValueError('literal prefix plus bounded count required')
    bits=[word>>i&1 for i in range(prefix_bits)];count=word>>prefix_bits
    common=bits+[bits[i]*bits[j]for i,j in combinations(range(prefix_bits),2)]+[1]
    faces=[0]*(maximum_count*(prefix_bits+1))
    if count:faces[(count-1)*(prefix_bits+1):count*(prefix_bits+1)]=bits+[1]
    return common+faces


def verify_certificate(proof,decoder,prefix_bits,required_zeros,maximum_count=7):
    dimension=prefix_bits*(prefix_bits+1)//2+1+maximum_count*(prefix_bits+1)
    moments=[0]*dimension;rhs=0;allowed=set(required_zeros)
    for field,zero in(('inequality_word_weights',False),('zero_word_weights',True)):
        seen=set()
        for word,weight in proof[field]:
            if(type(word)is not int or type(weight)is not int or not weight or word in seen
               or(not zero and weight<0)or(zero and word not in allowed)):
                raise ValueError('literal exact universal-face multipliers required')
            seen.add(word);valid=valid_all_free(word,decoder,prefix_bits+maximum_count.bit_length())
            if zero and not valid:raise ValueError('required count zero is not arithmetic-valid')
            for i,value in enumerate(feature_row(word,prefix_bits,maximum_count)):moments[i]+=weight*value
            if not zero:rhs+=weight*int(not valid)
    if any(moments)or rhs<=0:raise ValueError('universal-face exact Farkas identity failed')
    return dict(status='exact_fixed_chart_all_count_only_encoders_excluded',positive_rhs=rhs,
        universal_moments_cancel_exactly=True,all_affine_offsets_and_free_modes_replayed=True,
        only_deterministic_functions_of_this_single_count_excluded=True,
        prefix_dependent_new_states_or_other_representatives_NOT_excluded=True)


def verify_signature_certificate(proof,decoder,prefix_bits,required_zeros,maximum_label,signature):
    validate_terminal_count_signature(signature,prefix_bits,maximum_label)
    result=verify_certificate(proof,decoder,prefix_bits,required_zeros,maximum_label)
    result.pop('only_deterministic_functions_of_this_single_count_excluded')
    result.update(status='exact_fixed_chart_joint_signature_encoders_excluded',
        only_deterministic_functions_of_this_joint_signature_excluded=True,
        signature=signature)
    return result


def validate_terminal_count_signature(signature,prefix_bits,maximum_label):
    if not isinstance(signature,dict):raise ValueError('literal signature descriptor required')
    retained=signature.get('retained_native_axes',[]);counted=signature.get('counted_native_axes',[])
    kind=signature.get('kind');t=len(retained)
    if(kind not in('one_retained_terminal_plus_count','retained_terminals_plus_count')
       or t not in(1,2,3)or(kind=='one_retained_terminal_plus_count'and t!=1)
       or sorted(retained)!=retained or sorted(counted)!=counted
       or len(set(retained+counted))!=8 or sorted(retained+counted)!=list(range(30,38))
       or prefix_bits!=33 or signature.get('prefix_bits')!=33
       or maximum_label!=(1<<t)*(len(counted)+1)-1
       or signature.get('maximum_label')!=maximum_label):
        raise ValueError('reviewed joint terminal/count signature required')
    return t
