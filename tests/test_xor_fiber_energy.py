from compiler.xor_fiber_energy import (conditional_separator,free_high_phase_directions,
    minimum,order_two_directions,project_words)
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def energy(q,n,w):
    c,l,p=_zero_auxiliary_terms(q,n)
    return c+sum(v for i,v in enumerate(l) if w>>i&1)+sum(v for (i,j),v in p.items() if w>>i&1 and w>>j&1)


def test_cross_type_order_two_direction_needs_three_distinct_joint_columns():
    assert list(order_two_directions([8,0,8],[0,8,8],16))==[7]


def test_phase_first_is_an_exact_permutation_of_the_free_high_orbit():
    from compiler.decoder_parity_quotient import decode
    parent=dict(modulus=16,variables=3,left_offset=3,right_offset=11,left_weights=[8,8,8],right_weights=[0,0,8],
                coefficients=list(map(int,_zero_auxiliary_vector(0,[1,1,0],{(0,1):-2}))))
    d,phase,free,changed=next(free_high_phase_directions(parent))
    assert d==7 and free==2 and phase!=free
    assert d in list(order_two_directions(changed['left_weights'],changed['right_weights'],16))
    for w in range(8):
        toggled=w^(((w>>phase)&1)<<free)
        assert decode(w,changed)==decode(toggled,parent)
        assert energy(parent['coefficients'],3,w)==energy(parent['coefficients'],3,toggled)


def test_xor_minimum_matches_both_sections_at_every_projected_word():
    q=list(map(int,_zero_auxiliary_vector(0,[1,2,1],{(0,1):-2,(1,2):-2})))
    for pivot in (0,1):
        proof=minimum(q,3,3,pivot=pivot)
        assert proof['status']=='exact_quadratic_xor_fiber_minimum'
        words=project_words(list(range(8)),3,3,pivot=pivot)
        for w in range(4):
            assert energy(proof['coefficients'],2,w)==min(energy(q,3,i) for i in range(8) if words[i]==w)


def test_conditional_separator_preserves_ground_fiber_when_energy_is_not_quadratic():
    n=5
    # For x0=0, the penalty on the other bits is their population count.
    # For x0=1, it is 3 + twice the count's complement. The nonlinear
    # minimum has only one zero and therefore still has a quadratic separator.
    q=list(map(int,_zero_auxiliary_vector(0,[11,1,1,1,1],{(0,j):-3 for j in range(1,n)})))
    proof=minimum(q,n,1)
    assert proof['status']=='exact_minimum_nonquadratic'
    repaired=conditional_separator(q,n,proof,[0])
    assert repaired['status']=='exact_signed_conditional_separator'
    assert energy(repaired['coefficients'],n-1,0)==0
    assert all(energy(repaired['coefficients'],n-1,w)>0 for w in range(1,1<<(n-1)))
