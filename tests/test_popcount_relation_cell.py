import numpy as np
import pytest
from compiler.popcount_relation_cell import (penalty,truths,candidate,quotient_penalty,
    quotient_candidate,absorb_unused_by_free_high_orbit)
from compiler.semantic_cell_replacement import prepare_projection
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def scalar(q,n,w):
    c,L,P=_zero_auxiliary_terms(q,n)
    return c+sum(v*(w>>i&1)for i,v in enumerate(L))+sum(v*(w>>i&1)*(w>>j&1)for(i,j),v in P.items())


def test_all_population_cell_graphs_are_exact_with_bounded_integer_coefficients():
    for size in range(4,8):
        for flips in(0,1,(1<<size)-1):
            q=penalty(size,list(range(size)),flips=flips)
            for w in range(1<<(size+3)):
                count=sum(((w>>j)&1)^(flips>>j&1)for j in range(size));encoded=w>>size
                assert scalar(q,size+3,w)==(count-encoded)**2
            if flips==0:assert max(map(abs,q))==16


@pytest.mark.parametrize('offset',range(4))
def test_joint_counter_replacement_preserves_full_inverse_labels_without_hidden_outputs(offset):
    # A32*T common shift of both odd ports preserves inverses mod64.
    # T depends only on the four low variables, not their free high bit.
    q=penalty(5,[0,1,2,3],offset=offset);c,L,P=_zero_auxiliary_terms(q,8)
    L=[*L,0];L[6]+=1;L[8]+=1;P[6,8]=-2
    parent=dict(modulus=64,target=1,variables=9,auxiliary_bits=0,left_offset=(37+offset)%64,right_offset=45,
        left_weights=[3,61,9,17,32,63,14,60,16],
        right_weights=[42,52,56,48,32,0,16,0,16],
        coefficients=list(map(int,_zero_auxiliary_vector(c,L,P))))
    parent['verification']=verify_shared_leaf(parent)
    projected=prepare_projection(parent,[5,6,7,8],joint=True)
    assert projected['status']=='exact_energy_and_affine_quotient_prepared'
    assert projected['energy_coefficients']==[0]*16
    prepared=projected['prepared'];F=truths(projected['bits'],[0,1,2,3],offset=offset);R=(F[:,1:]-prepared['K']@F[prepared['pivots'],1:])%64
    solutions=[solve_power_of_two_modular_linear_system(R.tolist(),prepared['residual_targets'][:,j].tolist(),64)for j in range(2)]
    extra=np.column_stack([s.particular for s in solutions]);base=prepared['inverse']@(prepared['T'][prepared['pivots']]-F[prepared['pivots'],1:]@extra)%64
    point=candidate(parent,projected,base.tolist(),extra.tolist(),[0,1,2,3],offset=offset)
    assert point['variables']==8 and point['auxiliary_bits']==0
    assert verify_shared_leaf(point)['unit_pairs']==32


def test_cached_dyadic_tables_are_immutable_and_reused():
    from compiler.dyadic_coordinate_windows import _dyadic_tables
    first=_dyadic_tables(64);second=_dyadic_tables(64)
    assert first is second and all(not a.flags.writeable for a in first)


def test_dyadic_weighted_counters_are_exact_not_approximated_by_unit_population():
    for weights in([1,1,1,2],[1,1,2,2],[1,2,2,2],[1,1,1,4]):
        for flips in(0,3):
            q=penalty(4,[0,1,2,3],weights=weights,flips=flips)
            for w in range(128):
                count=sum(a*(((w>>j)&1)^(flips>>j&1))for j,a in enumerate(weights))
                assert scalar(q,7,w)==(count-(w>>4))**2


def test_quotient_cells_have_two_unique_outputs_and_no_parity_variable():
    for size in range(4,8):
        for flips in(0,1,(1<<size)-1):
            q=quotient_penalty(size,list(range(size)),flips=flips)
            zeros=[]
            for word in range(1<<(size+2)):
                count=sum(((word>>j)&1)^(flips>>j&1)for j in range(size))
                residual=count-2*(word>>size)
                value=scalar(q,size+2,word)
                assert value==residual*(residual-1)//2 and value>=0
                if not value:
                    assert word>>size==count//2
                    assert residual in(0,1)
                    zeros.append(word&((1<<size)-1))
            assert sorted(zeros)==list(range(1<<size))


@pytest.mark.parametrize('offset',range(4))
def test_root_counter_replaces_four_states_by_two_with_verified_high_orbit_relabeling(offset):
    q=penalty(5,[0,1,2,3],offset=offset);c,L,P=_zero_auxiliary_terms(q,8)
    L=[*L,0];L[6]+=1;L[8]+=1;P[6,8]=-2
    parent=dict(modulus=64,target=1,variables=9,auxiliary_bits=0,left_offset=(37+offset)%64,right_offset=45,
        left_weights=[3,61,9,17,32,63,14,60,16],right_weights=[42,52,56,48,32,0,16,0,16],
        coefficients=list(map(int,_zero_auxiliary_vector(c,L,P))))
    parent['verification']=verify_shared_leaf(parent)
    projected=prepare_projection(parent,[5,6,7,8],joint=True);prepared=projected['prepared']
    F=truths(projected['bits'],[0,1,2,3],offset=offset)[:,1:]
    R=(F-prepared['K']@F[prepared['pivots']])%64
    solutions=[solve_power_of_two_modular_linear_system(R.tolist(),prepared['residual_targets'][:,j].tolist(),64)for j in range(2)]
    extra=np.column_stack([s.particular for s in solutions])
    base=prepared['inverse']@(prepared['T'][prepared['pivots']]-F[prepared['pivots']]@extra)%64
    point=quotient_candidate(parent,projected,base.tolist(),extra.tolist(),[0,1,2,3],offset=offset)
    assert point['variables']==7
    point['verification']=verify_shared_leaf(point)
    assert point['verification']['unit_pairs']==32
    renamed=absorb_unused_by_free_high_orbit(point)
    assert renamed['variables']==7 and renamed['auxiliary_bits']==0
    assert verify_shared_leaf(renamed)['unit_pairs']==32
    if point['auxiliary_bits']:
        assert renamed['free_high_unit_relabeling']['original_arithmetic_labels_preserved']is False
        assert point['auxiliary_bits']>0  # The source was not mutated or merely relabeled as aux=0.


def test_free_high_relabeling_rejects_an_incomplete_claimed_zero_orbit():
    point=dict(modulus=8,variables=2,auxiliary_bits=1,left_weights=[4,0],right_weights=[4,0],
        left_offset=1,right_offset=1,coefficients=[0]*4,verification=dict(all_zero_words=[0]))
    with pytest.raises(ValueError,match='zero-complete'):
        absorb_unused_by_free_high_orbit(point)


def test_arithmetic_refit_does_not_confuse_nonquadratic_old_minimum_with_separator_infeasibility():
    from compiler.semantic_cell_replacement import prepare_arithmetic_projection
    # Q0 is AND(y,z,x). Add AND(y,z,a)+(1-x)*a and two fixed-zero
    # states. The exact minimum is Q0+(1-x)*y*z, genuinely cubic, but
    # Q0 ALONE is an exact new quadratic separator with the same zeros.
    L=[3,0,0,4,1,1]
    P={(1,2):2,(0,1):-2,(0,2):-2,(1,3):-2,(2,3):-2,(0,3):-1}
    parent=dict(modulus=8,target=1,variables=6,auxiliary_bits=4,left_offset=1,right_offset=1,
        left_weights=[0,2,4,0,0,0],right_weights=[0,2,4,0,0,0],
        coefficients=list(map(int,_zero_auxiliary_vector(0,L,P))))
    parent['verification']=verify_shared_leaf(parent)
    assert prepare_projection(parent,[3,4,5],joint=True)['status']=='exact_JOINT_energy_minimum_NOT_quadratic'
    arithmetic=prepare_arithmetic_projection(parent,[3,4,5])
    assert arithmetic['status']=='exact_arithmetic_projection_prepared'
    assert arithmetic['energy_feasibility_NOT_established']is True
    assert 'energy_coefficients'not in arithmetic
    alternate=dict(parent,variables=3,auxiliary_bits=1,left_weights=[0,2,4],right_weights=[0,2,4],
        coefficients=list(map(int,_zero_auxiliary_vector(0,[3,0,0],{(1,2):1,(0,1):-2,(0,2):-2}))))
    assert verify_shared_leaf(alternate)['unit_pairs']==4
