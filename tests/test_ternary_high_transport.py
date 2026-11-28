import pytest
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf,compact_signed_unit27_leaf,midpoint_unit81_leaf
from sat_qubo.shared_inverse_leaf import transport_free_ternary_high,residues


@pytest.mark.parametrize('factory',[free_signed_unit9_leaf,compact_signed_unit27_leaf,midpoint_unit81_leaf])
@pytest.mark.parametrize('offset',[0,1,2])
def test_conditional_high_trit_transport_preserves_full_predicate_and_unit_coverage(factory,offset):
    parent=factory();delta=[0]*parent['variables'];delta[0]=1
    child=transport_free_ternary_high(parent,delta,offset_delta=offset)
    assert child['coefficients']==parent['coefficients']
    assert child['verification']['unit_pairs']==parent['verification']['unit_pairs']
    for word in range(1<<parent['variables']):
        bits=[word>>i&1 for i in range(parent['variables'])]
        a,b=residues(parent,bits);c,d=residues(child,bits)
        assert a*b%parent['modulus']==c*d%parent['modulus']


def test_transport_rejects_dependent_high_phase_or_missing_free_orbit():
    parent=free_signed_unit9_leaf()
    with pytest.raises(ValueError,match='free high orbit'):
        transport_free_ternary_high(parent,[0,1,0])
    bad=dict(parent,coefficients=(0,1,0,0,0,0,0))
    with pytest.raises(ValueError,match='free high orbit'):
        transport_free_ternary_high(bad,[0]*3)


def test_transport_preserves_inverse_predicate_even_when_invalid_products_change():
    # The decoder-only extra port is penalized, not hidden. Invalid raw
    # assignments need not have X==Y mod3; that condition is automatic on
    # either inverse relation and must not exclude this valid transport.
    parent=dict(modulus=9,target=1,variables=4,auxiliary_bits=0,
        left_offset=1,left_weights=(7,0,3,6),right_offset=1,right_weights=(7,1,6,3),
        coefficients=(0,1,0,0,0,0,0,0,0,0,0))
    child=transport_free_ternary_high(parent,[1,0,0,0]);changed=False
    for word in range(16):
        bits=[word>>i&1 for i in range(4)];a,b=residues(parent,bits);c,d=residues(child,bits)
        assert(a*b%9==1)==(c*d%9==1)
        changed|=a*b%9!=c*d%9
    assert changed and child['verification']['unit_pairs']==6


def test_shared_high_orbit_reuses_needed_data_ports_without_extra_variables():
    from scripts.probe_shared_prime_power_lift import conditional_geometry
    parent=free_signed_unit9_leaf()
    g=conditional_geometry(parent,prime=3,chart='balanced',domain='full_cube',center_child=True,shared_high_orbit=True)
    child=g['leaf'];assert child['variables']==7 and len(g['groups'])==18
    assert child['left_weights'][3:5]==(9,9) and child['right_weights'][3:5]==(18,18)
    # Vary just the input high trit. Its opposite contribution in Y makes
    # inverse feasibility independent of those two ports.
    for low in range(8):
        for gamma in range(4):
            outcomes=[]
            for high in range(4):
                word=low+(high<<3)+(gamma<<5);bits=[word>>i&1 for i in range(7)]
                a,b=residues(child,bits);outcomes.append(a*b%27==1)
            assert len(set(outcomes))==1


def test_shared_high_lift_has_an_exact_positive_mod9_control():
    from scripts.probe_shared_prime_power_lift import conditional_geometry,restore_full_cube
    from sat_qubo.modular_cache import _zero_auxiliary_vector
    parent=dict(modulus=3,target=1,variables=1,auxiliary_bits=0,
        left_offset=1,left_weights=(1,),right_offset=1,right_weights=(1,),coefficients=(0,0))
    g=conditional_geometry(parent,prime=3,chart='canonical',domain='full_cube',shared_high_orbit=True)
    # In this chart gamma0+gamma1=a. Both highest input bits are free.
    q=tuple(_zero_auxiliary_vector(0,[1,0,0,1,1],{(0,3):-2,(0,4):-2,(3,4):2}))
    leaf=restore_full_cube(g,q)
    assert leaf['variables']==5 and leaf['verification']['unit_pairs']==6
    assert len(leaf['verification']['all_zero_words'])==12
