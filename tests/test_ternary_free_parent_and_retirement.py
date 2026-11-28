import pytest
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf,compact_signed_unit27_leaf
from sat_qubo.shared_inverse_leaf import quotient_candidate,verify_shared_leaf
from sat_qubo.modular_cache import load_modular_cache
from compiler.partial_alias_gauges import best_capped_gauge
from compiler.existential_literal_restriction import admissible_literals,restrict_literal
from scripts.probe_shared_prime_power_lift import conditional_geometry
from sat_qubo.shared_inverse_leaf import complement_shared_leaf


def test_zero_energy_mod9_parent_covers_every_unit_with_redundant_aliases():
    leaf=free_signed_unit9_leaf()
    assert leaf['coefficients']==(0,)*7
    assert leaf['variables']==leaf['physical_information_lower_bound']==3
    assert leaf['verification']['unit_pairs']==6
    assert len(leaf['verification']['all_zero_words'])==8


def test_optimal_unit27_chart_uses_a_single_Q1_relation_and_no_extra_state():
    leaf=compact_signed_unit27_leaf()
    assert leaf['variables']==leaf['physical_information_lower_bound']==5
    assert leaf['metrics']['maxQ']==1 and leaf['metrics']['quadratic_terms']==3
    assert leaf['verification']['unit_pairs']==18
    assert len(leaf['verification']['all_zero_words'])==24
    for a in(0,1):
        for b in(0,1):
            for c in(0,1):
                E=a-a*b-a*c+b*c
                assert E>=0
                if E==0:
                    assert(1-2*a)*(b-c)**2==b+c-2*a


def test_compact_unit27_lift_has_complete81_geometry_in_nine_coordinates():
    g=conditional_geometry(compact_signed_unit27_leaf(),chart='balanced',domain='full_cube',center_child=True)
    assert g['leaf']['variables']==9 and len(g['groups'])==54 and len(g['words'])==512


@pytest.mark.parametrize('shears',[0,1,2])
def test_centered_free_parent_lifts_keep_all_arithmetic_fibers(shears):
    g=conditional_geometry(free_signed_unit9_leaf(),chart='balanced',shears=shears,
                           domain='full_cube',center_child=True)
    assert g['leaf']['variables']==7+shears
    assert len(g['groups'])==18 and len(g['words'])==1<<(7+shears)
    assert g['parent_audit']['complete_cube_assignments']==8
    assert all((2*g['leaf'][s+'_offset']+sum(g['leaf'][s+'_weights']))%27==0 for s in('left','right'))


def fixture12():
    source=load_modular_cache('sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json')[81,1,False]
    return best_capped_gauge(quotient_candidate(81,source),cap=8)['candidate']


def test_existential_restriction_discards_some_zeros_but_no_arithmetic_pair():
    source=fixture12();audit=verify_shared_leaf(source)
    admissible=admissible_literals(source,audit)
    assert admissible==[dict(first=1,second=7,phase=0),dict(first=2,second=7,phase=0)]
    assert len(audit['all_zero_words'])==128
    for literal in admissible:
        leaf=restrict_literal(source,literal)
        fresh=verify_shared_leaf(leaf)
        assert leaf['variables']==11 and leaf['auxiliary_bits']==0
        assert fresh['unit_pairs']==54 and len(fresh['all_zero_words'])==96
        assert not admissible_literals(leaf,fresh)


def test_cannot_combine_individually_admissible_aliases_without_rechecking_groups():
    source=fixture12()
    a=restrict_literal(source,dict(first=1,second=7,phase=0))
    b=restrict_literal(a,dict(first=1,second=2,phase=0))
    with pytest.raises(ValueError,match='missing unit pairs'):
        verify_shared_leaf(b)


def test_decoder_only_source_aliases_follow_both_restriction_and_gauges():
    # Identity bookkeeping must survive even when a new energy intentionally
    # has NO polynomial identity to the original source.
    parent=dict(modulus=9,target=1,variables=3,auxiliary_bits=0,
        left_offset=2,left_weights=[1,2,3],right_offset=4,right_weights=[4,5,6],
        coefficients=[0]*7,decoder_source_aliases=[(i,0,1)for i in range(3)],
        source_polynomial_restriction_claimed=False)
    child=restrict_literal(parent,dict(first=0,second=2,phase=1))
    child=complement_shared_leaf(child,1)
    assert 'aliases'not in child and child['source_polynomial_restriction_claimed']is False
    for word in range(4):
        old=[base+(0 if i is None else sign*(word>>i&1))for i,base,sign in child['decoder_source_aliases']]
        for side in('left','right'):
            original=(parent[side+'_offset']+sum(w*b for w,b in zip(parent[side+'_weights'],old)))%9
            actual=(child[side+'_offset']+sum(w*(word>>i&1)for i,w in enumerate(child[side+'_weights'])))%9
            assert original==actual
