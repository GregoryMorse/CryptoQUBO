import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,residues,verify_shared_leaf
from scripts.probe_shared_prime_power_lift import binary_control,conditional_geometry,restore_full_cube,separate_complete_cube


@pytest.mark.parametrize('chart',['canonical','balanced'])
def test_243_lift_has_complete_729_unit_geometry(chart):
    parent=compile_shared_inverse_leaf(243,coefficient_cap=3)
    g=conditional_geometry(parent,chart=chart)
    assert g['leaf']['variables']==18 and g['leaf']['auxiliary_bits']==0
    assert len(g['groups'])==486 and len(g['words'])==16*len(parent['verification']['all_zero_words'])
    assert g['matrix'].nbytes<2**20
    assert all(len(rows)>0 for rows in g['groups'].values())
    assert g['leaf']['uniform_linear_recurrence_proved'] is False


def test_binary_control_repairs_outside_parent_domain_exactly():
    g=conditional_geometry(binary_control(),prime=2)
    q=[0]*11;q[2]=q[3]=1;q[9]=-2
    child=restore_full_cube(g,tuple(q))
    assert child['parent_penalty_multiplier']==1
    assert child['verification']['complete_cube_assignments']==16
    assert child['verification']['unit_pairs']==2 and child['metrics']['maxQ']==2
    assert verify_shared_leaf(child)['status']=='verified'


def test_unsound_conditional_polynomial_cannot_be_restored():
    g=conditional_geometry(binary_control(),prime=2)
    with pytest.raises(ValueError,match='unsound conditional'):
        restore_full_cube(g,tuple([0]*11))
    q=[0]*11;q[-1]=1
    with pytest.raises(ValueError,match='no zero witness'):
        restore_full_cube(g,tuple(q))


@pytest.mark.parametrize('prime',[2,3])
@pytest.mark.parametrize('shears',[1,2])
def test_orbit_digits_preserve_conditional_inverse_predicate(prime,shears):
    parent=binary_control() if prime==2 else compile_shared_inverse_leaf(3)
    base=conditional_geometry(parent,prime=prime)
    lifted=conditional_geometry(parent,prime=prime,shears=shears)
    mask=(1<<base['leaf']['variables'])-1
    old_invalid={int(w):int(v) for w,v in zip(base['words'],base['invalid'])}
    assert all(int(v)==old_invalid[int(w)&mask] for w,v in zip(lifted['words'],lifted['invalid']))
    assert lifted['leaf']['auxiliary_bits']==0
    assert len(lifted['groups'])==len(base['groups'])
    assert lifted['leaf']['left_weights'][-shears:]==(parent['modulus'],)*shears
    assert all(lifted['leaf']['right_weights'][-i]%parent['modulus']==0 for i in range(1,shears+1))


def test_full_cube_mode_does_not_restrict_to_parent_zero_chart():
    parent=compile_shared_inverse_leaf(3)
    g=conditional_geometry(parent,domain='full_cube')
    assert len(g['words'])==1<<g['leaf']['variables']
    assert np.array_equal(g['words'],np.arange(1<<g['leaf']['variables']))
    assert g['leaf']['search_domain']=='full_cube'
    assert g['complete_parent_semantically_valid_words']==2
    control=conditional_geometry(binary_control(),prime=2,domain='full_cube')
    q=(-1,-1,1,1,0,0,0,0,0,-2,2)
    child=restore_full_cube(control,q)
    assert child['parent_penalty_multiplier']==0
    assert child['metrics']['maxQ']==2
    assert child['verification']['unit_pairs']==2


def test_full_cube_dense_diagnostic_memory_guard():
    with pytest.raises(ValueError,match='limited to18'):
        conditional_geometry(compile_shared_inverse_leaf(243,coefficient_cap=3),shears=1,domain='full_cube')


def test_semantic_parent_master_admits_every_parent_representation():
    parent=compile_shared_inverse_leaf(243,coefficient_cap=3)
    n=parent['variables']
    g=conditional_geometry(parent,domain='semantic_parent')
    expected=set()
    for w in range(1<<n):
        a,b=residues(parent,tuple(w>>i&1 for i in range(n)))
        if a*b%243==1:
            expected.add(w)
    assert g['complete_parent_semantically_valid_words']==len(expected)
    assert sorted(map(int,g['words']))==sorted(w|(h<<n) for w in expected for h in range(16))
    assert len(expected)>len(parent['verification']['all_zero_words'])
    assert sum(len(rows) for rows in g['groups'].values())==int((g['invalid']==0).sum())
    assert len(g['groups'])==486
    assert g['matrix'].nbytes<6*2**20


def test_streaming_cube_oracle_catches_outside_semantic_domain_zeros():
    g=conditional_geometry(binary_control(),prime=2,domain='semantic_parent')
    assert len(g['words'])==4
    q=(0,0,1,1,0,0,0,0,0,-2,0)
    violations,count=separate_complete_cube(g['leaf'],q,exact=True)
    assert count==6 and len(violations)==6
    with pytest.raises(ValueError,match='false semantic zero'):
        restore_full_cube(g,q)
    correct=(-1,-1,1,1,0,0,0,0,0,-2,2)
    assert separate_complete_cube(g['leaf'],correct,exact=True)==([],0)
    assert restore_full_cube(g,correct)['parent_penalty_multiplier']==0
