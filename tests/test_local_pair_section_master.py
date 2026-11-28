import pytest
from compiler.local_pair_section_master import prepare,chosen_words,local_clause


def toy():
    # Every odd residue is its own inverse modulo8. The duplicate top
    # weights produce two local representatives for each of four units.
    return dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
                left_weights=[2,4,4],right_weights=[2,4,4])


def test_matching_factors_exponentially_many_unit_choices_into_local_rules():
    p=prepare(toy())
    assert p['axes']==[1,2]and p['edges']==[(0,3),(1,2)]
    assert p['possible_local_rules']==4 and p['unrestricted_ANY_equivalence_claimed']is False
    selected=chosen_words(p,{p['variables'][0],p['variables'][1]})
    assert len(selected)==4


def test_local_cut_projects_only_literal_selected_zero_words():
    p=prepare(toy());selected=chosen_words(p,{p['variables'][0],p['variables'][1]})
    proof=dict(zero_rows=selected[:2])
    assert local_clause(p,selected,proof)==[-p['variables'][0]]
    with pytest.raises(ValueError):local_clause(p,selected,dict(zero_rows=[7]))


def test_nonpair_native_fibers_do_not_get_an_unsound_local_rule_reduction():
    chart=toy();chart.update(variables=4,left_weights=[2,4,4,4],right_weights=[2,4,4,4])
    with pytest.raises(ValueError):prepare(chart)


def test_context_bit_refines_the_rule_space_without_claiming_general_ANY():
    p=prepare(toy(),context_axes=[0])
    assert p['context_axes']==[0]and p['ambiguous_axes']==[1,2]
    assert len(p['edges'])==4 and p['possible_local_rules']==16
    with pytest.raises(ValueError):prepare(toy(),context_axes=[1])


def test_prior_numerical_or_forged_conflict_is_not_trusted():
    from compiler.local_pair_section_master import solve
    bad=dict(proof=dict(gap_rows=[],gap_weights=[],zero_rows=[0],zero_weights=[1],strict_integer_contradiction=1))
    with pytest.raises(ValueError):solve(toy(),None,seconds=1,seed_conflicts=[bad])


def test_native_cut_is_reprojected_when_one_selector_splits_by_context():
    old=prepare(toy());new=prepare(toy(),context_axes=[0])
    proof=dict(zero_rows=[0,1])
    assert local_clause(old,[0,1],proof)==[-old['variables'][0]]
    projected=local_clause(new,[0,1],proof)
    assert projected==sorted([-new['variables'][0],-new['variables'][4]])
    assert len(projected)==2


def test_semantic_contexts_select_zeros_without_adding_physical_wires():
    native=dict(modulus=4,target=1,variables=2,auxiliary_bits=1,left_offset=1,right_offset=1,
                left_weights=[2,0],right_weights=[2,0])
    p=prepare(native,paired=True,unit_context_bits=[('left',1)])
    assert p['unit_context_bits']==[['left',1]]and p['context_axes']==[]
    assert p['selector_contexts_are_NOT_new_physical_variables']is True
    assert p['possible_local_rules']==2 and native['variables']==2
    for a,b in p['edges']:
        assert a>>1==b>>1  # semantic bit agrees within every native unit fiber
    with pytest.raises(ValueError):prepare(native,paired=True,unit_context_bits=[('left',0)])
    with pytest.raises(ValueError):prepare(native,paired=True,unit_context_bits=[('left',2)])


def test_every_dyadic_unit_context_bit_has_exact_complement_transport():
    for r in range(2,9):
        for a in range(1,1<<r,2):
            opposite=(-a)%(1<<r)
            for j in range(1,r):
                assert (a>>j&1)!=(opposite>>j&1)
                assert (pow(a,-1,1<<r)>>j&1)!=(pow(opposite,-1,1<<r)>>j&1)
