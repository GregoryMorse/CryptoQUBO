import numpy as np
import pytest
from scripts.search_free_parent_semantic_cell import (counter_control,dyadic_case,
    selected_words,energy_grid,exact_audit,cheaper_codes,search,
    force_only_semantically_implied_majorities,repair_semantic_domain)
from scripts.polish_streaming_fixed_leaf import features


def counter_q():
    weights=(1,1,1,-1,-2)
    return tuple([w*w for w in weights]+[2*weights[i]*weights[j] for i in range(5) for j in range(i+1,5)]+[0])


@pytest.mark.parametrize('integer',[True,False])
def test_split_oracle_equals_independent_truth_features(integer):
    case=counter_control();rng=np.random.default_rng(31);q=rng.integers(-9,10,size=16)
    if not integer:q=q*.137
    codes=np.tile(np.arange(4),8);raw=np.repeat(np.arange(8),4)
    words=(raw+(codes<<3)).astype(np.uint64);_,matrix=features(words,5)
    assert np.allclose(energy_grid(case,q).ravel(),matrix@q)


def test_counter_audit_rejects_missing_semantics_false_zeros_and_nonintegers():
    case=counter_control();q=counter_q();audit=exact_audit(case,q)
    assert audit['assignments']==32 and audit['covered_parent_rows']==8 and len(audit['zero_words'])==8
    bad=list(q);bad[-1]=1
    with pytest.raises(ValueError,match='missing'):exact_audit(case,bad)
    with pytest.raises(ValueError,match='separation'):exact_audit(case,[0]*16)
    with pytest.raises(ValueError,match='integer certificate'):exact_audit(case,[float(v) for v in q])


@pytest.mark.parametrize('replacement,state_width',[('none',9),('parity',10),('carry',11)])
def test_free_dyadic_semantics_include_old_chart_and_many_other_parents(replacement,state_width):
    case=dyadic_case(replacement);p=np.arange(256);words=selected_words(case,case['initial'])
    assert case['n']==8+state_width and case['valid'].shape==(256,1<<state_width)
    assert np.all(case['valid'][p,case['initial']])
    assert np.all(case['valid'].sum(axis=1)>2)
    # Complete eight-lift derivation, independent of coefficient feasibility.
    fixed=case['embedding'];statecodes=case['initial']
    state=((statecodes[:,None]>>np.arange(state_width))&1)
    low_x=(1+case['raw_bits']@np.asarray(fixed['left'][:8])+state@np.asarray(fixed['left'][11:]))%4096
    low_y=1+case['raw_bits']@np.asarray(fixed['right'][:8])
    for h in range(8):assert np.all((low_x-512*h)*(low_y+512*h)%4096==1)
    assert len(set(map(int,words)))==256


def test_cheaper_codes_never_choose_an_invalid_semantic_state():
    case=counter_control();e=np.arange(32,dtype=float).reshape(8,4);selection=case['initial']
    updated,valid=cheaper_codes(case,e,selection)
    assert np.all(case['valid'][np.arange(8),updated])
    assert np.isinf(valid[~case['valid']]).all()


def test_licensed_lazy_full_semantic_counter_control(tmp_path):
    pytest.importorskip('gurobipy')
    result=search(tmp_path/'control.json',seconds=10,control=True)
    assert result['status']=='verified_control'
    assert result['result']['cell_audit']['assignments']==32


@pytest.mark.parametrize('replacement',['none','parity','carry'])
def test_only_semantically_forced_two_majorities_are_factored(replacement):
    case=force_only_semantically_implied_majorities(dyadic_case(replacement))
    assert [g['state_bit'] for g in case['semantic_forced_majorities']]==[0,1]
    assert int(case['active_domain'].sum())==(1<<(case['n']-2))
    assert np.all(case['domain_energy'][case['valid']]==0)
    # All allowed representations retained, including non-old parent states.
    assert np.all(case['active_domain'][case['valid']])


def test_domain_repair_is_exact_and_adds_no_variables():
    case=force_only_semantically_implied_majorities(counter_control());q=counter_q()
    assert len(case['semantic_forced_majorities'])==1
    bare=tuple(a-100*b for a,b in zip(q,case['domain_coefficients']))
    with pytest.raises(ValueError,match='separation'):exact_audit(case,bare)
    repaired,weight=repair_semantic_domain(case,bare)
    assert weight>0 and len(repaired)==len(q)
    assert exact_audit(case,repaired)['covered_parent_rows']==8


def test_licensed_semantic_domain_counter_control(tmp_path):
    pytest.importorskip('gurobipy')
    result=search(tmp_path/'domain_control.json',seconds=10,control=True,semantic_domain=True)
    assert result['status']=='verified_control'
    assert len(result['result']['cell_audit']['semantic_forced_majorities'])==1


def test_existing_23_bit_architecture_is_a_real_large_positive_control():
    case=force_only_semantically_implied_majorities(dyadic_case('original'))
    assert case['n']==20 and len(case['embedding']['left'])==23
    assert exact_audit(case,case['known_coefficients'])['covered_parent_rows']==256
    assert len(case['semantic_forced_majorities'])==2


def test_licensed_chunked_one_shot_counter_control(tmp_path):
    pytest.importorskip('gurobipy')
    result=search(tmp_path/'one_shot.json',seconds=10,control=True,semantic_domain=True,one_shot=True)
    assert result['status']=='verified_control'
    assert result['result']['all_active_constraints_installed']
    assert result['result']['active_semantic_domain_assignments']==16
    assert 16<=result['result']['separated_rows']<=32
    assert result['result']['post_feasibility_polish_full_cube']
    assert result['result']['cell_audit']['assignments']==32
