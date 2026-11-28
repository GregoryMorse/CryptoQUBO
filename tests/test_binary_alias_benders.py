from itertools import product
import json
import pytest
from scripts.search_binary_alias_benders import binary_selector_cnf,forbid_tuple,restrict_alias_domains,run
from scripts.build_wire_retirement_slices import wire_words


def satisfies(clauses,positive):return all(any((v>0)==(abs(v) in positive) for v in c) for c in clauses)


def test_binary_encoding_covers_all_and_only_domain_choices_without_onehot_expansion():
    sizes=(1,2,3,5);groups,clauses=binary_selector_cnf(sizes);count=0
    for bits in product((0,1),repeat=sum(map(len,groups))):
        positive={i+1 for i,b in enumerate(bits) if b};valid=satisfies(clauses,positive)
        indices=[sum(1<<j for j,v in enumerate(g) if v in positive) for g in groups]
        assert valid==all(i<s for i,s in zip(indices,sizes));count+=valid
    assert count==30 and sum(map(len,groups))==6


def test_conflict_clause_forbids_exactly_the_supported_alias_tuple():
    groups,clauses=binary_selector_cnf((2,4,3));indices=(1,2,1);conflict=forbid_tuple(groups,indices,{0,2})
    for bits in product((0,1),repeat=sum(map(len,groups))):
        positive={i+1 for i,b in enumerate(bits) if b}
        if not satisfies(clauses,positive):continue
        chosen=[sum(1<<j for j,v in enumerate(g) if v in positive) for g in groups]
        assert satisfies([conflict],positive)==(not(chosen[0]==1 and chosen[2]==1))


def test_conditional_wire_freezes_only_required_pairs_and_drops_their_search_bits():
    domains=((0,1),(2,3));mask=7
    restricted=restrict_alias_domains(domains,mask,(7,))
    assert restricted==((0,),(2,3))
    groups,_=binary_selector_cnf(tuple(map(len,restricted)))
    assert sum(map(len,groups))==1
    # The fixed witness contributes no literal; the other choice remains live.
    assert forbid_tuple(groups,(0,1),{0,1})==[-1]
    assert forbid_tuple(groups,(0,1),{0})==[]
    with pytest.raises(ValueError,match='two different mandatory'):
        restrict_alias_domains(domains,mask,(0,1))
    with pytest.raises(ValueError,match='outside'):
        restrict_alias_domains(((0,),),mask,(3,))


def test_wire_consistent_subset_is_derived_from_the_full_unimodular_words():
    # Hidden bit is x0 AND x1. Wire hidden=x0 loses only projected word 1.
    source=dict(width=3,selected=(0,1,2,7))
    record=dict(case=dict(width=2,selected=(0,1,2,3)),derivations=[dict(
        kept_old_axes=(0,1),retired_axes=(2,),pivots=(0,),forms=((0,(1,0,0)),))])
    assert wire_words(source,record,0,0)==(0,2,3)
    assert wire_words(source,record,0,1)==(1,)


def test_complete_alias_engine_produces_only_native_positive_without_export_on_control(tmp_path):
    gp=pytest.importorskip('gurobipy');pytest.importorskip('pysat.solvers')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=dict(width=4,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32,32),right_weights=(2,4,0,0),
        selected=tuple(w for w in range(16) if (w>>2&1)==(w>>3&1)))
    source=tmp_path/'source.json';source.write_text(json.dumps(dict(source_face_sha256='control',cases=[dict(id='control',case=case,target_counted_variables=14)])))
    result=run(source,tmp_path/'report.json',seconds=30,iterations=8,counted_export=False)
    assert result['status']=='verified_integer_native_control_NOT_counted_export'
    assert result['selector_bits']==2 and result['mandatory_inherited_zeros']==0
    assert not result['public_catalog_mutated'] and result['physical_auxiliary_bits']==0


def test_wire_conditional_engine_labels_its_stricter_scope_on_a_positive_control(tmp_path):
    import hashlib
    gp=pytest.importorskip('gurobipy');pytest.importorskip('pysat.solvers')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=dict(width=4,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32,32),right_weights=(2,4,0,0),
        selected=(0,1,14,15))
    record=dict(id='conditional-control',case=case,target_counted_variables=14,derivations=[dict(
        kept_old_axes=(0,1,2,3),retired_axes=(4,),pivots=(0,),forms=((0,(1,0,0,0,0)),))])
    source_case=dict(width=5,selected=(0,1,30,31))  # hidden bit equals x1
    source=tmp_path/'source.json';wire_path=tmp_path/'wires.json'
    source.write_text(json.dumps(dict(source_face_sha256='control',source_case=source_case,cases=[record])))
    mandatory=wire_words(source_case,record,0,0)
    assert mandatory==(0,15)
    wire_path.write_text(json.dumps(dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),slices=[dict(
        case_index=0,axis=0,phase=0,matched_zero_words=mandatory,
        partial_coefficients=(1,1,1,1,-2,0,0,0,0,-2,0))])))
    result=run(source,tmp_path/'report.json',seconds=30,iterations=8,counted_export=False,wire_slices=wire_path)
    assert result['status']=='verified_integer_native_control_NOT_counted_export'
    assert result['mandatory_inherited_zeros']==2 and result['selector_bits']==1
    assert not result['all_native_aliases_allowed'] and not result['public_catalog_mutated']
