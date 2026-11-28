import numpy as np
import pytest
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.propose_Boolean_affine_decoder_merges import Boolean_affine_family,proposals_for_parent,hypothesis_words
from scripts.propose_signed_NAE_decoder_merges import proposals_for_parent as NAE_proposals
from scripts.probe_small_NAE_merge_charts import canonical_chart,chart_key
from tests.shared_inverse_ancestor_fixtures import ancestor17_Q2_10_variables
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_vector


def test_full_cube_dictionary_contains_only_input_literals_up_to_NOT():
    bits=((np.arange(8)[:,None]>>np.arange(3))&1)
    family,metadata=Boolean_affine_family(bits)
    assert len(family)==3 and metadata['coefficient_denominator']==1
    assert metadata['Boolean_function_enumeration_complete_in_source_affine_span']
    assert metadata['coefficient_representations_complete']
    assert {tuple(v)for a,v in family}=={tuple(bits[:,i])for i in range(3)}
    assert proposals_for_parent(free_signed_unit9_leaf())[0]==[]


def test_general_dictionary_contains_the_known_three_NAE_17_coordinate_functions():
    parent=ancestor17_Q2_10_variables()
    words=parent['verification']['all_zero_words']
    bits=((np.asarray(words)[:,None]>>np.arange(parent['variables']))&1)
    family,span=Boolean_affine_family(bits)
    functions={tuple(v)for a,v in family}
    known=NAE_proposals(parent)
    assert len(known)==3
    for p in known:
        j,k=p['merged_pair'];i=p['retained_control']
        z=1+(bits[:,i]^p['control_phase'])-bits[:,j]-(bits[:,k]^p['second_pair_phase'])
        assert tuple(1-z if z[0]else z)in functions
    # The canonical coefficient representation is NOT exhaustive when the
    # original coordinates are affinely dependent. Do not claim otherwise.
    assert span['affine_span_rank']==9 and not span['coefficient_representations_complete']
    proposed,metadata=proposals_for_parent(parent,maximum=96)
    assert proposed
    for p in proposed:
        assert p['proposed_variables']<parent['variables'] and p['quadraticity_NOT_assumed']
        assert canonical_chart(p)['construction_type'].startswith('Boolean_affine_')


def test_ANY_hypothesis_sections_keep_one_source_zero_per_unit():
    parent=free_signed_unit9_leaf();audit=parent['verification']
    for mode in('one_per_unit','complement_section'):
        words=hypothesis_words(parent,audit,mode)
        assert len(words)==6 and set(words)<=set(audit['all_zero_words'])
        assert len({(parent['left_offset']+sum(w*(word>>i&1)for i,w in enumerate(parent['left_weights'])))%9 for word in words})==6
        if mode=='complement_section':assert {w^7 for w in words}==set(words)
    with pytest.raises(ValueError,match='complete unit'):proposals_for_parent(parent,care_words=[0])


def test_arithmetic_sections_can_use_positive_energy_representations_without_claiming_old_zeros():
    parent=free_signed_unit9_leaf()
    # The two high-trit columns are OPPOSITE in this chart. Their00 and11
    # words are aliases; remove00, retaining11 for the same two unit pairs.
    parent['coefficients']=tuple(_zero_auxiliary_vector(1,[0,-1,-1],{(1,2):1}))
    audit=verify_shared_leaf(parent)
    assert len(audit['all_zero_words'])==6
    words=hypothesis_words(parent,audit,'arithmetic_section')
    assert len(words)==6 and not set(words)<=set(audit['all_zero_words'])
    with pytest.raises(ValueError,match='source zeros'):proposals_for_parent(parent,care_words=words)
    result,metadata=proposals_for_parent(parent,care_words=words,allow_arithmetic_words=True)
    assert result==[] # Three bits are already information-minimal for six units.
    assert metadata['Boolean_function_enumeration_complete_in_source_affine_span']
