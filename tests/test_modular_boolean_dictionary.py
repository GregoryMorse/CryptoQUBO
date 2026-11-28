from itertools import product
import numpy as np
import pytest
from compiler.modular_boolean_dictionary import (
    Boolean_modular_affine_family,rref_mod_prime,nullspace_mod_prime,independent_column_readout)
from scripts.propose_Boolean_affine_decoder_merges import Boolean_affine_family,proposals_for_parent
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube
from sat_qubo.modular_cache import _zero_auxiliary_vector


def test_wrapped_popcount_is_a_strict_extension_of_real_affine_coordinates():
    bits=np.array([row for row in product((0,1),repeat=4)if sum(row)in(0,1,3,4)],dtype=np.int64)
    wanted=(bits.sum(axis=1)%3).astype(np.int8)
    wanted^=wanted[0]
    real,_=Boolean_affine_family(bits)
    modular,metadata=Boolean_modular_affine_family(bits,3)
    assert not any(np.array_equal(v,wanted)for _,v in real)
    assert any(np.array_equal(v,wanted)for _,v in modular)
    assert metadata['coefficient_representations_complete']
    assert metadata['pivot_Boolean_patterns']==32


@pytest.mark.parametrize('prime,bits',[
    (3,[[0,0],[1,1]]),
    (3,[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,1,1]]),
    (5,[[0,0],[0,1],[1,0],[1,1]])])
def test_modular_dictionary_matches_exhaustive_small_coefficient_enumeration(prime,bits):
    bits=np.array(bits,dtype=np.int64);B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits))
    expected=set()
    for c in product(range(prime),repeat=B.shape[1]):
        values=B@np.array(c)%prime
        if np.all((values==0)|(values==1))and values[0]==0 and np.any(values):expected.add(tuple(values))
    family,metadata=Boolean_modular_affine_family(bits,prime,batch=3)
    assert {tuple(v)for _,v in family}==expected
    assert len(family)==len(expected)
    assert metadata['coefficient_representations_complete']==(metadata['affine_span_rank']==B.shape[1])


def test_full_cube_has_only_input_literals_up_to_NOT():
    bits=np.array(list(product((0,1),repeat=4)),dtype=np.int64)
    family,_=Boolean_modular_affine_family(bits,7)
    assert {tuple(v)for _,v in family}=={tuple(bits[:,i])for i in range(4)}


def test_wide_source_requires_explicit_rank_and_output_caps():
    bits=np.pad(np.array(list(product((0,1),repeat=3)),dtype=np.int64),((0,0),(0,13)))
    with pytest.raises(ValueError,match='coordinate guard'):Boolean_modular_affine_family(bits,53)
    with pytest.raises(ValueError,match='explicit Boolean-function'):Boolean_modular_affine_family(bits,53,maximum_rank=17)
    family,proof=Boolean_modular_affine_family(bits,53,maximum_rank=17,maximum_functions=32)
    assert proof['affine_span_rank']==4 and len(family)==3
    with pytest.raises(ValueError,match='function cap'):
        Boolean_modular_affine_family(bits,53,maximum_rank=17,maximum_functions=2)


@pytest.mark.parametrize('modulus',[1,4,9,15,4096])
def test_non_fields_are_rejected_instead_of_inverting_nonunits(modulus):
    with pytest.raises(ValueError,match='prime field'):
        Boolean_modular_affine_family(np.array([[0],[1]]),modulus)


def test_projection_preserves_every_unit_pair_without_claiming_energy_projection():
    # NAE on three bits; x=y=popcount mod3. All six old zeros are valid units.
    parent=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,source_variables=6,
        left_offset=0,right_offset=0,left_weights=[1,1,1],right_weights=[1,1,1],
        coefficients=_zero_auxiliary_vector(2,[-2,-2,-2],{(0,1):2,(0,2):2,(1,2):2}))
    proposals,metadata=proposals_for_parent(parent,modular_coefficients=True)
    assert metadata['coefficient_field_modulus']==3 and proposals
    assert any(p['proposed_variables']==1 for p in proposals)
    for p in proposals:
        chart=canonical_chart(p);_,_,X,valid=cube(chart)
        assert all(valid[w]for w in chart['mapped_source_zero_words'])
        assert {int(X[w])for w in chart['mapped_source_zero_words']}=={1,2}
        assert p['quadraticity_NOT_assumed'] and not p['separator_constructed']


def test_modular_row_elimination_certifies_the_inverse_minor_exactly():
    matrix=np.array([[1,2,3],[2,4,1],[1,0,1]])
    reduced,pivots=rref_mod_prime(matrix,5)
    for i,p in enumerate(pivots):
        assert reduced[i,p]==1 and np.count_nonzero(reduced[:,p])==1


def test_nullspaces_and_independent_readouts_are_exact_not_real_relaxations():
    A=np.array([[1,2,3],[2,3,1]])
    N=nullspace_mod_prime(A,5)
    assert N.shape==(1,3) and not np.any(A@N.T%5)
    columns=np.array([[1,2],[2,4],[0,1]])
    coefficients=np.array([[2,4],[3,1]])
    targets=columns@coefficients%5
    assert np.array_equal(independent_column_readout(columns,targets,5),coefficients)
    targets[1,0]=(targets[1,0]+1)%5
    assert independent_column_readout(columns,targets,5)is None


def test_collective_dictionary_basis_preserves_NAE_unit_labels():
    from scripts.propose_modular_dictionary_bases import collective_proposals
    parent=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,source_variables=6,
        left_offset=0,right_offset=0,left_weights=[1,1,1],right_weights=[1,1,1],
        coefficients=_zero_auxiliary_vector(2,[-2,-2,-2],{(0,1):2,(0,2):2,(1,2):2}))
    words=[1,2,3,4,5,6]
    proposals,metadata=collective_proposals(parent,words,trials=32,maximum=8)
    assert proposals and not metadata['projection_enumeration_complete']
    for proposal in proposals:
        chart=canonical_chart(proposal);_,_,X,valid=cube(chart)
        assert all(valid[w]for w in chart['mapped_source_zero_words'])
        assert {int(X[w])for w in chart['mapped_source_zero_words']}=={1,2}
        assert proposal['proposed_variables']<3 and proposal['quadraticity_NOT_assumed']
