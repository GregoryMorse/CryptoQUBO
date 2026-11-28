from itertools import product
import numpy as np
import pytest
from compiler.dyadic_boolean_dictionary import Boolean_dyadic_affine_family,scaled_Boolean_dyadic_family
from scripts.propose_dyadic_dictionary_bases import primitive_integer_annihilators,collective_proposals
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube


@pytest.mark.parametrize('modulus,bits',[
    (2,list(product((0,1),repeat=3))),
    (4,[[0,0],[1,0],[0,1]]),
    (8,list(product((0,1),repeat=2)))])
def test_full_rank_dyadic_dictionary_matches_every_coefficient_choice(modulus,bits):
    bits=np.array(bits,dtype=np.int64);B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));expected=set()
    for coefficients in product(range(modulus),repeat=B.shape[1]):
        values=B@np.asarray(coefficients)%modulus
        if np.all((values==0)|(values==1))and values[0]==0 and np.any(values):expected.add(tuple(values))
    actual,proof=Boolean_dyadic_affine_family(bits,modulus,batch=3)
    assert {tuple(v)for _,v in actual}==expected
    assert proof['coefficient_representations_complete']and proof['full_mod2_column_rank_verified']


def test_rank_deficient_mod2_module_is_not_given_a_false_completeness_claim():
    with pytest.raises(ValueError,match='full column rank modulo two'):
        Boolean_dyadic_affine_family(np.array([[0,0],[1,1],[0,0]],dtype=np.int64),8)


def test_integer_annihilator_is_exact_after_primitive_normalization():
    rows=np.array([[2,4,0,6],[0,2,4,0]],dtype=np.int64)
    H=primitive_integer_annihilators(rows,128)
    assert H.shape==(2,4)and not np.any(rows@H.T%128)


def test_dyadic_collective_projection_preserves_all_unit_pairs():
    # On NAE3, popcount-1 is already Boolean and labels both modulo4 units.
    parent=dict(modulus=4,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,2,2],right_weights=[2,2,2],coefficients=[-1,-1,-1,1,1,1,1])
    proposals,proof=collective_proposals(parent,trials=32,maximum=4)
    assert proof['full_mod2_column_rank_verified']and proposals
    for p in proposals:
        chart=canonical_chart(p);_,_,X,valid=cube(chart)
        assert all(valid[w]for w in chart['mapped_source_zero_words'])
        assert {int(X[w])for w in chart['mapped_source_zero_words']}=={1,3}
        assert p['quadraticity_NOT_assumed']and not p['separator_constructed']


def test_unit_dictionary_does_not_claim_to_include_scaled_order_two_parities():
    bits=np.array(list(product((0,1),repeat=2)),dtype=np.int64)
    family,_=Boolean_dyadic_affine_family(bits,8)
    parity=bits[:,0]^bits[:,1]
    assert not any(np.array_equal(truth,parity)for _,truth in family)
    assert np.array_equal((4*parity)%8,(4*bits.sum(axis=1))%8)


def test_scaled_dictionary_recovers_all_GF2_coordinates_at_their_exact_minimum_scale():
    from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
    bits=np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));module=compile_full_rank_power_two_quotient(B.tolist(),8)
    family,proof=scaled_Boolean_dyadic_family(bits,8,batch=3)
    assert len(family)==7 and proof['minimum_dyadic_scales_exact']
    for C,truth,scale,_ in family:
        assert np.array_equal(B@C%8,scale*truth%8)
        if scale>1:assert not module.contains((scale//2*truth).tolist())
    parity=bits[:,1]^bits[:,2]
    entry=next(row for row in family if np.array_equal(row[1],parity))
    assert entry[2]==4


def test_scaled_collective_search_reproduces_the_known_order_two_parity_quotient():
    from scripts.propose_scaled_dyadic_dictionary_bases import proposals
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    found,proof=proposals(parent,trials=64,maximum=4)
    assert found and proof['scaled_source_module_dictionary_complete']
    assert any(p['proposed_variables']==2 for p in found)
    for p in found:
        chart=canonical_chart(p);_,_,X,valid=cube(chart)
        assert all(valid[w]for w in chart['mapped_source_zero_words'])
        assert {int(X[w])for w in chart['mapped_source_zero_words']}=={1,3,5,7}


def test_exhaustive_scaled_fold_recovers_parity_without_a_unit_division():
    from scripts.propose_scaled_cyclic_decoder_folds import folds
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    proposals,proof=folds(parent)
    assert proposals and proof['fold_eligibility_enumeration_complete']
    assert proof['maximum_retired_columns_by_torsion_order'][2]==2
    for p in proposals:
        chart=canonical_chart(p);_,_,X,valid=cube(chart)
        assert p['proposed_variables']==2 and set(map(int,X[valid]))=={1,3,5,7}
