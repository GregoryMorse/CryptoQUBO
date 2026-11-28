import numpy as np
import pytest

from compiler.enriched_dyadic_dictionary import enriched_dictionary
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
from scripts.probe_dyadic_coordinate_windows import compile_windows


def parent():
    return dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)


def test_majority_enrichment_upgrades_parity_without_counting_hidden_output_bit():
    data=enriched_dictionary(parent(),dict(kind='majority3',axes=[0,1,2]),extra_columns=16)
    bits,C,truth,T,scales,meta=data
    parity=np.bitwise_xor.reduce(bits,axis=1);found=np.flatnonzero(np.all(truth==parity[:,None],axis=0))
    assert len(found)==1 and scales[found[0]]==1
    old,_=scaled_Boolean_dyadic_family(bits,8)
    assert next(scale for coefficient,t,scale,support in old if np.array_equal(t,parity))==4
    assert meta['additional_source_basis_dictionary_indices']==[3]
    assert T.shape==(5,2)and not T[-1].any()
    assert meta['enrichment_basis_dimension_is_NOT_an_emitted_auxiliary']


def test_enriched_window_cancels_extra_basis_row_and_preserves_true_unit_labels():
    data=enriched_dictionary(parent(),dict(kind='majority3',axes=[0,1,2]),extra_columns=16)
    inventory,stats=compile_windows(parent(),data,extra_columns=16,per_window=0)
    assert stats['independent_nonlinear_source_basis_dimensions']==1
    assert inventory
    for row in inventory:
        chart=row['chart'];assert chart['variables']<3 and chart['auxiliary_bits']==0
        assert all(a or b for a,b in zip(chart['left_weights'],chart['right_weights']))
        for word in chart['mapped_source_zero_words']:
            x=(chart['left_offset']+sum(v for i,v in enumerate(chart['left_weights'])if word>>i&1))%8
            y=(chart['right_offset']+sum(v for i,v in enumerate(chart['right_weights'])if word>>i&1))%8
            assert x*y%8==1


def test_enrichment_refuses_nonindependent_coordinate_and_invalid_gate():
    with pytest.raises(ValueError):enriched_dictionary(parent(),dict(kind='XOR2',axes=[0,1]))
    with pytest.raises(ValueError):enriched_dictionary(parent(),dict(kind='AND2',axes=[0,0]))
