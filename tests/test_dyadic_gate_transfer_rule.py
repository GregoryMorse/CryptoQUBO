import numpy as np
import pytest
from compiler.dyadic_extension_census import low_port_majority_specs
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family


def test_weight_defined_transfer_survives_port_units_NOTs_and_port_swap():
    parent = dict(modulus=32, variables=5, left_weights=[5,7,9,16,8], right_weights=[2,4,8,0,0])
    expected = [dict(kind='majority3', axes=[0,1,3])]
    assert low_port_majority_specs(parent) == expected
    changed = dict(parent, left_weights=[(-3*w)%32 for w in parent['left_weights']],
                   right_weights=[(5*w)%32 for w in parent['right_weights']])
    assert low_port_majority_specs(changed) == expected
    assert low_port_majority_specs(dict(parent,left_weights=parent['right_weights'],right_weights=parent['left_weights'])) == expected
    order = [3,0,4,1,2]
    permuted = dict(parent,left_weights=[parent['left_weights'][i]for i in order],right_weights=[parent['right_weights'][i]for i in order])
    assert low_port_majority_specs(permuted) == [dict(kind='majority3',axes=[0,1,3])]


def test_scaled_enrichment_dictionary_at_new_16_coordinate_boundary_is_complete():
    bits = np.vstack((np.zeros((1,16),dtype=np.int64),np.eye(16,dtype=np.int64)))
    family, metadata = scaled_Boolean_dyadic_family(bits,4)
    assert len(family) == (1<<16)-1
    assert metadata['minimum_scale_counts'] == {1:(1<<16)-1}


def test_transfer_rule_rejects_non_dyadic_source():
    with pytest.raises(ValueError):
        low_port_majority_specs(dict(modulus=23,variables=2,left_weights=[1,2],right_weights=[3,4]))
