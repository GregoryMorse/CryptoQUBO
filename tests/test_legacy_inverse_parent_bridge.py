import pytest
from sat_qubo.modular_cache import load_modular_cache
from scripts.seed_verified_disjoint_inverse_parents import literal_parent


def test_literal_legacy_bridge_preserves_complete_unit_semantics():
    entry=load_modular_cache()[5,1,False]
    parent=literal_parent(5,entry)
    assert parent['variables']==len(entry[2])+len(entry[3])
    assert parent['auxiliary_bits']==0 and parent['verification']['unit_pairs']==4
    assert parent['coefficients']==list(entry[6])
    assert parent['left_offset']==parent['right_offset']==0


def test_legacy_bridge_does_not_sneak_in_hidden_auxiliary_sources():
    entry=list(load_modular_cache()[5,1,False]);entry[7]=[object()]
    with pytest.raises(ValueError,match='zero-hidden'):literal_parent(5,entry)
