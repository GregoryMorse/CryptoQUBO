import json
import pytest
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_binary_controller_leaf,
    compile_shared_inverse_leaf,binary_unit_decoder_ports,bind_dyadic_binary_controller,metrics)
from scripts.regenerate_shared_inverse_leaf_catalog import regenerate


def test_binary128_variant_is_quality_tied_but_has_a_direct_controller():
    original=compile_shared_inverse_leaf(128)
    with pytest.raises(ValueError):binary_unit_decoder_ports(original,'right')
    leaf=compile_shared_binary_controller_leaf(128)
    assert leaf['variables']==7 and metrics(leaf)['maxQ']==2
    assert leaf['verification']['unit_pairs']==64
    assert len(binary_unit_decoder_ports(leaf,'right'))==6
    _,binding=bind_dyadic_binary_controller(leaf,77,5)
    assert binding['controller_modulo_adapter_variables']==0
    assert binding['other_decoder_adapter_compiled'] is False


def test_old_census_preserves_and_reverifies_binary_variants(tmp_path):
    original=json.loads(SHARED_CATALOG.read_text())
    # The regression is about variant preservation, not the unchanged
    # eight-million-assignment4096audit.
    original['entries']=[e for e in original['entries'] if e['modulus']==128]
    original['binary_controller_variants']=[e for e in original['binary_controller_variants'] if e['modulus']==128]
    output=tmp_path/'shared.json';output.write_text(json.dumps(original))
    census=tmp_path/'census.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[])))
    result=regenerate(census,output)
    assert result['binary_controller_variants']
    assert compile_shared_binary_controller_leaf(128,output)['variables']==7
    assert 'variant=binary-controller n=128 ' in output.with_suffix('.txt').read_text()
