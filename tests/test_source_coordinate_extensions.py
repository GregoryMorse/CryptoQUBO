import copy
import pytest
from scripts.search_source_coordinate_extensions import extensions,run,replay
from scripts.propose_minimum_support_dictionary import source_dictionary
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_extensions_preserve_all_parent_units_with_nonzero_new_decoder_role():
    parent=compile_shared_inverse_leaf(13);data=source_dictionary(parent)
    points=list(extensions(parent,data))
    assert len(points)==data[1].shape[1]-parent['variables']
    for point in points:
        chart=point['chart']
        assert chart['variables']==parent['variables']+1
        assert all(a or b for a,b in zip(chart['left_weights'],chart['right_weights']))
        assert len(chart['mapped_source_zero_words'])==len(verify_shared_leaf(parent)['all_zero_words'])
        assert point['readout_nullity']>=1


def test_control_extension_is_independently_replayed_and_provenance_is_enforced(tmp_path):
    report=run(13,tmp_path/'extensions.json',seconds=20,maximum=128,polish_seconds=.5)
    assert report['records']and report['all_available_extensions_tested']
    assert report['independent_replay']['integer_positive_extensions_replayed']>=1
    changed=copy.deepcopy(report)
    changed['records'][0]['selected_readout_weights'][0][0]^=1
    with pytest.raises(ValueError,match='provenance'):replay(changed)
