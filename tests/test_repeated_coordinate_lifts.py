import copy
import pytest
from scripts.probe_repeated_coordinate_lifts import source_context,clone_data,clone_chart,run,replay
from scripts.probe_small_NAE_merge_charts import integer_candidate
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_repeated_decoder_coordinates_have_a_constructive_nonnegative_exact_seed():
    parent=compile_shared_inverse_leaf(13);context=source_context(parent)
    truth,W,offsets,decoded,q,care=clone_data(parent,context,[0,0])
    chart=clone_chart(parent,[0,0],W,offsets,care);point=integer_candidate(chart,q)
    assert point['variables']==7 and point['auxiliary_bits']==0
    assert point['verification']['all_zero_words']==care and len(care)==12


def test_field_readout_mode_does_not_silently_accept_composite_moduli():
    parent=dict(compile_shared_inverse_leaf(13),modulus=9)
    with pytest.raises(ValueError,match='prime source'):source_context(parent)


def test_small_repeat_probe_replays_before_polish_seed_and_rejects_tampering(tmp_path,monkeypatch):
    import scripts.probe_repeated_coordinate_lifts as module
    monkeypatch.setattr(module,'ROOT',tmp_path)
    source=tmp_path/'source.json';atomic_json(source,dict(records=[dict(candidate=compile_shared_inverse_leaf(13))]))
    result=run(source,tmp_path/'lifts.json',minimum=1,maximum=1,seconds=10,variants=1,polish_seconds=.2,cases=2)
    assert replay(result)['constructive_integer_seeds_replayed']==2
    changed=copy.deepcopy(result)
    changed['records'][0]['constructed_integer_seed']['coefficients']=list(changed['records'][0]['constructed_integer_seed']['coefficients'])
    changed['records'][0]['constructed_integer_seed']['coefficients'][0]+=1
    with pytest.raises(ValueError,match='seed changed'):replay(changed)
