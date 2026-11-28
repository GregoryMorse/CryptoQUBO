import copy
import pytest
from scripts.probe_window_ANY_frontier import select,run,replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_ANY_portfolio_deduplicates_proven_unit_rescaling_symmetries():
    chart=compile_shared_inverse_leaf(13);other=copy.deepcopy(chart)
    other['left_offset']=2*other['left_offset']%13;other['right_offset']=7*other['right_offset']%13
    other['left_weights']=[2*w%13 for w in other['left_weights']]
    other['right_weights']=[7*w%13 for w in other['right_weights']]
    selected,inventory=select(dict(records=[dict(chart=chart),dict(chart=other)]),3)
    assert len(selected)==len(inventory)==1


def test_ANY_wrapper_replays_source_selection_and_integer_polish(tmp_path,monkeypatch):
    import scripts.probe_window_ANY_frontier as module
    monkeypatch.setattr(module,'ROOT',tmp_path)
    source=tmp_path/'source.json';atomic_json(source,dict(records=[dict(chart=compile_shared_inverse_leaf(13))]))
    result=run(source,tmp_path/'ANY.json',maximum=1,seconds=2)
    assert replay(result)['integer_ANY_positives_replayed']==1
    changed=copy.deepcopy(result);changed['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):replay(changed)
