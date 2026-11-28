import json
from types import SimpleNamespace
import pytest
import scripts.search_promoted_star_carry as search


def test_selected_selector_completion_is_not_reported_as_all_selectors(monkeypatch,tmp_path):
    monkeypatch.setattr(search,'audited_active_core',lambda _:dict(modulus=8192,width=3))
    monkeypatch.setattr(search,'promoted_geometry',lambda _:dict(modulus=16384,columns=(0,0,0,0),
        span=SimpleNamespace(reduce=lambda _:(0,0)),carry=0))
    monkeypatch.setattr(search,'star_search',lambda *a,**kw:(None,dict(status='complete_star_up_to_six_no_match')))
    destination=tmp_path/'result.json'
    proof=search.run({},destination,maximum_gates=6,selectors=(1,3))
    assert proof['status']=='complete_selected_selectors_star_up_to_six_no_match'
    assert not proof['all_selectors_requested']
    assert [s['selector']for s in proof['selectors']]==[1,3]
    assert json.loads(destination.read_text())['requested_selectors']==[1,3]
    with pytest.raises(ValueError,match='distinct literal selector'):
        search.run({},destination,selectors=(1,1))
