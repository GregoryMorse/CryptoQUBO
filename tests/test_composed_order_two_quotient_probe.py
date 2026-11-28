import copy,json
from pathlib import Path
import pytest
import scripts.probe_composed_order_two_quotients as probe


def test_composed_probe_reconstructs_and_checks_a_positive(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    source=Path('source.json');source.write_text(json.dumps(dict(enrichment_plans=[dict(window_inventory=[dict(chart=parent)])])))
    result=probe.run(source,Path('result.json'),seconds=5)
    assert probe.replay(result)['integer_positives']==1
    assert result['records'][0]['candidate']['variables']==2
    changed=copy.deepcopy(result);changed['records'][0]['candidate']['left_offset']=3
    changed['records'][0]['candidate']['right_offset']=3
    with pytest.raises(ValueError,match='positive decoder changed'):probe.replay(changed)


def test_composed_probe_rejects_inventory_rebinding(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    source=Path('source.json');source.write_text(json.dumps(dict(enrichment_plans=[dict(window_inventory=[dict(chart=parent)])])))
    result=probe.run(source,Path('result.json'),seconds=5)
    changed=copy.deepcopy(result);changed['question_inventory'][0]['proof']['rank']=2
    with pytest.raises(ValueError,match='quotient changed'):probe.replay(changed)
