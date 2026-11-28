import copy,json
from pathlib import Path
import pytest
import scripts.compare_native_ANY_methods as comparison


@pytest.mark.parametrize('method',['indicator','energy','sat_lp'])
def test_existing_cap_free_methods_share_exact_source_and_positive_checks(tmp_path,monkeypatch,method):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(comparison,'ROOT',tmp_path)
    chart=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    source=Path('source.json');source.write_text(json.dumps(dict(records=[dict(chart=chart)])))
    report=comparison.run(source,Path('result.json'),method,0,seconds=2)
    assert comparison.replay(report)['integer_positives']==1
    bad=copy.deepcopy(report);bad['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):comparison.replay(bad)


def test_saved_numeric_partial_anchors_are_repair_constraints_not_a_fake_leaf(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(comparison,'ROOT',tmp_path)
    chart=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    source=Path('source.json');source.write_text(json.dumps(dict(records=[dict(chart=chart)])))
    comparison.run(source,Path('energy.json'),'energy',0,seconds=2)
    result=comparison.run(source,Path('repair.json'),'indicator',0,seconds=2,
        partial_source=Path('energy.json'),optional_anchors=2)
    assert comparison.replay(result)['integer_positives']==1
    assert len(result['records'][0]['direct_ANY_result']['additional_required_zero_words'])==2
    bad=copy.deepcopy(result);bad['partial_anchor_optional_limit']=1
    with pytest.raises(ValueError,match='anchor face changed'):comparison.replay(bad)
    phase=comparison.run(source,Path('phase.json'),'sat_lp',0,seconds=2,
        partial_source=Path('energy.json'),optional_anchors=2)
    assert comparison.replay(phase)['integer_positives']==1
    assert phase['partial_phase_hints_do_NOT_restrict_ANY_search']
    assert phase['records'][0]['native_result']['unit_groups']==4
    assert len(phase['records'][0]['native_result']['chart']['mapped_source_zero_words'])==2
