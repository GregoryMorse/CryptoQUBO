import pytest

from scripts.probe_small_any_semantic_polish import probe


def test_native_any_model_positive_control_covers_all_groups(tmp_path):
    gp=pytest.importorskip('gurobipy')
    try:
        result=probe(5,tmp_path/'small.json',cap=2,timeout=3,zero_fields=False)
    except gp.GurobiError as error:
        if 'User name mismatch' in str(error):
            pytest.skip('native licensed server control required')
        raise
    assert result['status']=='sat'
    assert result['model_contains_all_raw_valid_representatives']
    assert not result['old_zero_equalities_imposed']
    assert result['certificates'][0]['verification']['covered_semantics']==4


def test_native_small_model_refuses_large_full_matrix(tmp_path):
    pytest.importorskip('gurobipy')
    with pytest.raises(ValueError,match='budget'):
        probe(43,tmp_path/'large.json',cap=16,timeout=3)
