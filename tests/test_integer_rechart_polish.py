import copy

import pytest

from scripts.census_catalog_integer_recharts import census
from scripts.polish_integer_rechart_candidate import audited_source, semantic_transversal


def test_exact_tightened_census_is_independently_auditable(tmp_path):
    result=census(5,tmp_path/'tightened.json',retain=4,tighten=4)
    assert result['coefficient_solver_used'] is False
    assert result['exact_penalty_tightened_charts']>0
    for row in result['retained_candidates']:
        assert audited_source(row)['covered_semantics']==4


def test_larger_balanced_window_is_explicitly_scoped_and_finite(tmp_path):
    result=census(17,tmp_path/'five-port.json',retain=2,ports=5,balanced_only=True,tighten=2)
    assert result['port_count']==5
    assert result['counts']['signed_forms']==160
    assert result['source_geometry']['exact_affine_rank']>0
    assert 'not all radix pairs' in result['scope']
    for row in result['retained_candidates']:
        change=row['coordinate_change']
        assert sum(change['signs'])+2*change['offset']==0
        assert audited_source(row)['covered_semantics']==16


def test_census_rejects_unbounded_windows_and_tightening(tmp_path):
    with pytest.raises(ValueError,match='budgets'):
        census(5,tmp_path/'bad.json',ports=9)
    with pytest.raises(ValueError,match='budgets'):
        census(5,tmp_path/'bad.json',retain=2,tighten=3)


def test_full_cube_audit_and_transversal_preserve_every_unit_pair(tmp_path):
    record = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    audit = audited_source(record)
    assert audit['assignments'] == 1 << record['variables']
    assert audit['covered_semantics'] == 4
    assert len(semantic_transversal(audit)) == 4
    assert set(semantic_transversal(audit)) <= set(record['expected_raw_zero_words'])


def test_constructive_zero_images_are_independently_checked(tmp_path):
    record = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    bad = copy.deepcopy(record)
    bad['expected_raw_zero_words'] = bad['expected_raw_zero_words'][:-1]
    with pytest.raises(ValueError, match='zero set differs'):
        audited_source(bad)


def test_polish_never_drops_a_nonzero_affine_offset(tmp_path):
    record = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    bad = copy.deepcopy(record)
    bad['left_offset'] = (bad['left_offset'] + 1) % 5
    with pytest.raises(ValueError, match='audit'):
        audited_source(bad)


def test_native_solver_polish_retains_independently_verified_incumbent(tmp_path):
    gp = pytest.importorskip('gurobipy')
    from scripts.polish_integer_rechart_candidate import polish
    from scripts.verify_affine_streaming_leaf import verify_affine_leaf
    record = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    try:
        report = polish(record, tmp_path / 'polish.json', timeout=3)
    except gp.GurobiError as error:
        if 'User name mismatch' in str(error):
            pytest.skip('local sandbox identity differs from licensed user; run native server control')
        raise
    result = report['certificates'][0]
    assert tuple(result['score']) <= tuple(record['score'])
    assert verify_affine_leaf(result)['covered_semantics'] == 4
    assert not report['public_catalog_mutated']


def test_lp_envelope_normalization_rechecks_points_and_keeps_decoder_offsets(tmp_path):
    from scripts.probe_streaming_integer_recovery import normalize_recovery_source, recovery_source
    row = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    audit = audited_source(row)
    envelope = dict(format='cryptoqubo.chart-exchange-probe.v1', certificates=[row],
                    selected_words=semantic_transversal(audit),
                    attempts=[dict(integer=False, continuous_coefficients=row['coefficients'])])
    flat = normalize_recovery_source(envelope)
    result = recovery_source(envelope)
    assert result[0] == row['variables']
    assert flat['left_offset'] == row['left_offset']
    assert flat['right_offset'] == row['right_offset']
    bad = copy.deepcopy(envelope)
    bad['certificates'][0]['left_offset'] = 1
    assert normalize_recovery_source(bad)['left_offset'] == 1
    with pytest.raises(ValueError, match='affine offsets'):
        recovery_source(bad)
    with pytest.raises(ValueError, match='exactly one'):
        normalize_recovery_source(dict(envelope, certificates=[row, row]))


def test_lp_rebase_requires_identical_decoder_and_selected_zeros(tmp_path):
    from scripts.probe_streaming_integer_recovery import rebase_recovery_source
    row = census(5, tmp_path / 'census.json')['retained_candidates'][0]
    source = dict(row, selected_words=semantic_transversal(audited_source(row)))
    result = rebase_recovery_source(source, row)
    assert result['recovery_incumbent_rebased']
    assert result['coefficients'] == tuple(row['coefficients'])
    bad = dict(row, left_offset=1)
    with pytest.raises(ValueError, match='identical affine'):
        rebase_recovery_source(source, bad)
    bad = dict(row, coefficients=[2 * x for x in row['coefficients']])
    with pytest.raises(ValueError, match='score is worse'):
        rebase_recovery_source(source, bad)
    bad = dict(source, selected_words=[0, *source['selected_words'][1:]])
    with pytest.raises(ValueError, match='selected semantic zero'):
        rebase_recovery_source(bad, row)
