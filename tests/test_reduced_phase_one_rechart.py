import json
import pytest
from scripts.probe_reduced_phase_one_rechart import run


def test_recovery_falls_through_to_finer_grids_after_coarse_candidates(monkeypatch):
    import time
    from scripts import probe_reduced_phase_one_rechart as module
    monkeypatch.setattr(module,'common_denominator_candidates',lambda *a,**k:iter([(1,2,3)]))
    grids=[]
    def project(point,near,width,grid):
        grids.append(grid);return (grid,0,1),dict(grid=grid)
    monkeypatch.setattr(module,'rational_kernel_candidate',project)
    candidates=list(module.integer_recovery_candidates(None,None,(),2,time.monotonic()+30))
    assert candidates[0][0]==(1,2,3) and grids==[256,4096,65536]
    assert [r[1].get('grid') for r in candidates[1:]]==grids


@pytest.mark.parametrize('method',[1,2])
@pytest.mark.parametrize('infeasible',[False,True])
def test_bounded_phase_I_matches_exact_positive_and_negative_controls(tmp_path,method,infeasible):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=(dict(width=5,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32,32,32),right_weights=(2,4,0,0,0),
               selected=tuple(r+4*z for r in range(4) for z in (0,3,5,6))) if infeasible else
          dict(width=3,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32),right_weights=(2,4,0),selected=(0,1,2,3)))
    source=tmp_path/'input.json';output=tmp_path/'output.json'
    source.write_text(json.dumps(dict(source_face_sha256='control',cases=[dict(id='control',case=case,exact_proof=None,
        target_counted_variables=8+len(case['left_weights'])+2)])))
    result=run(source,output,seconds=10,lp_method=method)
    assert result['continuous_search_slack_NOT_QUBO_auxiliary'] and not result['public_catalog_mutated']
    if infeasible:
        assert result['status']=='exact_fixed_teacher_infeasible'
        assert result['independent_scalar_replay']['rhs']>0
    else:assert result['status']=='sampled_phase_I_zero_NOT_QUBO'


def test_numeric_coefficient_screen_is_not_an_infeasibility_certificate(tmp_path):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=dict(width=3,modulus=64,left_offset=1,right_offset=1,
              left_weights=(16,32,0),right_weights=(48,0,32),selected=(0,1,6,7))
    source=tmp_path/'input.json';output=tmp_path/'screen.json'
    source.write_text(json.dumps(dict(source_face_sha256='control',cases=[dict(id='control',case=case,exact_proof=None,target_counted_variables=12)])))
    result=run(source,output,seconds=10,full_cube=True,numeric_only=True,coefficient_screen=1)
    assert result['status']=='sampled_numeric_coefficient_floor_above_target_NOT_exact'
    assert result['sampled_numeric_coefficient_floor']>1
    assert result['numeric_screen_is_NOT_an_exact_infeasibility_certificate'] and 'exact_proof' not in result


def test_numeric_only_stops_before_integer_recovery_or_promotion(tmp_path):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=dict(width=3,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32),right_weights=(2,4,0),selected=(0,1,2,3))
    source=tmp_path/'input.json';output=tmp_path/'numeric.json'
    source.write_text(json.dumps(dict(source_face_sha256='control',cases=[dict(id='control',case=case,exact_proof=None,target_counted_variables=13)])))
    result=run(source,output,seconds=10,full_cube=True,numeric_only=True)
    assert result['status']=='complete_numeric_phase_I_chart_NOT_integer_certificate'
    assert result['pending_integer_points']==[] and 'best_core_coefficients' not in result
    assert not result['public_catalog_mutated']
