import json
from pathlib import Path
import numpy as np
import pytest
from scripts.search_offset_fiber_any_inverse import arithmetic_fibers, selected_zeros, any_integer_point
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.polish_streaming_fixed_leaf import features


@pytest.mark.parametrize('modulus,ngroups,reps', [(1024,64,8),(2048,128,64)])
def test_complete_fibers_include_every_teacher_and_every_true_prefix(modulus,ngroups,reps):
    case=offset_geometry(modulus);groups=arithmetic_fibers(case)
    assert len(groups)==ngroups and set(map(len,groups))=={reps}
    pool={word for group in groups for word in group}
    assert len(pool)==ngroups*reps and set(case['selected'])<=pool
    selected=selected_zeros(case,case['seed'],groups)
    assert set(selected)==set(case['selected'])
    assert selected_zeros(case,case['seed'],groups,selected)==selected
    assert not np.any(rows(case,tuple(pool))[2])


def test_reported_representatives_cannot_skip_groups_or_select_nonzeros():
    case=offset_geometry(1024);groups=arithmetic_fibers(case)
    selected=selected_zeros(case,case['seed'],groups)
    with pytest.raises(ValueError):selected_zeros(case,case['seed'],groups,selected[:-1])
    wrong=list(selected);wrong[0]=selected[1]
    with pytest.raises(ValueError):selected_zeros(case,case['seed'],groups,wrong)
    wrong=list(selected);wrong[0]=next(w for w in groups[0] if w!=selected[0])
    with pytest.raises(ValueError):selected_zeros(case,case['seed'],groups,wrong)
    q=list(case['seed']);q[-1]+=.5
    with pytest.raises(ValueError):selected_zeros(case,q,groups)


def test_known_Q2_certificate_has_complete_ANY_cover():
    source=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round397/gurobi_nearest1024.json'
    data=json.loads(source.read_text());case=offset_geometry(1024,data['seed_source'])
    groups=arithmetic_fibers(case)
    chosen=selected_zeros(case,data['best_core_coefficients'],groups)
    assert len(chosen)==64


@pytest.mark.parametrize('objective',['nearest','sparse'])
def test_ANY_model_can_release_an_old_teacher_zero_without_adding_QUBO_bits(objective):
    pytest.importorskip('gurobipy')
    # E=x+y has one zero in {00,10}, NOT both. Requiring the entire fiber to
    # be zero would make these true/false constraints inconsistent.
    _,F=features(np.arange(4,dtype=np.uint64),2)
    bounds=np.asarray([0,1,1,1]);poolF=F[[0,2]]
    point,meta=any_integer_point(F,bounds,poolF,[(0,1)],[1,1,0,0],3,objective)
    assert point is not None
    energy=F.astype(np.int64)@np.asarray(point)
    assert np.all(energy>=bounds) and energy[0]==0 and energy[2]>=1
    assert meta['emitted_QUBO_auxiliary_bits']==0 and not meta['exact_UNSAT_proved']
    point,meta=any_integer_point(F,bounds,F[[1,3]],[(0,1)],[1,0,0,0],3,objective)
    assert point is None


def test_ANY_model_rejects_inexact_features_and_incomplete_group_partition():
    pytest.importorskip('gurobipy')
    with pytest.raises(ValueError):any_integer_point([[.5]],[0],[[1]],[(0,)],[0],1)
    with pytest.raises(ValueError):any_integer_point([[1]],[0],[[1],[1]],[(0,)],[0],1)
    with pytest.raises(ValueError):any_integer_point([[1]],[0],[[1]],[(0,)],[0],46)


def test_practical_integer_cap_above2_is_not_accidentally_clipped():
    pytest.importorskip('gurobipy')
    _,F=features(np.arange(4,dtype=np.uint64),2)
    point,_=any_integer_point(F,[0,1,1,0],F[[0,3]],[(0,),(1,)],[4,4,-8,0],3,coefficient_cap=8)
    assert point==(4,4,-8,0)
    with pytest.raises(ValueError):any_integer_point(F,[0,1,1,0],F[[0,3]],[(0,),(1,)],[0]*4,1,coefficient_cap=33)
