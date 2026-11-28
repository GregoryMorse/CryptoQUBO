import copy,json
from pathlib import Path
import gurobipy as gp
import pytest
from compiler.decoder_spectator_quotient import quotient,lift_candidate,restrict_coefficients
from scripts.probe_spectator_quotient_ANY import solve,replay_record,run,replay
from scripts.probe_spectator_quotient_ANY import solve_sat_lp,project_exact_conflict
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
from scripts.probe_small_NAE_merge_charts import cube
import numpy as np
from tests.test_cyclic_radix_lineage import parents
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def test_two_way_fiber_conditions_and_exact_parent_energy_reconstruction():
    _,parent=parents();q=quotient(parent,[2])
    assert q['proof']['spectator_axes']==[2]
    assert q['proof']['full_unit_groups']==8 and q['proof']['reduced_unit_groups']==4
    v=restrict_coefficients(parent['coefficients'],6,q['proof']['kept_axes'])
    point=lift_candidate(parent,list(v),[2])
    assert inverse_leaf_fingerprint(parent)==inverse_leaf_fingerprint(point)
    bad=list(v);bad[-1]-=1
    with pytest.raises(ValueError,match='positivity'):lift_candidate(parent,bad,[2])


def test_reject_validity_changes_and_aliases_without_a_whole_slice_fiber():
    parent,_=parents()
    with pytest.raises(ValueError,match='validity-invariant'):quotient(parent,[0])
    parent['variables']=5;parent['left_weights']+=[4];parent['right_weights']+=[4]
    with pytest.raises(ValueError,match='fiber'):quotient(parent,[4])


def test_unbounded_ANY_on_reduced_cell_lifts_to_complete_integer_inverse_relation():
    _,parent=parents()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve(parent,env,seconds=3)
    assert replay_record(result)['integer_full_cube_positive']
    assert result['candidate']['verification']['unit_pairs']==8
    assert result['candidate']['auxiliary_bits']==0
    bad=copy.deepcopy(result);bad['quotient_proof']['spectator_axes']=[]
    with pytest.raises(ValueError,match='proof changed'):replay_record(bad)


def test_source_snapshot_and_seeded_real_model_are_bound_by_wrapper(tmp_path,monkeypatch):
    import scripts.probe_spectator_quotient_ANY as module
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(module,'ROOT',tmp_path)
    _,parent=parents();source=Path('source.json');source.write_text(json.dumps(dict(source_parent=parent)))
    r=run(source,Path('result.json'),seconds=3,parent=True)
    assert replay(r)['integer_full_cube_positive']
    changed=copy.deepcopy(r);changed['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):replay(changed)


def test_exact_spectator_projection_merges_cube_conflict_rows():
    _,F=features(range(8),3);valid=np.asarray([w.bit_count()%2==0 for w in range(8)])
    projection=np.asarray([w%8 for w in range(16)])
    proof=dict(gap_rows=[1,2,4,7,9,10,12,15],gap_weights=[1]*8,
        zero_rows=[0,3,5,6,8,11,13,14],zero_weights=[-1]*8)
    p=project_exact_conflict(dict(project=projection,features=F,valid=valid),proof)
    assert p['gap_weights']==[2]*4 and p['zero_weights']==[-2]*4
    assert verify_farkas_conflict(F,(~valid).astype(np.int64),F,p)==8


def test_reduced_SAT_LP_exact_positive_and_portable_negative_controls():
    _,parent=parents()
    R=[2,4,8,16,32,64,0];L=[(pow(1+w,-1,128)-1)%128 for w in R[:-1]]+[64];L[3]=(L[3]+64)%128
    bad=dict(modulus=128,target=1,variables=7,auxiliary_bits=0,left_offset=1,right_offset=1,left_weights=L,right_weights=R)
    _,_,_,valid=cube(bad);bad['mapped_source_zero_words']=np.flatnonzero(valid).tolist()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        yes=solve_sat_lp(parent,env,seconds=3)
        no=solve_sat_lp(bad,env,seconds=3)
    assert replay_record(yes)['integer_full_cube_positive']
    assert replay_record(no)['exact_scoped_ANY_negative']
    changed=copy.deepcopy(no);changed['exact_Farkas_conflicts'][0]['strict_integer_contradiction']+=1
    with pytest.raises(ValueError):replay_record(changed)
