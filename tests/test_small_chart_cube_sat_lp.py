import copy
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_small_chart_cube_sat_lp import generate_cubes,context,replay,run
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict


def test_cube_cuts_are_exact_and_preserve_a_known_complete_QUBO():
    chart=compile_shared_inverse_leaf(19)
    cuts,census=generate_cubes(chart,seconds=2,maximum=128)
    F,valid,_,groups,variables,_,_=context(chart);zeroes=set(chart['verification']['all_zero_words'])
    for proof in cuts:
        assert verify_farkas_conflict(F,(~valid).astype(np.int64),F,proof)>0
        assert not set(proof['zero_rows'])<=zeroes
    assert census['Sidon_condition_imposed']is False


def test_native_SAT_LP_positive_control_is_integer_verified(tmp_path):
    p=compile_shared_inverse_leaf(13);r=run(p,tmp_path/'positive.json',seconds=3,maximum_lps=10)
    assert r['candidate']is not None and r['candidate']['variables']==5
    assert replay(r)['complete_positive_verified']
    assert r['candidate']['mapped_source_zero_words']==sorted(r['selected_ANY_zero_words'])
    from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
    assert teacher_words_in_current_frame(r['candidate'],r['candidate']['verification']['all_zero_words'])[0]==sorted(r['selected_ANY_zero_words'])
    changed=copy.deepcopy(r);point=changed['candidate'];modulus=point['modulus']
    point['left_offset']=point['left_offset']*2%modulus
    point['right_offset']=point['right_offset']*pow(2,-1,modulus)%modulus
    point['left_weights']=[2*w%modulus for w in point['left_weights']]
    point['right_weights']=[pow(2,-1,modulus)*w%modulus for w in point['right_weights']]
    with pytest.raises(ValueError,match='decoder'):replay(changed)


def test_cube_cut_truth_identity_is_not_a_Sidon_collision_requirement():
    from scripts.generate_dyadic_parity_cube_cuts import cube_completion
    # A two-dimensional affine plane is not a three-dimensional parity cube.
    assert cube_completion([0,1,2,3])is None


def test_LP_slice_timeout_continues_same_model_but_stays_within_deadline(monkeypatch):
    from types import SimpleNamespace
    import scripts.probe_small_chart_cube_sat_lp as module
    clock=[0.];monkeypatch.setattr(module.time,'monotonic',lambda:clock[0])
    class Model:
        Params=SimpleNamespace(TimeLimit=0.)
        Status=0
        calls=0
        def optimize(self):
            self.calls+=1;clock[0]+=self.Params.TimeLimit
            self.Status=2 if self.calls==3 else 9
    model=Model();attempts=module.optimize_until_resolved(model,10,maximum=4)
    assert [r['status']for r in attempts]==[9,9,2]
    assert [r['allowance_seconds']for r in attempts]==[1,2,4]
    clock[0]=0.;model=Model();attempts=module.optimize_until_resolved(model,2)
    assert [r['status']for r in attempts]==[9,9]
    assert clock[0]==2 and model.Status==9
