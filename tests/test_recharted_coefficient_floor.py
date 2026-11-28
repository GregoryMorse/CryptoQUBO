import hashlib,json
import pytest
from scripts.certify_recharted_coefficient_floor import replay,source_case
from scripts.certify_counted_core_coefficient_bound import shifted_obstruction
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.search_routed_copy_inverse_leaf import rows


def test_exact_bound_replay_is_bound_to_full_required_teacher_and_source(tmp_path):
    case=dict(modulus=4096,width=1,left_offset=1,right_offset=1,left_weights=[2],right_weights=[2],selected=[0])
    record=dict(id='tiny-control',case=case,derivations=[dict(retired_axes=[])])
    path=tmp_path/'case.json';path.write_text(json.dumps(dict(
        status='complete_finite_decoder_census_NOT_QUBO_feasibility',cases=[record])))
    _,F,b=rows(case,[1]);_,Z,_=rows(case,[0])
    proof=shifted_obstruction(F,b,Z,[1],[-1],tuple(map(int,copy_objective_shift(case))),1)
    report=dict(source=str(path),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        case_index=0,case_id='tiny-control',excluded_cap=1,integer_certificate=json.loads(json.dumps(dict(proof,
            inequality_word_weights=[(1,1)],zero_word_weights=[(0,-1)]))))
    assert replay(report)['integer_maxQ_lower_bound']==2
    report['integer_certificate']['inequality_word_weights'][0][1]=-1
    with pytest.raises(ValueError):replay(report)


def test_retiring_chart_is_not_mislabeled_constructively_feasible(tmp_path):
    case=dict(modulus=4096,width=1,left_offset=1,right_offset=1,left_weights=[1],right_weights=[0],selected=[0])
    path=tmp_path/'case.json';path.write_text(json.dumps(dict(
        status='complete_finite_decoder_census_NOT_QUBO_feasibility',
        cases=[dict(id='x',case=case,derivations=[dict(retired_axes=[1])])])))
    with pytest.raises(ValueError,match='nonretiring'):source_case(path,0)
