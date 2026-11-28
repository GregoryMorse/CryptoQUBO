import json
from pathlib import Path
import numpy as np
import pytest
from sat_qubo.offset_guard_qubo import compile_two_pin_guard
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle


def exact_audit(q,n):
    words=np.arange(1<<n,dtype=np.uint64);_,F=features(words,n)
    energy=F.astype(np.int64)@np.asarray(q)
    return dict(status='verified',integer_arithmetic=True,assignments=1<<n,
        minimum_energy=int(energy.min()),all_zero_words=list(map(int,words[energy==0])))


def test_guard_identity_and_integer_gap_on_every_wrong_pin_face():
    q=(0,0,1,0) # Q=x*y; its zeros exclude x=y=1.
    result=compile_two_pin_guard(q,(1,0),(0,1),exact_audit(q,2))
    _,F=features(np.arange(16,dtype=np.uint64),4)
    energy=F.astype(np.int64)@np.asarray(result['coefficients'])
    for word,value in enumerate(energy):
        core=(word&1)*((word>>1)&1);a=word>>2&1;b=word>>3&1
        assert value==core+2-2*a*b+(a-1)*(word&1)+(b-1)*(word>>1&1)
        assert value==core if a and b else value>=1
    assert result['max_abs_coefficient']==2 and result['counted_additional_ports']==2


def test_successful1024_Q2_point_is_exactly_a_two_pin_guard():
    root=Path(__file__).resolve().parents[1]
    data=json.loads((root/'research_results/compact_campaign_20261001/round398/sparse1024.json').read_text())
    case=offset_geometry(1024,data['seed_source']);n=case['original_core_variables']
    q=restrict_coefficients(data['best_core_coefficients'],
        tuple((i,0,1) for i in range(n))+((None,1,0),(None,1,0)),n)
    bad,audit=HalfCubeOracle(case['unpinned_case']).scan(q,exact=True)
    assert not bad
    u=[0]*n;v=[0]*n;u[6]=1;u[9]=u[15]=-1;v[7]=1
    result=compile_two_pin_guard(q,u,v,audit)
    assert result['coefficients']==tuple(data['best_core_coefficients'])
    assert result['variables']==20 and result['max_abs_coefficient']==2
    assert result['source_zero_words_checked']==64


def test_invalid_zero_implication_inexact_forms_and_incomplete_audits_fail_closed():
    q=(0,0) # identically zero one-variable QUBO
    audit=exact_audit(q,1)
    with pytest.raises(ValueError):compile_two_pin_guard(q,(1,),(1,),audit)
    with pytest.raises(ValueError):compile_two_pin_guard(q,(2,),(0,),audit)
    with pytest.raises(ValueError):compile_two_pin_guard(q,(.5,),(0,),audit)
    with pytest.raises(ValueError):compile_two_pin_guard(q,(1,),(0,),dict(audit,integer_arithmetic=False))
    with pytest.raises(ValueError):compile_two_pin_guard(q,(1,),(0,),dict(audit,assignments=1))
    with pytest.raises(ValueError):compile_two_pin_guard(q,(1,),(0,),dict(audit,minimum_energy=-1))
    with pytest.raises(ValueError):compile_two_pin_guard((0,1),(1,),(0,),audit)
