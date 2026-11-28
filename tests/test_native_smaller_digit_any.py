from pathlib import Path
import json
import numpy as np
import pytest
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_smaller_digit_native_any import quadratic_cube_cuts,check_cube_start
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case
from scripts.refine_dyadic_partial_zero_faces import feasible_coverage_start
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_checked_cube_cut_detects_four_parity_zeros_not_a_sidon_plane_proxy():
    words=np.arange(8,dtype=np.uint64);matrix=features(words,3)[1]
    even=np.asarray([0,3,5,6]);odd=np.asarray([1,2,4,7])
    case=dict(g=dict(core=3,old=0,matrix=matrix[even]),
        case=dict(reduced=dict(invalid_matrix=matrix[odd])),groups={i:np.asarray([i]) for i in range(4)})
    cuts,audit=quadratic_cube_cuts(case)
    assert len(cuts)==1 and cuts[0]['unconditional']
    assert cuts[0]['zero_rows']==(0,1,2,3)
    assert not audit['Sidon_condition_imposed']
    assert np.array_equal(np.vstack((matrix[even],matrix[odd]))[:4].sum(axis=0),matrix[odd].sum(axis=0))


def test_cube_builder_checks_feature_rows_and_resource_limits():
    case=make_small_digit_case(compile_shared_inverse_leaf(512))
    with pytest.raises(ValueError,match='bounded'):quadratic_cube_cuts(case,maximum=4097)
    cuts,audit=quadratic_cube_cuts(case,maximum=32,maximum_faces=8192)
    assert len(cuts)<=32 and audit['faces_scanned']<=8192
    assert all(c['exact_moment_identity_checked'] for c in cuts)
    bad=dict(case);bad['g']=dict(case['g'],matrix=case['g']['matrix'].copy())
    bad['g']['matrix'][0,-1]=0
    with pytest.raises(ValueError,match='Boolean feature'):quadratic_cube_cuts(bad)


def test_native_cube_cuts_preserve_the_exact_incomplete_seed():
    path=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/catalog_progress_round297_302.json'
    if not path.exists():pytest.skip('finite exact partial research fixture not present')
    seed=next(s for s in json.loads(path.read_text())['incomplete_integer_seeds'] if s['parent']=='standard')
    case=make_small_digit_case(compile_shared_inverse_leaf(512),
        multiplier=seed['decoder']['repeated_digit_multiplier'],d=seed['decoder']['new_digit_high_lift'])
    phase=tuple(seed['decoder']['affine_high_lift_phase'])
    _,_,_,selected,covered,bump=feasible_coverage_start(case,seed['coefficients'],phase)
    assert int(covered.sum())==128 and bump==0
    cuts,_=quadratic_cube_cuts(case,maximum=128)
    check_cube_start(case,cuts,phase,selected,covered)
