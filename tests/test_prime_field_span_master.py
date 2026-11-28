import json
import pytest
from scripts.search_prime_field_span_master import run,replay
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_binary_span_master_finds_a_smaller_full_cube_leaf(tmp_path):
    parent=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],coefficients=[-1,-1,-1,1,1,1,1])
    output=tmp_path/'span3.json';record=run(parent,output,seconds=8)
    assert record['candidate']is not None and record['candidate']['variables']==1
    assert record['master_modular_weight_or_quotient_variables']==0
    assert replay(json.loads(output.read_bytes()))['verified_positive']


def test_known_optimal_prime_seed_passes_the_new_master_and_independent_audits(tmp_path):
    record=run(compile_shared_inverse_leaf(13),tmp_path/'span13.json',seconds=8,maximum_variables=5)
    assert record['candidate']is not None and record['candidate']['variables']==5
    assert replay(record)['verified_positive']


def test_global_lower_bound_is_not_reported_as_a_search_timeout(tmp_path):
    record=run(compile_shared_inverse_leaf(13),tmp_path/'lower.json',seconds=4)
    assert record['status']=='global_prime_variable_lower_bound_exceeds_requested_budget'
    assert not record['records']and not record['candidate']


def test_nonfield_modulus_does_not_use_an_invalid_field_argument(tmp_path):
    with pytest.raises(ValueError,match='odd-prime'):
        run(compile_shared_inverse_leaf(8),tmp_path/'bad.json',seconds=4)


def test_seeded_flat_basis_search_keeps_the_known_positive_core(tmp_path):
    record=run(compile_shared_inverse_leaf(13),tmp_path/'flat13.json',seconds=8,
        maximum_variables=5,flat_rank=5)
    assert record['basis_only_scope']and record['candidate']is not None
    assert replay(record)['verified_positive']


def test_positive_portfolio_deferral_is_not_an_infeasibility_claim(tmp_path):
    parent=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],coefficients=[-1,-1,-1,1,1,1,1])
    record=run(parent,tmp_path/'portfolio.json',seconds=5,maximum_positives=2)
    assert record['candidate']is not None
    assert all(d['known_feasible_NOT_an_infeasibility_cut']for d in record['known_feasible_support_deferrals'])
    assert replay(record)['verified_positive']


def test_valid_positive_cannot_hide_a_tampered_coordinate_readout(tmp_path):
    import copy
    record=run(compile_shared_inverse_leaf(13),tmp_path/'lineage.json',seconds=5,maximum_variables=5)
    changed=copy.deepcopy(record)
    row=next(r for r in changed['records']if r['candidate']is not None)
    row['selected_readout_weights'][0][0]=(row['selected_readout_weights'][0][0]+1)%13
    with pytest.raises(ValueError,match='positive coordinate readout'):replay(changed)
