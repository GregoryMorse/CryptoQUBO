import json
from pathlib import Path

import pytest

from sat_qubo.ternary_radix_qubo import (TERNARY243_RECHARTED_CORRECTION_CELL as Q,
    TERNARY243_RECHARTED_CORRECTION_DECODER as D,direct_ternary243_recharted_affine_unit_product_qubo,
    direct_power_three_affine_unit_product_qubo,ternary243_recharted_correction_zero_bits)
from scripts.compile_ternary243_merged_leaf import compile_leaf,verify_full_cell


def test_preferred_rechart_is_solver_free_and_matches_independent_polished_certificate():
    directory=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    archive=json.loads((directory/'round192/polished_rechart.json').read_text())
    audit,_valid=verify_full_cell(Q,D)
    assert len(audit['raw_zero_words'])==64 and len(ternary243_recharted_correction_zero_bits())==64
    row=compile_leaf(Q,D)
    assert row['coefficients']==tuple(archive['coefficients'])
    assert row['right_basis']==tuple(archive['right_basis'])
    assert (row['max_abs_coefficient'],row['nonzero_coefficients'],row['coefficient_l1'])==(12,86,277)
    assert row['logical_Ising_metrics']==dict(max_abs_h=0,max_abs_J=2.25,interaction_edges=64,maximum_degree=11)
    assert archive['verification']['all_zero_words']==row['expected_raw_zero_words']


@pytest.mark.parametrize('target',[1,2,242])
def test_unit_target_scaling_retains_all162_pairs_and_all_genuine_ports(target):
    problem,encoding=direct_ternary243_recharted_affine_unit_product_qubo(target)
    generic,generic_encoding=direct_power_three_affine_unit_product_qubo(5,target)
    assert problem.left_basis==generic.left_basis and problem.right_basis==generic.right_basis
    assert encoding.coefficients==generic_encoding.coefficients
    assert problem.n==23 and encoding.nsubs==0 and all(problem.left_basis) and all(problem.right_basis)
    assert len(encoding.zero_witnesses)==256 and len({semantic for semantic,_,_ in encoding.zero_witnesses})==162
    assert all(x*y%243==target for (x,y),_,_ in encoding.zero_witnesses)
    with pytest.raises(ValueError,match='unit'):
        direct_ternary243_recharted_affine_unit_product_qubo(3)


def test_original_and_new_coordinate_charts_remain_separately_auditable():
    from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER
    old,_=verify_full_cell(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)
    new,_=verify_full_cell(Q,D)
    mapped=[]
    for word in old['raw_zero_words']:
        bits=[word>>i&1 for i in range(12)]
        bits[10]+=bits[2]-bits[7]
        assert bits[10] in (0,1)
        mapped.append(sum(v<<i for i,v in enumerate(bits)))
    assert sorted(mapped)==new['raw_zero_words']
