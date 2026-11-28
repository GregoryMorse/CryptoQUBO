from copy import deepcopy
from pathlib import Path
import json
import pytest
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from sat_qubo.shared_inverse_leaf import binary_unit_decoder_ports


def test_actual_six_majority8192_formula_has_all_unit_pairs_and_all44ports_counted():
    root=Path(__file__).resolve().parents[1]
    d=json.loads((root/'research_results/compact_campaign_20261001/round557/current8192.json').read_text())
    b=compile_record(d['cell'],exact_local_minimum=True)
    assert b['disjoint_leaf']['existing_variables']==44
    assert b['disjoint_leaf']['auxiliary_bits']==0
    assert b['shared_leaf']['variables']==30
    assert b['all_high_orbit_unit_pairs']==4096
    assert len(b['disjoint_leaf']['verification']['all_zero_words'])==4096
    assert b['parent_penalty_multiplier']==1
    assert b['port_accounting']['increment']==8
    assert not b['port_accounting']['six_per_exponent_step_budget_met']
    assert len(b['integer_cell']['direct_gate_sum_certificate']['exact_integer_gate_cubes'])==6
    bad=deepcopy(d['cell']);bad.pop('nonnegative_gate_sum')
    with pytest.raises(ValueError,match='requires.*gate factorization'):compile_record(bad,exact_local_minimum=True)


def test_right_binary_interface_restored_by_count_free_product_preserving_top_shift():
    root=Path(__file__).resolve().parents[1]
    record=json.loads((root/'research_results/compact_campaign_20261001/round557/current8192.json').read_text())['cell']
    original=compile_record(record,exact_local_minimum=True);base=audited_active_core(record['source'])
    m=base['modulus'];M=2*m;signed={v%M for j in range(1,M.bit_length()-1) for v in ((1<<j),-(1<<j))}
    right=(*base['right_weights'],m//8);p=[0]
    for w in right:
        if not w or w in signed:p.append(0)
        else:
            assert (w+m)%M in signed;p.append(1)
    record['right_lift_phase']=p;built=compile_record(record,exact_local_minimum=True)
    assert len(binary_unit_decoder_ports(built['shared_leaf']))==12
    assert built['disjoint_leaf']['coefficients']==original['disjoint_leaf']['coefficients']
    assert built['disjoint_leaf']['existing_variables']==44
    assert built['all_high_orbit_unit_pairs']==4096
