import numpy as np
import pytest
from compiler.lazy_count_band_master import five_input_redundant_cell,verify_band_form,zero_codes,learn


def test_equal_weight_carry_has_all_valid_aliases_and_small_coefficients():
    cell=five_input_redundant_cell()
    assert cell['maxQ']==4 and cell['zero_assignments']==52 and cell['input_assignments_covered']==32
    assert zero_codes(2,'redundant')==(1,2) and zero_codes(3,'redundant')==(1,2)
    B=np.asarray([[w>>i&1 for i in range(5)]for w in range(32)],dtype=np.int64)
    target=(B.sum(axis=1)//2)%2
    assert verify_band_form(B,target,(0,1,1,1,1,1),'redundant')
    assert not verify_band_form(B,1-target,(0,1,1,1,1,1),'redundant')


def test_binary_and_redundant_families_have_different_ranges():
    assert zero_codes(6,'redundant')==()
    assert zero_codes(6,'binary')==(3,)
    assert all(c.bit_count()%2==0 for c in zero_codes(5,'redundant'))


def test_active_master_recovers_a_known_counter_if_Gurobi_is_available():
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError as error:pytest.skip('licensed Gurobi unavailable: '+str(error))
    with env:
        B=np.asarray([[w>>i&1 for i in range(5)]for w in range(32)],dtype=np.int64)
        target=(B.sum(axis=1)//2)%2
        result=learn(B,target,env,seconds=3,coefficient_cap=4,initial_sides=2)
    assert result['form']is not None and verify_band_form(B,target,tuple(result['form']),'redundant')
