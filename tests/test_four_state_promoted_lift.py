from pathlib import Path
from itertools import product
import os
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.compile_conditional_promoted_carry import compile_record,exact_sparse_quadratic_minimum
from scripts.synthesize_semantic_group_scalar_lift import solve,read_parent_source
from scripts.search_relation_code_field_benders import code_master,run
from tests.test_conditional_promoted_carry import known_record


def test_four_new_states_really_cost_six_physical_ports_and_tamper_is_rejected():
    record=known_record(outputs=4);built=compile_record(record,exact_local_minimum=True)
    assert built['disjoint_leaf']['existing_variables']==21
    assert built['port_accounting']['increment']==6
    assert built['port_accounting']['activated_old_left_port_count']==0
    assert built['all_high_orbit_unit_pairs']==128
    q=list(record['integer_cell']['coefficients']);q[-1]-=1;record['integer_cell']['coefficients']=q
    with pytest.raises(ValueError):compile_record(record,exact_local_minimum=True)


def test_four_output_code_CNF_preserves_exact_phase_parity():
    from pysat.solvers import Solver
    X=np.asarray([[0,0],[1,0],[0,1],[1,1]],dtype=np.int8);carry=np.asarray([0,0,0,1],dtype=np.int8)
    cnf,ports,_,A=code_master(X,carry,outputs=4)
    for phase in product((0,1),repeat=3):
        with Solver(name='g4',bootstrap_with=cnf) as master:
            yes=master.solve(assumptions=[i+1 if b else -i-1 for i,b in enumerate(phase)])
            assert yes==(phase[0]==0)
            if yes:
                true={v for v in master.get_model() if v>0}
                parity=np.asarray([sum(v in true for v in p)%2 for p in ports])
                assert np.all(parity==(A@phase+carry)%2)


def test_parent_bundle_requires_explicit_modulus_and_never_silently_chooses_a_leaf():
    path=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round515_parent_band.json'
    with pytest.raises(ValueError,match='unique'):read_parent_source(path)
    assert read_parent_source(path,1024)['modulus']==1024
    with pytest.raises(ValueError):read_parent_source(path,8192)


@pytest.mark.skipif(os.name=='nt',reason='25/26-bit full audits run on the RAM-capped research server')
@pytest.mark.parametrize('n',(25,26))
def test_exact25bit_minimum_uses_small_half_cubes_not_an_exponential_feature_matrix(n):
    q=tuple(_zero_auxiliary_vector(0,[1]*n,{(0,n-1):-3}))
    audit=exact_sparse_quadratic_minimum(q,n)
    assert audit['minimum']==-1 and audit['assignments']==2**n
    assert audit['maximum_energy_batch_entries']<=2**18
    assert not audit['complete_feature_matrix_allocated']


@pytest.mark.parametrize('model',('joint','Benders'))
def test_native_four_output_positive_control_has_integer_formula_and_full_unit_coverage(tmp_path,model):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    source=compile_shared_inverse_leaf(128)
    if model=='joint':result=solve(source,seconds=10,outputs=4,max_port_increment=6,retain_all_parent_zeros=True)
    else:result=run(source,tmp_path/'four.json',seconds=10,outputs=4,iterations=1000)
    assert result.get('compiled')
    assert result['compiled']['port_accounting']['increment']<=6
    assert result['compiled']['all_high_orbit_unit_pairs']==128
