import numpy as np
import pytest
from scripts.search_joint_field_master_lift import field_energy_design,run
from scripts.search_relation_code_field_benders import output_field_matrix
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('outputs',(2,3,4))
def test_field_energy_differences_are_exactly_the_existing_field_oracle(outputs):
    X=np.asarray([[w>>i&1 for i in range(3)] for w in range(8)],dtype=np.int8)
    codes=np.asarray([w%(1<<outputs) for w in range(8)],dtype=np.int8)
    R=field_energy_design(X,outputs);G,h=output_field_matrix(X,codes,outputs)
    selected=np.asarray([R[int(c)*len(X)+i] for i,c in enumerate(codes)])
    expected=np.vstack([R[out*len(X):(out+1)*len(X)]-selected for out in range(1<<outputs)])
    assert np.array_equal(G,expected)


@pytest.mark.parametrize('outputs,minimum_field_margin',((2,0.),(4,0.),(2,1/128),(4,1/128)))
def test_native_joint_field_master_known_positive_is_full_integer_leaf(tmp_path,outputs,minimum_field_margin):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=run(compile_shared_inverse_leaf(128),tmp_path/'positive.json',seconds=20,outputs=outputs,
        minimum_field_margin=minimum_field_margin)
    assert result['status']=='verified_joint_field_master_lift'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['port_accounting']['increment']<=6
