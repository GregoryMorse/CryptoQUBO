import json
from copy import deepcopy
import numpy as np
import pytest
from scripts.search_phase_threshold_benders import phase_cnf,recover_threshold_obstruction,replay_threshold_obstruction,quadratic_care_oracle,replay_quadratic_obstruction,run
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell
from scripts.compile_conditional_promoted_carry import compile_record
from tests.test_conditional_promoted_carry import known_record


def test_exact_threshold_conflict_replays_and_rejects_a_changed_label():
    X=np.asarray([[0,0],[1,0],[0,1],[1,1]],dtype=np.int8);A=np.column_stack((X,np.ones(4)))
    truth=np.asarray([0,1,1,0],dtype=np.int8)
    cert=recover_threshold_obstruction(A,truth,np.ones(4))
    assert cert and replay_threshold_obstruction(A,cert)
    bad=deepcopy(cert);bad['labels']=tuple([0,0,0,1])
    with pytest.raises(ValueError):replay_threshold_obstruction(A,bad)
    assert recover_threshold_obstruction(A,truth,np.zeros(4)) is None
    tiny=recover_threshold_obstruction(A,truth,np.ones(4)/10000001)
    assert tiny and tiny['exact_small_support_kernel_recovery']
    assert replay_threshold_obstruction(A,tiny)


def test_sparse_care_compilation_checks_all_zero_codes_without_full_input_cube():
    data=known_record(3,5);live=data.pop('live_pattern_mask');f=data.pop('parity_table')
    data['parity_by_live_pattern']=[(p,f>>p&1) for p in range(32) if live>>p&1]
    compiled=compile_record(data)
    assert compiled['all_local_zero_codes_composed']==32
    assert len(compiled['disjoint_leaf']['verification']['all_zero_words'])==256
    cell=compiled['integer_cell']
    assert cell['termwise_bound_NOT_exact_minimum']
    assert compiled['off_parent_domain_integer_gap_at_least']>=1


def test_phase_master_CNF_labels_equal_every_requested_affine_phase():
    Solver=pytest.importorskip('pysat.solvers').Solver
    X=np.asarray([[w>>i&1 for i in range(3)] for w in range(8)],dtype=np.int8)
    carry=np.asarray([0,1,1,0,1,0,0,1],dtype=np.int8);cnf,labels,nvars=phase_cnf(X,carry)
    with Solver(name='g4',bootstrap_with=cnf) as sat:
        for phase in range(8):
            v=np.asarray([phase>>i&1 for i in range(3)],dtype=np.int8)
            assert sat.solve(assumptions=[i+1 if v[i] else -i-1 for i in range(3)])
            model=set(sat.get_model());truth=np.asarray([int(z in model) for z in labels])
            assert np.array_equal(truth,(X@v+carry)%2)


def test_native_phase_Benders_constructs_known_small_lift_before_frontier(tmp_path):
    gp=pytest.importorskip('gurobipy');pytest.importorskip('pysat.solvers')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    data=known_record();source=tmp_path/'parent.json';source.write_text(json.dumps({'source':data['source']}))
    result=run(source,tmp_path/'result.json',seconds=10,maximum_iterations=100)
    assert result['status']=='verified_constructed_scalar_lift'
    assert result['compiled']['disjoint_leaf']['existing_variables']==18


def test_native_threshold_survivor_can_have_an_exact_quadratic_obstruction():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    X=np.asarray([[w>>i&1 for i in range(3)] for w in range(8)],dtype=np.int8)
    truth=np.asarray([int(w==7) for w in range(8)],dtype=np.int8)
    # AND3 is a threshold function but its one-output zero graph cannot be
    # quadratic. This tests the SECOND oracle,not just the cheap classifier.
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=quadratic_care_oracle(env,X,truth,seconds=5)
    assert result['status']=='exact_conditional_quadratic_obstruction'
    assert replay_quadratic_obstruction(X,result)
