from copy import deepcopy
from itertools import product
from pathlib import Path
import json
import numpy as np
import pytest
from scripts.search_relation_code_field_benders import recover_farkas,replay_farkas,code_master,run,potential_orders,potential_order_filter,output_field_matrix,resume_code_cuts
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry


def test_exact_nonnegative_and_signed_zero_Farkas_recovery_and_tamper():
    G=np.asarray([[1,0],[-1,0]],dtype=np.int64);h=np.asarray([1,0]);Z=np.zeros((0,2),dtype=np.int64)
    p=recover_farkas(G,h,Z,[1e-18,1e-18],[])
    assert p is None # Values below the support tolerance cannot justify a cut.
    p=recover_farkas(G,h,Z,[1,1],[]);assert replay_farkas(G,h,Z,p)
    bad=deepcopy(p);bad['strict_integer_gap']+=1
    with pytest.raises(ValueError):replay_farkas(G,h,Z,bad)
    G=np.asarray([[1,0]],dtype=np.int64);h=np.asarray([1]);Z=np.asarray([[1,0]],dtype=np.int64)
    p=recover_farkas(G,h,Z,[1],[1]);assert p['zero_weights']==((0,-1),)
    assert replay_farkas(G,h,Z,p)


def test_exact_kernel_recovers_a_65row_field_circuit_beyond_old64row_guard():
    G=np.vstack((np.eye(64,dtype=np.int64),-np.ones((1,64),dtype=np.int64)))
    h=np.ones(65,dtype=np.int64);Z=np.zeros((0,64),dtype=np.int64)
    proof=recover_farkas(G,h,Z,np.full(65,1e-9),[])
    assert proof is not None and len(proof['inequality_weights'])==65
    assert proof['strict_integer_gap']==65
    assert replay_farkas(G,h,Z,proof)


def test_actual70row_8192_ray_exceeds_old_L1_cap_but_has_exact_positive_certificate():
    root=Path(__file__).resolve().parents[1]
    d=json.loads((root/'research_results/compact_campaign_20261001/round540/current8192.json').read_text())
    base=audited_active_core(d['source']);g=promoted_geometry(base)
    X=np.asarray([[w>>j&1 for j in range(base['width']+1)] for w in g['words']],dtype=np.int8)
    p=d['unresolved_point'];G,h=output_field_matrix(X,np.asarray(p['codes'],dtype=np.int8),3)
    Z=np.zeros((0,G.shape[1]),dtype=np.int8)
    proof=recover_farkas(G,h,Z,p['numeric_inequality_ray'],())
    assert proof is not None and len(proof['inequality_weights'])==70
    assert sum(v for i,v in proof['inequality_weights'])>2**40
    assert proof['strict_integer_gap']==4058938897746
    assert replay_farkas(G,h,Z,proof)


def test_big_integer_proof_replay_never_overflows_machine_integer_arithmetic():
    w=2**100;G=np.asarray([[1],[-1]],dtype=np.int64);Z=np.zeros((0,1),dtype=np.int64)
    assert replay_farkas(np.zeros((1,1),dtype=np.int64),np.asarray([1]),Z,
        dict(inequality_weights=((0,w),),zero_weights=(),strict_integer_gap=w))
    proof=dict(inequality_weights=((0,w),(1,w)),zero_weights=(),strict_integer_gap=w)
    assert replay_farkas(G,np.asarray([1,0]),Z,proof)
    proof['inequality_weights']=((0,w),(1,w-1))
    with pytest.raises(ValueError):replay_farkas(G,np.asarray([1,0]),Z,proof)


def test_terminal_8192_exact_cut_checkpoint_resumes_only_after_full_integer_replay():
    root=Path(__file__).resolve().parents[1]
    prior=json.loads((root/'research_results/compact_campaign_20261001/round543/current8192.json').read_text())
    base=audited_active_core(prior['source']);g=promoted_geometry(base)
    X=np.asarray([[w>>j&1 for j in range(base['width']+1)] for w in g['words']],dtype=np.int8)
    carry=np.asarray([g['carry']>>i&1 for i in range(len(X))],dtype=np.int8)
    _,variables,last,_=code_master(X,carry,outputs=3,fix_first_code=False)
    _,_,info=potential_order_filter(X,variables,last,canonical=True)
    cuts,clauses=resume_code_cuts(prior,prior['source'],X,variables,3,info)
    assert len(cuts)==len(clauses)==311
    bad=deepcopy(prior);bad['cuts'][0]['farkas']['strict_integer_gap']+=1
    with pytest.raises(ValueError):resume_code_cuts(bad,prior['source'],X,variables,3,info)
    bad=deepcopy(prior);bad['status']='running'
    with pytest.raises(ValueError,match='terminal incomplete'):resume_code_cuts(bad,prior['source'],X,variables,3,info)


def test_exact_code_phase_cnf_all_phases_and_output_complement_gauge():
    from pysat.solvers import Solver
    X=np.asarray([[0,0],[1,0],[0,1],[1,1]],dtype=np.int8);carry=np.asarray([0,0,0,1],dtype=np.int8)
    cnf,variables,_,A=code_master(X,carry)
    for p in product((0,1),repeat=3):
        with Solver(name='g4',bootstrap_with=cnf) as master:
            answer=master.solve(assumptions=[i+1 if v else -i-1 for i,v in enumerate(p)])
            assert answer==(p[0]==0) # First carry is0 and first code is fixed00.
            if answer:
                truth={v for v in master.get_model() if v>0}
                codes=np.asarray([int(a in truth)^int(b in truth) for a,b in variables])
                assert np.all(codes==(A@np.asarray(p)+carry)%2)


@pytest.mark.parametrize('potential_filter',(False,True))
def test_native_small_parent_relation_Benders_has_verified_integer_positive_control(tmp_path,potential_filter):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=run(compile_shared_inverse_leaf(128),tmp_path/'positive.json',seconds=10,iterations=1000,potential_filter=potential_filter)
    assert result['status']=='verified_code_field_constructed_lift'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['port_accounting']['increment']<=6


def test_all17_potential_weak_orders_cover_tie_faces_and_integer_directions():
    def signature(v):return tuple(int(v[i]>v[j])-int(v[i]<v[j]) for i in range(4) for j in range(i))
    signatures={signature(v) for v in potential_orders()}
    assert len(signatures)==17
    for a,b in product(range(-9,10),repeat=2):
        assert signature(tuple(a*(c&1)+b*(c>>1) for c in range(4))) in signatures


@pytest.mark.parametrize('outputs,expected',((2,4),(3,12)))
def test_canonical_potential_faces_cover_all_ordered_integer_coefficients(outputs,expected):
    def signature(v):return tuple(int(v[i]>v[j])-int(v[i]<v[j]) for i in range(len(v)) for j in range(i))
    signatures={signature(v) for v in potential_orders(outputs,canonical=True)}
    assert len(signatures)==expected
    for coefficients in product(range(-8,1),repeat=outputs):
        if tuple(sorted(coefficients))!=coefficients:continue
        values=tuple(sum(a*(c>>j&1) for j,a in enumerate(coefficients)) for c in range(1<<outputs))
        assert signature(values) in signatures


def test_exact_potential_pruning_rejects_opposite_strict_transitions_but_allows_ties():
    from pysat.solvers import Solver
    X=np.asarray([[0,0],[0,1],[1,0],[1,1]],dtype=np.int8)
    variables=[(2*i+1,2*i+2) for i in range(4)]
    clauses,_,_=potential_order_filter(X,variables,8)
    def check(codes):
        assumptions=[v if c>>j&1 else -v for c,ports in zip(codes,variables) for j,v in enumerate(ports)]
        with Solver(name='g4',bootstrap_with=clauses) as master:return master.solve(assumptions=assumptions)
    assert not check((0,1,1,0)) # beta must be both strictly positive and negative.
    assert check((0,3,3,0)) # Equal-parity double transitions allow V00=V11.
    assert check((0,1,0,1))


@pytest.mark.parametrize('name',('unbounded512','normalized512'))
def test_potential_filter_keeps_actual_all_witness512_integer_constructions(name):
    from pysat.solvers import Solver
    root=Path(__file__).resolve().parents[1]
    record=json.loads((root/f'research_results/compact_campaign_20261001/round531/{name}.json').read_text())['cell']
    base=audited_active_core(record['source']);g=promoted_geometry(base);n=base['width']+1
    X=np.asarray([[w>>j&1 for j in range(n)] for w in g['words']],dtype=np.int8)
    carry=np.asarray([g['carry']>>i&1 for i in range(len(X))],dtype=np.int8)
    zero=record['integer_cell']['zero_output_words_by_live_pattern']
    codes=[zero[str(w)][0] for w in g['words']];gauge=codes[0]
    phase=list(record['affine_phase']);phase[0]^=gauge.bit_count()&1
    cnf,variables,last,A=code_master(X,carry);extra,_,_=potential_order_filter(X,variables,last)
    assumptions=[i+1 if v else -i-1 for i,v in enumerate(phase)]
    assumptions.extend(v if (c^gauge)>>j&1 else -v for c,ports in zip(codes,variables) for j,v in enumerate(ports))
    with Solver(name='g4',bootstrap_with=[*cnf,*extra]) as master:assert master.solve(assumptions=assumptions)


@pytest.mark.parametrize('outputs',(2,3))
def test_native_canonical_relation_Benders_positive_control(tmp_path,outputs):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=run(compile_shared_inverse_leaf(128),tmp_path/'canonical.json',seconds=10,
        iterations=1000,potential_filter=True,outputs=outputs,canonical_potential=True)
    assert result['status']=='verified_code_field_constructed_lift'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['port_accounting']['increment']<=6
