from itertools import combinations
import json
from pathlib import Path

import numpy as np

from compiler.ternary_carry_layer import scan_private_carry_windows, verify_local_affine_obstruction
from scripts.probe_joint_ternary_sum_guides import borrowed_ports, replay, sum_codes
from scripts.probe_ternary_removed_state_sum import replay as replay_native


ROUND = Path(__file__).resolve().parents[1] / 'research_results/compact_campaign_20261001/round2817'


def test_local_basis_and_trade_are_exact():
    cert=verify_local_affine_obstruction()
    assert cert['determinant']==cert['carry_trade']==1
    assert len(cert['local_rows'])==9


def test_actual_weighted_window():
    proof=scan_private_carry_windows()
    saved=json.loads((ROUND/'exact_carry_window_and_pure_layers.json').read_bytes())
    assert json.loads(json.dumps(proof))==saved
    for side in ['left','right']:
        row=proof['runs'][-1]['pure_products'][side]
        assert len(row)==1
        assert tuple(p[:2] for p in row[0]['window'])==((2,7),(3,6),(4,5))
        assert all(weight==3**10 for *_,weight in row[0]['window'])


def test_small_sumset_shape_mod_nine():
    small = [{0,*s} for k in (1,2,3) for s in combinations(range(1,9),k)]
    for A in small:
        for B in small:
            AB={(a+b)%9 for a in A for b in B}
            if len(AB)>4:
                continue
            for C in small:
                total={(s+c)%9 for s in AB for c in C}
                if len(total)>4:
                    continue
                if any(len(D)==3 for D in (A,B,C)):
                    assert all(D<={0,3,6} for D in (A,B,C))
                else:
                    assert all(len(D)==2 for D in (A,B,C))
                    d=next(v for v in A if v)
                    assert all(D in ({0,d},{0,-d%9}) for D in (B,C))


def test_complete_guide_section_duals_replay():
    assert len(tuple(sum_codes(True)))==4
    for name in ('all_affine_sum_three_guides.json','sum_guides_borrowed_cross.json'):
        receipt=json.loads((ROUND/name).read_bytes())
        assert replay(receipt)==504
        if receipt.get('borrowed_cross_states',False):
            assert json.loads(json.dumps(borrowed_ports()))==receipt['borrowed_ports']


def test_native_residual_proof_bank_replays():
    d=json.loads((ROUND/'native_removed_sum_screen.json').read_bytes())
    r=replay_native(d)
    assert r['profiles']==351
    assert r['single_flip_exact']+r['joined_preference_exact']==322


def test_exact_four_trit_support_and_hidden_energy_factorization():
    from scripts.fit_ternary_native_packet import energies, lift_features, prepare
    from scripts.probe_joint_ternary_sum_guides import care_samples
    from scripts.screen_ternary_packet_mixed_support import (exact_projector, high_rows, hidden_rows,
                                                           full_relative, tensor_differences)

    X,_,_=care_samples(True)
    assert not len(high_rows(lift_features(X)))
    _,cols,points,C,d,nraw=exact_projector(X)
    F=tensor_differences(lift_features(X))
    assert len(cols)==266 and nraw==596
    assert np.array_equal(C@F[points],d*F)
    raw,_,total=care_samples(False)
    assert len(high_rows((raw[:,[1,3,5,7,9,11]].prod(axis=1))[:,None]))>0
    data=json.loads((ROUND/'native_removed_sum_screen.json').read_bytes())
    p,r=next((p,r) for p in data['removed_profiles'] for r in p['records']
              if r['status']=='relaxed_survivors')
    X,O,seed,bad=prepare(p,r)
    assert not np.any(bad[np.arange(len(X)),seed])
    x,z=X[:13],O[:8]
    m=x.shape[1]+z.shape[1]
    v=np.arange(m*(m+1)//2+1,dtype=np.int64)%7-3
    direct=(lift_features(np.c_[np.repeat(x,len(z),axis=0),np.tile(z,(len(x),1))])@v).reshape(len(x),len(z))
    assert np.array_equal(energies(x,z,v),direct)
    H=hidden_rows(np.repeat(x,len(z),axis=0),np.tile(z,(len(x),1)))
    w=np.arange(H.shape[1],dtype=np.int64)%7-3
    ref=(H@w).reshape(len(x),len(z))
    assert np.array_equal(full_relative(x,z,np.zeros(len(x),dtype=int),w),ref-ref[:,[0]])


def test_common_slack_dual_replays_with_signed_equality():
    from scipy.sparse import csr_matrix
    from scripts.screen_ternary_packet_mixed_support import exact_slack_dual
    from scripts.search_two_state_ternary_mod9 import replay_rejection

    H=np.eye(2,dtype=np.int64)
    b=np.array([1,0],dtype=np.int64)
    E=np.array([[1,1]],dtype=np.int64)
    dual=exact_slack_dual(csr_matrix(-H),b,E,3)
    assert replay_rejection(H,b,E,dual)>=1


def test_guarded_packet_reconstructs_a_complete_smaller_leaf():
    from scripts.compile_ternary_joint_window import assemble

    a=json.loads((ROUND/'native_exact_faces.json').read_bytes())
    b=json.loads((ROUND/'native_removed_sum_screen.json').read_bytes())
    old=json.loads((ROUND/'compiled_p3_r11_repair_guarded75.json').read_bytes())
    got=assemble(a,b)
    assert json.loads(json.dumps(got))==old
    assert got['old_variables']==76 and got['leaf']['variables']==75
    assert got['leaf']['auxiliary_bits']==0 and got['metrics']['maxh']==0
    assert got['independent_coverage']['covered_unit_pairs']==2*3**10


def test_context_repair_bound_matches_boolean_maximum():
    from itertools import product
    from scripts.compile_ternary_joint_window import worst_repair_increase

    linear=[2,-3,5,1,-3]
    edge={(0,1):2,(0,2):-4,(1,2):5,(0,3):7,(1,3):-2,(3,4):1}
    old={0:1,1:0,4:0};new={0:0,1:1,4:0}
    def value(d):
        return sum(w*d[i] for i,w in enumerate(linear))+sum(w*d[i]*d[j] for (i,j),w in edge.items())
    assert worst_repair_increase(linear,edge,old,new)==max(
        value(new|{2:a,3:b})-value(old|{2:a,3:b}) for a,b in product((0,1),repeat=2))


def test_integer_kernel_annihilates_the_raw_promise_without_rescaling():
    from scripts.polish_ternary_packet_raw import integral_kernel
    from scripts.probe_joint_ternary_sum_guides import care_samples
    from scripts.fit_ternary_native_packet import lift_features
    from scripts.screen_ternary_packet_mixed_support import tensor_differences

    X,_,_=care_samples(True)
    M=tensor_differences(lift_features(X))
    B,free,n,rest=integral_kernel(M)
    assert n==266 and rest==0 and len(free)==330
    assert np.array_equal(B[free],np.eye(330,dtype=np.int64))
    assert not np.any(M@B)


def test_integer_packet_transfers_with_replayed_offsets():
    from scripts.compile_ternary_joint_window import assemble_transfer

    lab=ROUND.parent/'round2818'
    a=json.loads((lab/'packet_raw_polish_weight8.json').read_bytes())
    b=json.loads((ROUND/'native_removed_sum_screen.json').read_bytes())
    for exponent,version,old_width in ((10,3,62),(12,8,109)):
        saved=json.loads((lab/f'compiled_p3_r{exponent}_integer_gauge.json').read_bytes())
        got=assemble_transfer(a,b,exponent,version,optimize_gauge=True)
        assert json.loads(json.dumps(got))==saved
        assert got['host_variables']==old_width and got['leaf']['variables']==old_width-1
        assert got['gap']==1 and got['leaf']['auxiliary_bits']==0
        assert got['independent_coverage']['covered_unit_pairs']==2*3**(exponent-1)
    ordered=json.loads((lab/'compiled_p3_r10_ordered_guards.json').read_bytes())
    got=assemble_transfer(a,b,10,3,optimize_gauge=True,ordered_guards=True)
    assert json.loads(json.dumps(got))==ordered and got['metrics']['maxQ']==236


def test_weighted_cnf_budget_matches_all_boolean_assignments():
    from itertools import product
    import pytest
    solvers=pytest.importorskip('pysat.solvers')
    from scripts.check_ternary_packet_uniform_guard import WeightedCNF, evaluate

    q=(4,-2,-1,3,-5,4,2)
    for scheme in ('budget','budget_adder'):
        for bound in range(-2,8):
            cnf=WeightedCNF(3)
            getattr(cnf,scheme)(q,bound)
            with solvers.Glucose4(bootstrap_with=cnf.clauses) as sat:
                for b in product((0,1),repeat=3):
                    assert sat.solve(assumptions=[(2*x-1)*(i+1) for i,x in enumerate(b)])==(evaluate(q,b)<=bound)
