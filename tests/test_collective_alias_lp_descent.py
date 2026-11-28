import numpy as np
import pytest
from scripts.search_collective_alias_lp_descent import choose_alias_rows,install_sampled_zero_norm_phase
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle


def test_alias_lower_envelope_uses_full_domains_and_rotates_exact_ties():
    domains=[(5,7,9),(11,13)];F=[np.asarray([[1,0],[0,1],[0,1]]),np.asarray([[1,1],[2,0]])]
    chosen,objective,values=choose_alias_rows(domains,F,[2.,1.])
    assert chosen==(7,11) and objective.tolist()==[1,2] and values==(1.,3.)
    other,_,_=choose_alias_rows(domains,F,[2.,1.],tie_rotation=1)
    assert other==(9,11)
    unseen,_,_=choose_alias_rows(domains,F,[2.,1.],avoid={(7,11),(9,11)})
    assert unseen not in {(7,11),(9,11)}


def test_diverse_full_cube_cuts_cover_each_violating_actual_prefix():
    case=dict(width=4,modulus=32,left_offset=1,right_offset=1,left_weights=(0,0,0,0),right_weights=(2,0,0,0))
    checker=HalfCubeOracle(case);q=[0]*10+[-1]
    old,old_audit=checker.scan(q,exact=True);new,audit=checker.scan(q,exact=True,diverse_prefixes=True)
    assert old and len(new)==2 and audit['assignments']==old_audit['assignments']==16
    assert {(1+2*(w&1))%4 for w in new}=={1,3}
    good,proof=checker.scan([0]*10+[1],exact=True,diverse_prefixes=True)
    assert not good and proof['status']=='verified'
    split=dict(case,right_weights=(0,0,2,0))
    split_bad,split_audit=HalfCubeOracle(split).scan(q,exact=True,diverse_prefixes=True)
    assert len(split_bad)==2 and split_audit['prefix_groups']==2
    assert {(1+2*((w>>2)&1))%4 for w in split_bad}=={1,3}
    oversized=dict(case,modulus=65536)
    with pytest.raises(ValueError):HalfCubeOracle(oversized).scan(q,diverse_prefixes=True)


def test_diverse_scan_matches_default_validity_and_zero_set_with_prefix_bits_in_both_halves():
    rng=np.random.default_rng(7)
    case=dict(width=6,modulus=64,left_offset=1,right_offset=1,left_weights=(2,4,0,8,0,16),right_weights=(2,0,4,2,0,4))
    for _ in range(8):
        q=list(map(int,rng.integers(-2,3,22)))
        old,a=HalfCubeOracle(case).scan(q,exact=True)
        new,b=HalfCubeOracle(case).scan(q,exact=True,diverse_prefixes=True)
        assert bool(old)==bool(new) and a['all_zero_words']==b['all_zero_words']
        assert a['minimum_energy']==b['minimum_energy'] and a['minimum_invalid_energy']==b['minimum_invalid_energy']


def test_sampled_zero_norm_secondary_phase_keeps_zero_equations_and_minimizes_radius():
    gp=pytest.importorskip('gurobipy')
    try:env=gp.Env(params={'OutputFlag':0,'ThreadLimit':1})
    except gp.GurobiError:pytest.skip('licensed native solver required')
    with env,gp.Model('sampled_zero_norm_control',env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=2
        q=model.addMVar(2,lb=-10,ub=10);radius=model.addVar(lb=0,ub=10)
        model.addConstr(q<=radius);model.addConstr(q>=-radius);model.addConstr(q[0]>=1)
        install_sampled_zero_norm_phase(model,q,radius,[[1,1]],[2,-2],np.zeros(2));model.optimize()
        assert model.SolCount and abs(sum(q.X))<1e-8 and abs(radius.X-1)<1e-8


def test_numeric_near_zeros_are_only_proposals_and_exclude_invalid_words():
    case=dict(width=4,modulus=32,left_offset=1,right_offset=1,left_weights=(0,0,0,0),right_weights=(2,0,0,0))
    _,audit=HalfCubeOracle(case).scan([0.]*11,collect_near_zeros=True)
    assert audit['near_zeros_NOT_exact_certificates'] and set(audit['numeric_near_zero_words'])=={w for w in range(16) if not w&1}
