import numpy as np
import pytest
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from scripts.polish_streaming_fixed_leaf import side_residues,separate
from scripts.search_modular_transversal_pivots import semantic_groups,run,optimize_lp_with_budget,set_selected_zero_face


def test_released_valid_zero_rows_keep_finite_required_nonnegative_energy():
    from types import SimpleNamespace
    rows=[SimpleNamespace(Sense='=',RHS=0) for _ in range(3)]
    set_selected_zero_face(rows,[0,2],released=True)
    assert [(r.Sense,r.RHS) for r in rows]==[('>',0),('=',0),('>',0)]
    set_selected_zero_face(rows,[0,2],released=False)
    assert all(r.Sense=='=' and r.RHS==0 for r in rows)


@pytest.mark.parametrize('ending',[(2,1),(3,0)])
def test_unsolved_lp_time_slices_resume_same_query_until_real_decision(ending):
    from types import SimpleNamespace
    class Model:
        def __init__(self):
            self.Params=SimpleNamespace();self.events=[(9,0),(9,0),ending];self.now=0.;self.calls=0
        def optimize(self):
            self.calls+=1;self.now+=self.Params.TimeLimit
            self.Status,self.SolCount=self.events.pop(0)
    model=Model();calls=optimize_lp_with_budget(model,4,clock=lambda:model.now)
    assert model.calls==3 and len(calls)==3 and calls[-1]==dict(status=ending[0],solutions=ending[1])


def test_repeated_lp_timeouts_exhaust_only_their_absolute_query_budget():
    from types import SimpleNamespace
    class Model:
        Params=SimpleNamespace();Status=9;SolCount=0;now=0.;calls=0
        def optimize(self):self.calls+=1;self.now+=self.Params.TimeLimit
    model=Model();calls=optimize_lp_with_budget(model,2,clock=lambda:model.now)
    assert model.calls==3 and len(calls)==3 and model.now==pytest.approx(2)


def test_all_arithmetic_representatives_group_by_semantics_not_incumbent_zero():
    left=side_residues((1,1,2),5);right=side_residues((1,1,2),5)
    groups=semantic_groups(left,right,5)
    pool={w for g in groups.values() for w in g}
    expected={a|(b<<3) for a in range(8) for b in range(8) if int(left[a])*int(right[b])%5==1}
    assert pool==expected and set(groups)=={1,2,3,4}
    assert any(len(g)>1 for g in groups.values()) and len(groups[4])==1
    for label,g in groups.items():
        assert all(int(left[w&7])==label and int(right[w>>3])==pow(label,-1,5) for w in g)


@pytest.mark.parametrize('paired',[False,True])
def test_native_pivot_probe_preserves_soundness_and_every_semantic_fiber(tmp_path,paired):
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.start();env.dispose()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    data=run(DEFAULT_MODULAR_CACHE,5,tmp_path/'small.json',seconds=8,paired=paired)
    bad,audit=separate(data['coefficients'],side_residues(data['left_basis'],5),side_residues(data['right_basis'],5),5,1,exact=True)
    assert not bad and audit['status']=='verified' and audit['covered_semantics']==4
    assert tuple(data['best_score'])<=tuple(data['baseline_score']) and not data['public_catalog_mutated']
    assert data['paired_semantic_pivots']==paired
