import pytest
from scripts.probe_collective_alias_chart import paired_alias_chart,swap_word,alias_phase_rows,install_primal_start,recover_alias_objective_obstruction,project_alias_inequality_duals,project_alias_dual_support


def test_alias_replacement_chooses_one_pair_orientation_not_independent_minima():
    assert paired_alias_chart([0,15,3,12],[0],{0:1,15:2},4)==(1,3,12,14)


def test_pair_chart_rejects_collision_missing_partner_and_bad_word():
    for selected,proposals in (([0,15,3,12],{0:3}),([0,3,12],{0:1}),([0,15],{0:16})):
        with pytest.raises(ValueError):paired_alias_chart(selected,[0],proposals,4)


def test_one_valid_opposite_cube_vertex_does_not_hide_a_quadratic_obstruction():
    from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
    # The even vertices all satisfy X=Y=+/-1 mod3. One odd vertex is valid,
    # but three are invalid. Nonnegativity on the valid one is sufficient.
    case=dict(width=3,modulus=3,left_offset=1,right_offset=1,
        left_weights=(1,2,2),right_weights=(1,2,2),selected=(0,3,5,6))
    assert find_parity_cube_obstruction(case) is None
    proof=find_parity_cube_obstruction(case,origins=[0],require_all_invalid=False)
    assert proof['positive_rhs']==3
    assert replay_farkas(case,proof)['all_quadratic_moments_zero']
    with pytest.raises(ValueError):find_parity_cube_obstruction(case,origins=[1])


def test_equal_weight_transposition_is_an_involution_and_commutes_with_complement():
    for w in range(16):
        changed=swap_word(w,0,2)
        assert swap_word(changed,0,2)==w
        assert swap_word(w^15,0,2)==changed^15
        assert ((w&1)+((w>>2)&1))==((changed&1)+((changed>>2)&1))


def test_alias_energy_phase_retains_only_old_zeros_and_uses_new_energies_as_objective():
    import numpy as np
    kept,added=alias_phase_rows([5],[6],3)
    old=np.asarray([-2,-1,-1,2,0,0,3]);new=np.asarray([-1,-2,-1,2,0,0,3])
    assert kept.shape==(0,7) and added.shape==(1,7)
    assert int((added@old)[0])==1 and int((added@new)[0])==0


def test_native_alias_energy_phase_accepts_complete_primal_source_start():
    import numpy as np
    gp=pytest.importorskip('gurobipy')
    try:env=gp.Env(params={'OutputFlag':0,'ThreadLimit':1})
    except gp.GurobiError:pytest.skip('licensed native solver required')
    from scripts.polish_streaming_fixed_leaf import features
    with env,gp.Model('small_alias_energy_control',env=env) as model:
        model.Params.Threads=1
        old=np.asarray([-2,-1,-1,2,0,0,3]);words=np.arange(8);bits,F=features(words,3)
        bounds=(((bits[:,0]+bits[:,1])%2)*bits[:,2]!=1).astype(float)
        q=model.addMVar(7,lb=-100,ub=100);radius=model.addVar(lb=2,ub=100)
        model.addConstr(F.astype(float)@q>=bounds);model.addConstr(q<=radius);model.addConstr(q>=-radius)
        _kept,added=alias_phase_rows([5],[6],3);model.setObjective(added.astype(float).sum(axis=0)@q)
        install_primal_start(model,q,radius,old,np.zeros(7));model.Params.TimeLimit=2;model.optimize()
        assert model.SolCount and abs(float((added@q.X)[0]))<1e-7
        assert np.min(F@q.X-bounds)>-1e-7


def test_objective_dual_learns_only_after_exact_unbounded_word_cancellation():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),right_weights=(0,0,0))
    selected=(0,3,5,6)
    proposal=dict(inequality_word_weights=[(w,1.) for w in (1,2,4,7)],zero_word_weights=[(w,-1.) for w in selected])
    proof=recover_alias_objective_obstruction(case,selected,proposal)
    assert proof['positive_rhs']==4 and not proof['coefficient_cap_used']
    wrong=dict(proposal,inequality_word_weights=[(1,1.)])
    assert recover_alias_objective_obstruction(case,selected,wrong) is None


def test_exact_projection_does_not_round_arbitrary_redundant_equality_duals():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),right_weights=(0,0,0),selected=(0,3,5))
    proposal=dict(inequality_word_weights=[(w,1.) for w in (1,2,4,7)],
        zero_word_weights=[(0,-1.123456789),(3,-.987654321),(5,8.7654321),(6,-1.)])
    proof=project_alias_inequality_duals(case,(0,3,5,6),proposal)
    assert proof['positive_rhs']==4 and proof['independent_old_zero_rows']==3
    assert proof['float_equality_duals_deliberately_NOT_rounded']


def test_degenerate_inequality_weights_are_solved_jointly_not_independently_rounded():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),right_weights=(0,0,0),selected=(0,3,5))
    proposal=dict(inequality_word_weights=[(1,.123456789),(1,.876543211),(2,1.),(4,1.),(7,1.)],zero_word_weights=[])
    proof=project_alias_dual_support(case,(0,3,5,6),proposal)
    assert proof['free_inequality_multipliers']==1 and proof['positive_rhs']>0
    assert proof['independent_replay']['all_quadratic_moments_zero'] and not proof['coefficient_cap_used']
    assert project_alias_dual_support(case,(0,3,5,6),dict(proposal,inequality_word_weights=[(1,1.)])) is None
