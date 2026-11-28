import numpy as np

from scripts.probe_cell_seeded_chart_benders import (
    preferred_chart,sparse_chart_conflict,free_decoder_point,install_lp_primal_start)


def test_near_cell_preferences_always_select_true_minima_and_seed_changes_ties():
    groups = [np.array([1,3]),np.array([2,4])]
    energy = np.array([0,0,2,0,1])
    for seed in range(4):
        selected = preferred_chart(groups,energy,seed)
        assert selected[0] in (1,3) and selected[1] == 4


def test_sparse_exact_farkas_cut_names_only_zero_equations_not_fixed_field_rows():
    # x>=1, y>=0, x=0, y=0, optional field equation y=0.
    matrix = np.array([[1,0],[0,1],[1,0],[0,1],[0,1]],dtype=np.int8)
    rhs = np.array([1,0,0,0,0])
    selected = (11,17)
    conflict,proof = sparse_chart_conflict(matrix,rhs,2,[-1,0,1,0,0],selected,1)
    assert conflict == (11,)
    assert proof['weights'] == [[0,-1],[2,1]] and proof['exact_right_hand_sum'] == -1
    # A native ray with the wrong coefficient sum must not become a cut.
    assert sparse_chart_conflict(matrix,rhs,2,[-1,0,.5,0,0],selected,1) == (None,None)


def test_free_decoder_is_only_a_coverage_audited_priority_not_a_certificate():
    import pytest
    payload = dict(format='cryptoqubo.free-radix-decoder.v1',modulus=9,
                   left_basis=[8,1,6,3],right_basis=[8,1,6,3])
    point = free_decoder_point(payload)
    assert point[:4] == (9,1,(8,1,6,3),(8,1,6,3))
    assert point[-1] == (0,)*37
    with pytest.raises(ValueError,match='cover every residue'):
        free_decoder_point(dict(payload,left_basis=[1,2]))
    with pytest.raises(ValueError,match='nonfunctional'):
        free_decoder_point(dict(payload,left_basis=[8,1,6,3,9]))


def test_primal_lp_start_is_installed_after_update_and_is_complete():
    from types import SimpleNamespace
    class Model:
        Params = SimpleNamespace()
        def update(self):
            self.updated = True
    model,q,norm = Model(),SimpleNamespace(),SimpleNamespace()
    install_lp_primal_start(model,q,[2,-3],norm)
    assert model.updated and model.Params.Method == 0 and model.Params.LPWarmStart == 2
    assert q.PStart.tolist() == [2,-3] and norm.PStart == 3
