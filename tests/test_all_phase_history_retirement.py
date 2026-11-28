import itertools
import numpy as np
import pytest
from scripts.search_all_phase_history_retirement import dependency_cut,strip_to_cut,prepare_case,control


def test_parent_offset_cut_and_its_opposite_exclude_impossible_parent_labels():
    R=np.ones((2,1),dtype=np.int64);u=np.asarray([0,1]);h=np.asarray([0,0])
    proof=dict(rows=[1,2],weights=[-1,-1])
    cut=strip_to_cut(R,u,h,proof)
    opposite=dependency_cut(R,u,cut['rows'],[-w for w in cut['weights']])
    assert cut['parent_dot']==1 and cut['upper_bound']==-1
    for H in itertools.product((0,1),repeat=2):
        good=lambda c:sum(w*H[i]for i,w in zip(c['rows'],c['weights']))<=c['upper_bound']
        assert not(good(cut)and good(opposite))
    with pytest.raises(ValueError):dependency_cut(R,u,[0,1],[1,1])


def test_dependency_cut_preserves_every_small_integer_count_with_fixed_parent_bit():
    R=np.asarray([[1,*row]for row in itertools.product((0,1),repeat=3)],dtype=np.int64)
    u=(R[:,1:].sum(axis=1)>=2).astype(np.int64)
    # A Boolean square is a real-affine null dependency;the retired u is NOT affine.
    rows=[0,1,2,3];weights=[1,-1,-1,1];cut=dependency_cut(R,u,rows,weights)
    checked=0
    for c in itertools.product(range(-2,6),repeat=4):
        S=R@c
        if np.any((S<0)|(S>7))or not np.array_equal((S>>1)&1,u):continue
        H=(S>>2)&1
        assert sum(w*int(H[i])for i,w in zip(cut['rows'],cut['weights']))<=cut['upper_bound'];checked+=1
    assert checked>0


def test_control_has_recoverable_parent_and_free_unanchored_constant_phase(tmp_path):
    control(tmp_path);case=prepare_case(tmp_path/'source.npz',tmp_path/'parent.json',4,(0,1))
    assert case['R'].shape==(16,5)and case['P'].shape==(16,6)
    form=np.asarray([0,1,1,1,4]);S=case['R']@form
    assert np.array_equal(S>>1&1,case['u'])and np.array_equal(S>>2&1,case['H'])
    assert set(map(int,S))==set(range(8))
