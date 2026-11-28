import numpy as np
from compiler.diverse_neighborhood_cuts import choose


def test_cuts_cover_distinct_windows_instead_of_a_flat_prefix():
    W=np.arange(12).reshape(3,4);E=np.asarray([[-4,-3,-2,-1],[0,1,1,1],[-1,1,1,1]])
    got=choose(W,E,np.ones((3,4),dtype=bool),maximum=3)
    assert {v['window']for v in got}=={0,1,2}
    assert got[0]['word']==0
    assert all(E[v['window'],v['zero_index']]<1 for v in got)


def test_equal_energy_window_ties_rotate_without_losing_validity():
    W=np.arange(8).reshape(4,2);E=np.zeros((4,2),dtype=np.int64)
    first=choose(W,E,np.ones((4,2),dtype=bool),maximum=2)
    second=choose(W,E,np.ones((4,2),dtype=bool),maximum=2,phase=2)
    assert {v['window']for v in first}!={v['window']for v in second}
    assert len({v['word']for v in first})==2
