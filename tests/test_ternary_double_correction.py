import numpy as np

from scripts.search_ternary_double_correction import solve9


def test_ring_elimination_divides_the_nonunit_tail():
    a = np.array([[4,1],[1,1]],dtype=np.int64)
    b = np.array([270,3],dtype=np.int64)
    value = solve9(a,b)
    assert ((a@value-b)%9==0).all()
    assert solve9(a,np.array([1,3])) is None


def test_ring_elimination_reduces_raw_labels_before_narrowing():
    a = np.array([[729*107,0],[0,-7*673]],dtype=np.int64)
    b = np.array([0,1012],dtype=np.int64)
    answer = solve9(a,b)
    assert ((a@answer-b)%9==0).all()
    assert solve9(a,b+np.array([3,0])) is None
