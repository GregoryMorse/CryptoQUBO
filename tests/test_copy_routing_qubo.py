from itertools import product,combinations
import numpy as np
import pytest
from sat_qubo.copy_routing_qubo import copy_routing_cell_coefficients,copy_routing_delta
from scripts.search_copy_routing_linear_guard import template
from scripts.search_offset_routed_inverse_leaf import offset_geometry


def test_universal_copy_router_keeps_the_exact_zero_relation_and_unit_gap():
    q=copy_routing_cell_coefficients()
    for bits in product((0,1),repeat=4):
        x,y,z,t=bits;C=x+y+z-x*y-x*z-y*z
        R=sum(v*b for v,b in zip(q[:4],bits))+sum(v*bits[i]*bits[j] for (i,j),v in zip(combinations(range(4),2),q[4:-1]))
        assert R==C+x*(1-y)+(y-x)*t and R>=C
        assert (R==0)==(x==y==z)
        if not x==y==z:assert R>=1
    assert max(map(abs,q))==2
    with pytest.raises(ValueError):copy_routing_delta(0,0,1)


@pytest.mark.parametrize('route',['extra','right'])
def test_router_removes_the_only3_coupler_and_guard_never_changes_correct_face(route):
    case=offset_geometry(2048,extra_coordinates='first');base,T,cell=template(case,route)
    assert T.shape==(352,48) and max(map(abs,base[26:-1]))==2
    from scripts.search_routed_copy_inverse_leaf import rows
    words=np.arange(2048,dtype=np.uint64)|(np.uint64(3)<<np.uint64(24))
    _,F,_=rows(case,words)
    assert not np.any(F.astype(np.int64)@T)
