from itertools import product,combinations
import pytest
from compiler.two_face_relation_cells import glue_quadratic_faces,extend_quadratic_faces


def test_two_nonnegative_faces_glue_to_an_exact_quadratic():
    base=(0,0,1,0);difference=(1,-1,-1);q=glue_quadratic_faces(base,difference)
    assert q==(0,0,1,1,-1,-1,0)
    for x,y,w in product((0,1),repeat=3):
        bits=(x,y,w);energy=q[-1]+sum(a*b for a,b in zip(q,bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(3),2),q[3:-1]))
        assert energy==(x*y if not w else(1-x)*(1-y))>=0
    with pytest.raises(ValueError):glue_quadratic_faces(base,(0,-1,0))


def test_two_extra_coordinates_require_the_extra_extra_coupling():
    q=extend_quadratic_faces((0,0,1,0),2,(1,1,-1,-1,-1,-1,1))
    for x,y,w,u in product((0,1),repeat=4):
        bits=(x,y,w,u);E=q[-1]+sum(a*b for a,b in zip(q,bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(4),2),q[4:-1]))
        assert E>=0
    with pytest.raises(ValueError):extend_quadratic_faces((0,0,1,0),2,(1,1,-1,-1,-1,-1,0))
